#!/usr/bin/env python
from __future__ import annotations

import json
import os
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.manifold import spectral_embedding


def parse_ints(value: str) -> list[int]:
    vals = [int(x.strip()) for x in value.split(",") if x.strip()]
    if not vals:
        raise SystemExit("No n_neighbors values supplied.")
    return sorted(set(vals))


def sample_tag(sample_n: int) -> str:
    return "nfull" if sample_n <= 0 else f"n{sample_n}"


def load_neighbor_cache() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, Path]:
    nns = parse_ints(os.environ["N_NEIGHBORS_VALUES"])
    required_nn = max(nns)
    cache_max_nn = int(os.environ.get("NEIGHBOR_CACHE_MAX_NN", str(required_nn)))
    if cache_max_nn < required_nn:
        raise SystemExit(f"NEIGHBOR_CACHE_MAX_NN={cache_max_nn} is smaller than requested nn={required_nn}")
    tag = sample_tag(int(os.environ.get("PRECOMPUTE_SAMPLE_N", "0")))
    path = Path(os.environ["LEIDEN_PRECOMPUTE_DIR"]) / f"knn_neighbors_maxnn{cache_max_nn}_{os.environ['METRIC']}_{tag}.npz"
    if not path.exists():
        raise SystemExit(f"Missing neighbor cache: {path}. Run the Leiden precompute task first.")
    with np.load(path, allow_pickle=True) as zf:
        indices = np.asarray(zf["indices"], dtype=np.int32)
        distances = np.asarray(zf["distances"], dtype=np.float32)
        cell_ids = np.asarray(zf["cell_ids"]).astype(str)
        row_key = "row_index_in_full_z" if "row_index_in_full_z" in zf.files else "row_index_in_full_z49"
        row_index = np.asarray(zf[row_key], dtype=np.int64)
    if indices.shape[1] < required_nn:
        raise SystemExit(f"Neighbor cache has only {indices.shape[1]} columns; requested nn={required_nn}")
    return indices, distances, cell_ids, row_index, path


def sklearn_connectivity_affinity(indices: np.ndarray, nn: int) -> sparse.csr_matrix:
    n = indices.shape[0]
    sources = np.repeat(np.arange(n, dtype=np.int32), nn)
    targets = indices[:, :nn].reshape(-1).astype(np.int32)
    data = np.ones(len(sources), dtype=np.float32)
    directed = sparse.csr_matrix((data, (sources, targets)), shape=(n, n), dtype=np.float32)
    affinity = 0.5 * (directed + directed.T)
    affinity.setdiag(1.0)
    affinity.eliminate_zeros()
    return affinity.tocsr()


def save_embedding(
    embedding: np.ndarray,
    affinity: sparse.csr_matrix,
    cell_ids: np.ndarray,
    row_index: np.ndarray,
    meta: dict,
    embedding_path: Path,
    affinity_path: Path,
) -> None:
    embedding_path.parent.mkdir(parents=True, exist_ok=True)
    affinity_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        embedding_path,
        embedding=embedding.astype(np.float32),
        cell_ids=cell_ids,
        row_index_in_full_z=row_index,
        row_index_in_full_z49=row_index,
        metadata_json=json.dumps(meta),
    )
    sparse.save_npz(affinity_path, affinity, compressed=True)


def main() -> None:
    outdir = Path(os.environ["OUTDIR"])
    summary_dir = Path(os.environ["SUMMARY_DIR"])
    outdir.mkdir(parents=True, exist_ok=True)
    summary_dir.mkdir(parents=True, exist_ok=True)
    nns = parse_ints(os.environ["N_NEIGHBORS_VALUES"])
    max_k = int(os.environ["SPECTRAL_MAX_K"])
    if max_k < 2:
        raise SystemExit("SPECTRAL_MAX_K must be >= 2")
    force = os.environ.get("FORCE_RERUN", "0") == "1"
    tag = sample_tag(int(os.environ.get("PRECOMPUTE_SAMPLE_N", "0")))
    indices, distances, cell_ids, row_index, neighbor_cache = load_neighbor_cache()
    del distances

    rows = []
    for nn in nns:
        embedding_path = outdir / f"spectral_embedding_nn{nn}_dim{max_k}_{tag}.npz"
        affinity_path = outdir / f"spectral_affinity_nn{nn}_{tag}.npz"
        if not force and embedding_path.exists() and affinity_path.exists():
            print(f"[reuse] nn={nn}: {embedding_path}", flush=True)
            rows.append({"n_neighbors": nn, "embedding_npz": str(embedding_path), "affinity_npz": str(affinity_path), "reused": True})
            continue

        started = time.perf_counter()
        if os.environ["SPECTRAL_AFFINITY_MODE"] != "sklearn_nearest_neighbors_connectivity":
            raise SystemExit(f"Unsupported SPECTRAL_AFFINITY_MODE={os.environ['SPECTRAL_AFFINITY_MODE']!r}")
        affinity = sklearn_connectivity_affinity(indices, nn)
        build_seconds = time.perf_counter() - started
        print(f"[affinity] nn={nn} nnz={affinity.nnz:,} seconds={build_seconds:.2f}", flush=True)

        started = time.perf_counter()
        embedding = spectral_embedding(
            affinity,
            n_components=max_k,
            eigen_solver=os.environ.get("SPECTRAL_EIGEN_SOLVER", "arpack"),
            random_state=int(os.environ.get("SPECTRAL_RANDOM_STATE", "20260813")),
            drop_first=False,
        )
        embed_seconds = time.perf_counter() - started
        meta = {
            "n_neighbors": int(nn),
            "n_cells": int(len(cell_ids)),
            "max_k": int(max_k),
            "affinity_mode": os.environ["SPECTRAL_AFFINITY_MODE"],
            "eigen_solver": os.environ.get("SPECTRAL_EIGEN_SOLVER", "arpack"),
            "random_state": int(os.environ.get("SPECTRAL_RANDOM_STATE", "20260813")),
            "neighbor_cache": str(neighbor_cache),
            "z_npz": os.environ.get("Z_NPZ", os.environ.get("Z49_NPZ", "")),
            "input_matrix_key": os.environ.get("INPUT_MATRIX_KEY", "X_leiden"),
            "expected_n_features": int(os.environ.get("EXPECTED_N_FEATURES", "0") or "0"),
            "require_core_filtered_z": os.environ.get("REQUIRE_CORE_FILTERED_Z", "1"),
            "affinity_nnz": int(affinity.nnz),
            "affinity_seconds": float(build_seconds),
            "embedding_seconds": float(embed_seconds),
            "hostname": platform.node(),
        }
        save_embedding(embedding, affinity, cell_ids, row_index, meta, embedding_path, affinity_path)
        rows.append(
            {
                "n_neighbors": nn,
                "n_cells": len(cell_ids),
                "max_k": max_k,
                "affinity_nnz": int(affinity.nnz),
                "affinity_seconds": build_seconds,
                "embedding_seconds": embed_seconds,
                "embedding_npz": str(embedding_path),
                "affinity_npz": str(affinity_path),
                "reused": False,
            }
        )
        print(f"[embedding] nn={nn} seconds={embed_seconds:.2f}", flush=True)

    nn_tag = "nn" + "-".join(str(nn) for nn in nns)
    summary = pd.DataFrame(rows)
    summary.to_csv(summary_dir / f"spectral_precompute_summary_{nn_tag}_{tag}.tsv", sep="\t", index=False)
    run_summary = {
        "step": "precompute_spectral_embeddings",
        "sample_tag": tag,
        "n_neighbors_values": nns,
        "max_k": max_k,
        "neighbor_cache": str(neighbor_cache),
        "outputs": rows,
    }
    (summary_dir / f"run_summary_{nn_tag}_{tag}.json").write_text(json.dumps(run_summary, indent=2) + "\n")
    print(json.dumps(run_summary, indent=2))


if __name__ == "__main__":
    main()
