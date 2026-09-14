#!/usr/bin/env python
from __future__ import annotations

import argparse
import json
import os
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.preprocessing import normalize


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--grid", required=True)
    parser.add_argument("--start-index", type=int, required=True)
    parser.add_argument("--end-index", type=int, required=True)
    parser.add_argument("--bundle-id", required=True)
    return parser.parse_args()


def load_embedding(path: Path) -> np.ndarray:
    with np.load(path, allow_pickle=True) as zf:
        return np.asarray(zf["embedding"], dtype=np.float32)


def get_assignment_input(
    row: pd.Series,
    embedding_cache: dict[str, np.ndarray],
    input_cache: dict[tuple[str, int, int], np.ndarray],
) -> np.ndarray:
    embedding_path = str(row.embedding_npz)
    k = int(row.k)
    row_normalize = int(row.row_normalize)
    key = (embedding_path, k, row_normalize)
    if key in input_cache:
        return input_cache[key]
    if embedding_path not in embedding_cache:
        print(f"[load_embedding] {embedding_path}", flush=True)
        embedding_cache[embedding_path] = load_embedding(Path(embedding_path))
    x = np.ascontiguousarray(embedding_cache[embedding_path][:, :k], dtype=np.float32)
    if row_normalize:
        x = normalize(x, norm="l2", axis=1, copy=False)
    input_cache[key] = x
    return x


def cluster_counts(labels: np.ndarray, run_id: str, k: int, seed: int, nn: int) -> pd.DataFrame:
    clusters, counts = np.unique(labels, return_counts=True)
    order = np.argsort(counts)[::-1]
    total = int(labels.size)
    return pd.DataFrame(
        {
            "run_id": run_id,
            "method": "spectral_precomputed",
            "k": int(k),
            "seed": int(seed),
            "n_neighbors": int(nn),
            "cluster": clusters[order].astype(int),
            "n_cells": counts[order].astype(int),
            "fraction": counts[order] / total,
        }
    )


def run_one(row: pd.Series, embedding_cache: dict[str, np.ndarray], input_cache: dict[tuple[str, int, int], np.ndarray]) -> dict:
    run_id = str(row.run_id)
    partition_npz = Path(os.environ["PARTITION_NPZ_DIR"]) / f"{run_id}.npz"
    metadata_path = Path(os.environ["METADATA_DIR"]) / f"{run_id}.json"
    counts_path = Path(os.environ["CLUSTER_COUNT_DIR"]) / f"{run_id}.tsv"
    if os.environ.get("FORCE_RERUN", "0") != "1" and partition_npz.exists() and partition_npz.stat().st_size > 0:
        return {"run_id": run_id, "status": "skipped_existing", "partition_npz": str(partition_npz)}

    x = get_assignment_input(row, embedding_cache, input_cache)
    k = int(row.k)
    seed = int(row.seed)
    nn = int(row.n_neighbors)
    n_init = int(row.n_init)
    max_iter = int(row.max_iter)

    started = time.perf_counter()
    model = KMeans(
        n_clusters=k,
        init="k-means++",
        n_init=n_init,
        max_iter=max_iter,
        algorithm=os.environ["SPECTRAL_ASSIGN_ALGORITHM"],
        random_state=seed,
    )
    labels = model.fit_predict(x).astype(np.int16)
    fit_seconds = time.perf_counter() - started

    for path in [partition_npz.parent, metadata_path.parent, counts_path.parent]:
        path.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        partition_npz,
        labels=labels,
        run_id=run_id,
        k=np.int64(k),
        seed=np.int64(seed),
        n_neighbors=np.int64(nn),
        embedding_npz=str(row.embedding_npz),
    )
    counts = cluster_counts(labels, run_id, k, seed, nn)
    counts.to_csv(counts_path, sep="\t", index=False)
    sizes = counts["n_cells"].to_numpy()
    metadata = {
        "run_id": run_id,
        "method": "spectral_precomputed",
        "algorithm": "sklearn.cluster.KMeans_on_precomputed_spectral_embedding",
        "k": k,
        "seed": seed,
        "n_neighbors": nn,
        "n_init": n_init,
        "max_iter": max_iter,
        "row_normalize": int(row.row_normalize),
        "n_cells": int(labels.size),
        "n_clusters": int(len(sizes)),
        "min_cluster_size": int(sizes.min()),
        "median_cluster_size": float(np.median(sizes)),
        "max_cluster_size": int(sizes.max()),
        "max_cluster_fraction": float(sizes.max() / labels.size),
        "n_singleton_clusters": int(np.sum(sizes == 1)),
        "fit_seconds": float(fit_seconds),
        "inertia": float(model.inertia_),
        "n_iter": int(model.n_iter_),
        "embedding_npz": str(row.embedding_npz),
        "partition_npz": str(partition_npz),
        "cluster_counts_tsv": str(counts_path),
        "hostname": platform.node(),
    }
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n")
    print(
        f"[done] {run_id} clusters={metadata['n_clusters']} "
        f"max_frac={metadata['max_cluster_fraction']:.4f} seconds={fit_seconds:.2f}",
        flush=True,
    )
    return {"run_id": run_id, "status": "done", **metadata}


def main() -> None:
    args = parse_args()
    grid = pd.read_csv(args.grid, sep="\t")
    sub = grid.iloc[args.start_index : args.end_index].copy()
    if sub.empty:
        raise SystemExit("Empty grid chunk.")
    started = time.perf_counter()
    embedding_cache: dict[str, np.ndarray] = {}
    input_cache: dict[tuple[str, int, int], np.ndarray] = {}
    rows = [run_one(row, embedding_cache, input_cache) for _, row in sub.iterrows()]
    elapsed = time.perf_counter() - started
    summary_dir = Path(os.environ["SUMMARY_DIR"])
    summary_dir.mkdir(parents=True, exist_ok=True)
    bundle_path = summary_dir / f"{args.bundle_id}_summary.tsv"
    pd.DataFrame(rows).to_csv(bundle_path, sep="\t", index=False)
    print(f"[bundle_done] {args.bundle_id} rows={len(rows)} seconds={elapsed:.2f} summary={bundle_path}", flush=True)


if __name__ == "__main__":
    main()
