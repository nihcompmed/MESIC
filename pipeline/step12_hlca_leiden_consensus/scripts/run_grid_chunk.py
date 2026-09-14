#!/usr/bin/env python
"""Run one Step12a Leiden-sweep bundle from the generated parameter grid.

Inputs:
    A slice of ``leiden_sweep_grid.tsv`` plus Step11 igraph edge-cache NPZ
    files referenced in the grid. Runtime options come from ``step12_env.sh``.

Outputs:
    For each run, this script generates a partition NPZ, cluster-count TSV, and
    metadata JSON under the Step12 sweep directory. It also writes a bundle
    summary TSV. Existing complete outputs are reused unless ``FORCE_RERUN=1``.

Role:
    Heavy generating script for the 100,000-run Leiden robustness sweep.
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import time
from pathlib import Path

import igraph as ig
import leidenalg
import numpy as np
import pandas as pd

from runtime_provenance import package_versions, threading_report


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--grid", required=True)
    parser.add_argument("--start-index", type=int, required=True)
    parser.add_argument("--end-index", type=int, required=True)
    parser.add_argument("--bundle-id", required=True)
    return parser.parse_args()


def load_graph(path: Path) -> dict:
    started = time.perf_counter()
    with np.load(path, allow_pickle=True) as zf:
        edges = np.asarray(zf["edges"], dtype=np.int64)
        weights = np.asarray(zf["weights"], dtype=np.float32)
        cell_ids = np.asarray(zf["cell_ids"]).astype(str)
        row_key = "row_index_in_full_z" if "row_index_in_full_z" in zf.files else "row_index_in_full_z49"
        row_index = np.asarray(zf[row_key], dtype=np.int64)
        n_vertices = int(zf["n_vertices"])
        metadata_json = str(zf["metadata_json"])
    graph = ig.Graph(n=n_vertices, edges=edges, directed=False)
    graph.es["weight"] = weights
    return {
        "graph": graph,
        "cell_ids": cell_ids,
        "row_index": row_index,
        "metadata_json": metadata_json,
        "load_seconds": time.perf_counter() - started,
        "n_edges": int(graph.ecount()),
        "n_vertices": int(graph.vcount()),
    }


def cluster_counts(labels: np.ndarray, run_id: str, resolution: float, seed: int, nn: int) -> pd.DataFrame:
    clusters, counts = np.unique(labels, return_counts=True)
    order = np.argsort(counts)[::-1]
    total = int(labels.size)
    return pd.DataFrame(
        {
            "run_id": run_id,
            "method": "leiden",
            "resolution": float(resolution),
            "seed": int(seed),
            "n_neighbors": int(nn),
            "cluster": clusters[order].astype(int),
            "n_cells": counts[order].astype(int),
            "fraction": counts[order] / total,
        }
    )


def write_partition_tsv(path: Path, row_index: np.ndarray, cell_ids: np.ndarray, labels: np.ndarray) -> None:
    df = pd.DataFrame(
        {
            "row_index_in_full_z49": row_index,
            "row_index_in_full_z": row_index,
            "cell_id": cell_ids,
            "label": labels,
        }
    )
    df.to_csv(path, sep="\t", index=False)


def scalar_int_from_npz(zf: np.lib.npyio.NpzFile, key: str) -> int:
    return int(np.asarray(zf[key]).reshape(-1)[0])


def scalar_float_from_npz(zf: np.lib.npyio.NpzFile, key: str) -> float:
    return float(np.asarray(zf[key]).reshape(-1)[0])


def scalar_str_from_npz(zf: np.lib.npyio.NpzFile, key: str) -> str:
    return str(np.asarray(zf[key]).reshape(-1)[0])


def validate_existing_run(
    row: pd.Series,
    partition_npz: Path,
    metadata_path: Path,
    counts_path: Path,
    partition_tsv: Path,
) -> dict | None:
    required_files = [partition_npz, metadata_path, counts_path]
    if os.environ.get("WRITE_PARTITION_TSV", "0") == "1":
        required_files.append(partition_tsv)
    missing = [path for path in required_files if not path.exists() or path.stat().st_size == 0]
    if missing:
        print(f"[rerun_incomplete] {row.run_id} missing {missing[0]}", flush=True)
        return None

    with np.load(partition_npz, allow_pickle=True) as zf:
        required_arrays = {"labels", "cell_ids", "row_index_in_full_z", "run_id", "resolution", "seed", "n_neighbors"}
        missing_arrays = sorted(required_arrays.difference(zf.files))
        if missing_arrays:
            print(f"[rerun_incomplete] {partition_npz} missing arrays {missing_arrays}", flush=True)
            return None
        observed = {
            "run_id": scalar_str_from_npz(zf, "run_id"),
            "resolution": scalar_float_from_npz(zf, "resolution"),
            "seed": scalar_int_from_npz(zf, "seed"),
            "n_neighbors": scalar_int_from_npz(zf, "n_neighbors"),
        }

    metadata = json.loads(metadata_path.read_text())
    expected = {
        "run_id": str(row.run_id),
        "method": "leiden",
        "algorithm": "leidenalg.RBConfigurationVertexPartition",
        "resolution": float(row.resolution),
        "seed": int(row.seed),
        "n_neighbors": int(row.n_neighbors),
        "graph_npz": str(row.graph_npz),
    }
    for key, expected_value in expected.items():
        if key == "resolution":
            if abs(float(metadata.get(key)) - expected_value) > 1e-12 or abs(observed[key] - expected_value) > 1e-12:
                raise SystemExit(f"Existing {row.run_id} has mismatched resolution")
            continue
        if metadata.get(key) != expected_value:
            raise SystemExit(
                f"Existing metadata for {row.run_id} has {key}={metadata.get(key)!r}, "
                f"expected {expected_value!r}"
            )
        if key in observed and observed[key] != expected_value:
            raise SystemExit(
                f"Existing partition NPZ for {row.run_id} has {key}={observed[key]!r}, "
                f"expected {expected_value!r}"
            )
    for provenance_key in ["threading", "package_versions"]:
        if provenance_key not in metadata:
            print(f"[warn_existing_without_provenance] {metadata_path} lacks {provenance_key}", flush=True)

    counts = pd.read_csv(counts_path, sep="\t")
    required_count_cols = {"run_id", "method", "resolution", "seed", "n_neighbors", "cluster", "n_cells", "fraction"}
    missing_count_cols = sorted(required_count_cols.difference(counts.columns))
    if missing_count_cols:
        print(f"[rerun_incomplete] {counts_path} missing columns {missing_count_cols}", flush=True)
        return None
    if int(counts["n_cells"].sum()) != int(metadata["n_cells"]):
        raise SystemExit(f"Existing cluster counts for {row.run_id} do not sum to n_cells")
    return {
        "run_id": str(row.run_id),
        "status": "skipped_existing",
        "partition_npz": str(partition_npz),
        "metadata_json": str(metadata_path),
        "cluster_counts_tsv": str(counts_path),
        **metadata,
    }


def run_one(row: pd.Series, graph_cache: dict[str, dict]) -> dict:
    run_id = str(row.run_id)
    partition_npz = Path(os.environ["PARTITION_NPZ_DIR"]) / f"{run_id}.npz"
    metadata_path = Path(os.environ["METADATA_DIR"]) / f"{run_id}.json"
    counts_path = Path(os.environ["CLUSTER_COUNT_DIR"]) / f"{run_id}.tsv"
    partition_tsv = Path(os.environ["PARTITION_TSV_DIR"]) / f"{run_id}.tsv"

    if os.environ.get("FORCE_RERUN", "0") != "1" and partition_npz.exists() and partition_npz.stat().st_size > 0:
        existing = validate_existing_run(row, partition_npz, metadata_path, counts_path, partition_tsv)
        if existing is not None:
            return existing

    graph_path = str(row.graph_npz)
    if graph_path not in graph_cache:
        print(f"[load_graph] {graph_path}", flush=True)
        graph_cache[graph_path] = load_graph(Path(graph_path))
        print(
            f"[graph_loaded] vertices={graph_cache[graph_path]['n_vertices']:,} "
            f"edges={graph_cache[graph_path]['n_edges']:,} "
            f"seconds={graph_cache[graph_path]['load_seconds']:.2f}",
            flush=True,
        )
    graph_data = graph_cache[graph_path]
    graph = graph_data["graph"]
    resolution = float(row.resolution)
    seed = int(row.seed)
    nn = int(row.n_neighbors)

    started = time.perf_counter()
    if os.environ["LEIDEN_PARTITION_TYPE"] != "RBConfigurationVertexPartition":
        raise SystemExit(f"Unsupported LEIDEN_PARTITION_TYPE={os.environ['LEIDEN_PARTITION_TYPE']!r}")
    part = leidenalg.find_partition(
        graph,
        leidenalg.RBConfigurationVertexPartition,
        weights=graph.es["weight"],
        resolution_parameter=resolution,
        seed=seed,
    )
    fit_seconds = time.perf_counter() - started
    labels = np.asarray(part.membership, dtype=np.int32)

    for path in [partition_npz.parent, metadata_path.parent, counts_path.parent, partition_tsv.parent]:
        path.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        partition_npz,
        labels=labels,
        row_index_in_full_z=graph_data["row_index"],
        row_index_in_full_z49=graph_data["row_index"],
        cell_ids=graph_data["cell_ids"],
        run_id=run_id,
        resolution=np.float64(resolution),
        seed=np.int64(seed),
        n_neighbors=np.int64(nn),
    )
    if os.environ.get("WRITE_PARTITION_TSV", "0") == "1":
        write_partition_tsv(partition_tsv, graph_data["row_index"], graph_data["cell_ids"], labels)

    counts = cluster_counts(labels, run_id, resolution, seed, nn)
    counts.to_csv(counts_path, sep="\t", index=False)
    sizes = counts["n_cells"].to_numpy()
    metadata = {
        "run_id": run_id,
        "method": "leiden",
        "algorithm": "leidenalg.RBConfigurationVertexPartition",
        "resolution": resolution,
        "seed": seed,
        "n_neighbors": nn,
        "n_cells": int(labels.size),
        "n_clusters": int(len(sizes)),
        "min_cluster_size": int(sizes.min()),
        "median_cluster_size": float(np.median(sizes)),
        "max_cluster_size": int(sizes.max()),
        "max_cluster_fraction": float(sizes.max() / labels.size),
        "n_singleton_clusters": int(np.sum(sizes == 1)),
        "fit_seconds": float(fit_seconds),
        "graph_npz": graph_path,
        "graph_metadata_json": graph_data["metadata_json"],
        "hostname": platform.node(),
        "threading": threading_report("step12a_leiden_sweep"),
        "package_versions": package_versions(["numpy", "pandas", "igraph", "leidenalg"]),
        "partition_npz": str(partition_npz),
        "partition_tsv": str(partition_tsv) if os.environ.get("WRITE_PARTITION_TSV", "0") == "1" else "",
        "cluster_counts_tsv": str(counts_path),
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
    graph_cache: dict[str, dict] = {}
    rows = []
    for _, row in sub.iterrows():
        rows.append(run_one(row, graph_cache))
    elapsed = time.perf_counter() - started
    summary_dir = Path(os.environ["SUMMARY_DIR"])
    summary_dir.mkdir(parents=True, exist_ok=True)
    bundle_path = summary_dir / f"{args.bundle_id}_summary.tsv"
    pd.DataFrame(rows).to_csv(bundle_path, sep="\t", index=False)
    print(f"[bundle_done] {args.bundle_id} rows={len(rows)} seconds={elapsed:.2f} summary={bundle_path}", flush=True)


if __name__ == "__main__":
    main()
