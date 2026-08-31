#!/usr/bin/env python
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


def run_one(row: pd.Series, graph_cache: dict[str, dict]) -> dict:
    run_id = str(row.run_id)
    partition_npz = Path(os.environ["PARTITION_NPZ_DIR"]) / f"{run_id}.npz"
    metadata_path = Path(os.environ["METADATA_DIR"]) / f"{run_id}.json"
    counts_path = Path(os.environ["CLUSTER_COUNT_DIR"]) / f"{run_id}.tsv"
    partition_tsv = Path(os.environ["PARTITION_TSV_DIR"]) / f"{run_id}.tsv"

    if os.environ.get("FORCE_RERUN", "0") != "1" and partition_npz.exists() and partition_npz.stat().st_size > 0:
        return {"run_id": run_id, "status": "skipped_existing", "partition_npz": str(partition_npz)}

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
