#!/usr/bin/env python3
"""Precompute KNN and Leiden graph caches for the Step11 HLCA reference matrix.

Input:
    The Step09-generated Banovich/Kropski HLCA reference NPZ, normally
    ``results/step09_expression_projection/hlca_banovich_kropski/
    banovich_newP_corefiltered_for_leiden_precompute.npz``. The default matrix
    key is ``X_leiden``. By default the script requires Step09 metadata showing
    that the zero-core-overlap component C25 was dropped before graph
    construction.

Outputs:
    The script generates local/HPC graph caches under
    ``results/step11_hlca_reference_projection/precompute/``:

    * ``knn_neighbors_maxnn{K}_{metric}_{tag}.npz`` with neighbor indices and
      distances;
    * ``leiden_affinity_nn{k}_{metric}_{tag}.npz`` as a SciPy CSR sparse
      affinity matrix;
    * ``leiden_igraph_edges_nn{k}_{metric}_{tag}.npz`` with upper-triangle edge
      pairs, edge weights, cell IDs, row indices, and graph metadata;
    * ``summary/leiden_precompute_summary_{tag}.tsv`` and
      ``summary/run_summary_{tag}.json``.

Role:
    This script generates reproducible graph-precompute artifacts. It validates
    the Step09 reference input and also schema-checks reused cache files before
    accepting them.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import platform
import time
from pathlib import Path

import numpy as np
from scipy import sparse
from sklearn.neighbors import NearestNeighbors


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_Z_NPZ = (
    ROOT
    / "results"
    / "step09_expression_projection"
    / "hlca_banovich_kropski"
    / "banovich_newP_corefiltered_for_leiden_precompute.npz"
)
DEFAULT_OUTDIR = ROOT / "results" / "step11_hlca_reference_projection" / "precompute"
DEFAULT_SUMMARY_DIR = DEFAULT_OUTDIR / "summary"


def parse_ints(value: str) -> list[int]:
    vals = [int(x.strip()) for x in value.split(",") if x.strip()]
    if not vals:
        raise SystemExit("No n_neighbors values supplied.")
    return sorted(set(vals))


def sample_tag(sample_n: int) -> str:
    return "nfull" if sample_n <= 0 else f"n{sample_n}"


def require_file(path: Path, label: str) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit(f"Missing/empty {label}: {path}")


def relative_or_string(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


def scalar_int_from_npz(zf: np.lib.npyio.NpzFile, key: str) -> int:
    return int(np.asarray(zf[key]).reshape(-1)[0])


def scalar_str_from_npz(zf: np.lib.npyio.NpzFile, key: str) -> str:
    return str(np.asarray(zf[key]).reshape(-1)[0])


def load_reference_matrix(args: argparse.Namespace) -> tuple[np.ndarray, np.ndarray, np.ndarray, int, dict]:
    require_file(args.z_npz, "Step09 HLCA reference NPZ")
    with np.load(args.z_npz, allow_pickle=True) as zf:
        if args.matrix_key not in zf.files:
            raise SystemExit(f"Missing matrix key {args.matrix_key!r}; NPZ keys are {list(zf.files)}")
        x_full = np.asarray(zf[args.matrix_key], dtype=np.float32)
        cell_ids_full = np.asarray(zf["cell_ids"]).astype(str)
        if x_full.ndim != 2:
            raise SystemExit(f"{args.matrix_key} must be 2D, got {x_full.shape}")
        if x_full.shape[0] != len(cell_ids_full):
            raise SystemExit(f"{args.matrix_key} rows do not match cell_ids")
        if args.expected_n_features > 0 and x_full.shape[1] != args.expected_n_features:
            raise SystemExit(f"Expected {args.expected_n_features} features, got {x_full.shape[1]}")
        if args.require_core_filtered:
            required = {"retained_n_components", "dropped_component_1based", "kept_component_1based"}
            missing = sorted(required.difference(zf.files))
            if missing:
                raise SystemExit(
                    "Input NPZ lacks core-filter metadata "
                    f"{missing}; rerun Step09 HLCA projection first."
                )
            retained = int(np.asarray(zf["retained_n_components"]).reshape(-1)[0])
            dropped = np.asarray(zf["dropped_component_1based"], dtype=np.int32)
            kept = np.asarray(zf["kept_component_1based"], dtype=np.int32)
            if x_full.shape[1] != retained:
                raise SystemExit(f"{args.matrix_key} has {x_full.shape[1]} columns but retained={retained}")
            if args.expected_dropped_component_1based:
                expected_dropped = np.asarray(args.expected_dropped_component_1based, dtype=np.int32)
                if not np.array_equal(dropped, expected_dropped):
                    raise SystemExit(
                        "Dropped components do not match expectation: "
                        f"observed {dropped.tolist()}, expected {expected_dropped.tolist()}"
                    )
            meta = {
                "retained_n_components": retained,
                "dropped_component_1based": dropped.astype(int).tolist(),
                "kept_component_1based": kept.astype(int).tolist(),
            }
        else:
            meta = {}
    n_full = int(x_full.shape[0])
    if args.sample_n <= 0 or args.sample_n >= n_full:
        row_index = np.arange(n_full, dtype=np.int64)
    else:
        rng = np.random.default_rng(args.sample_seed)
        row_index = np.sort(rng.choice(n_full, size=args.sample_n, replace=False)).astype(np.int64)
    x = np.ascontiguousarray(x_full[row_index], dtype=np.float32)
    if not np.isfinite(x).all():
        raise SystemExit(f"{args.matrix_key} contains non-finite values")
    return x, cell_ids_full[row_index], row_index, n_full, meta


def validate_neighbor_cache(
    path: Path,
    max_nn: int,
    metric: str,
    cell_ids: np.ndarray,
    row_index: np.ndarray,
    n_full: int,
    n_features: int,
) -> tuple[np.ndarray, np.ndarray]:
    require_file(path, "neighbor cache")
    with np.load(path, allow_pickle=True) as zf:
        required = {
            "indices",
            "distances",
            "cell_ids",
            "row_index_in_full_z",
            "n_full_cells",
            "n_cells",
            "n_features",
            "max_n_neighbors",
            "metric",
        }
        missing = sorted(required.difference(zf.files))
        if missing:
            raise SystemExit(f"Neighbor cache {path} missing required arrays: {missing}")
        indices = np.asarray(zf["indices"], dtype=np.int32)
        distances = np.asarray(zf["distances"], dtype=np.float32)
        if indices.shape != (len(cell_ids), max_nn):
            raise SystemExit(f"Neighbor cache indices shape {indices.shape} != {(len(cell_ids), max_nn)}")
        if distances.shape != indices.shape:
            raise SystemExit(f"Neighbor cache distances shape {distances.shape} != indices shape {indices.shape}")
        if np.any(indices < 0) or np.any(indices >= len(cell_ids)):
            raise SystemExit(f"Neighbor cache {path} contains out-of-range indices")
        if not np.isfinite(distances).all() or np.any(distances < 0):
            raise SystemExit(f"Neighbor cache {path} contains invalid distances")
        if not np.array_equal(np.asarray(zf["cell_ids"]).astype(str), cell_ids.astype(str)):
            raise SystemExit(f"Neighbor cache {path} cell_ids do not match the current input/sample")
        if not np.array_equal(np.asarray(zf["row_index_in_full_z"], dtype=np.int64), row_index):
            raise SystemExit(f"Neighbor cache {path} row_index_in_full_z does not match the current input/sample")
        require_cache_equal(scalar_int_from_npz(zf, "n_full_cells"), n_full, f"{path} n_full_cells")
        require_cache_equal(scalar_int_from_npz(zf, "n_cells"), len(cell_ids), f"{path} n_cells")
        require_cache_equal(scalar_int_from_npz(zf, "n_features"), n_features, f"{path} n_features")
        require_cache_equal(scalar_int_from_npz(zf, "max_n_neighbors"), max_nn, f"{path} max_n_neighbors")
        require_cache_equal(scalar_str_from_npz(zf, "metric"), metric, f"{path} metric")
    return indices, distances


def require_cache_equal(observed: object, expected: object, label: str) -> None:
    if observed != expected:
        raise SystemExit(f"{label}: observed {observed!r}, expected {expected!r}")


def threading_report(args: argparse.Namespace) -> dict:
    return {
        "n_jobs": int(args.n_jobs),
        "STEP11_THREADS": os.environ.get("STEP11_THREADS", ""),
        "LOKY_MAX_CPU_COUNT": os.environ.get("LOKY_MAX_CPU_COUNT", ""),
        "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS", ""),
        "MKL_NUM_THREADS": os.environ.get("MKL_NUM_THREADS", ""),
        "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS", ""),
    }


def compute_neighbors(x: np.ndarray, max_nn: int, metric: str, n_jobs: int) -> tuple[np.ndarray, np.ndarray]:
    n = x.shape[0]
    if n <= max_nn:
        raise SystemExit(f"Need more cells than max_nn={max_nn}; got n={n}")
    started = time.perf_counter()
    model = NearestNeighbors(n_neighbors=max_nn + 1, metric=metric, n_jobs=n_jobs)
    model.fit(x)
    raw_dists, raw_indices = model.kneighbors(x, return_distance=True)
    indices = np.empty((n, max_nn), dtype=np.int32)
    distances = np.empty((n, max_nn), dtype=np.float32)
    for i in range(n):
        keep = raw_indices[i] != i
        row_idx = raw_indices[i, keep][:max_nn]
        row_dist = raw_dists[i, keep][:max_nn]
        if len(row_idx) != max_nn:
            raise SystemExit(f"Could not find {max_nn} non-self neighbors for row {i}")
        indices[i] = row_idx.astype(np.int32)
        distances[i] = row_dist.astype(np.float32)
    print(f"[neighbors] n={n:,} max_nn={max_nn} seconds={time.perf_counter() - started:.2f}", flush=True)
    return indices, distances


def load_metadata_json(zf: np.lib.npyio.NpzFile, key: str) -> dict:
    raw = scalar_str_from_npz(zf, key)
    try:
        return json.loads(raw)
    except json.JSONDecodeError as exc:
        raise SystemExit(f"Could not parse {key} as JSON") from exc


def validate_graph_cache(
    affinity_path: Path,
    graph_path: Path,
    nn: int,
    metric: str,
    weight_mode: str,
    tag: str,
    cell_ids: np.ndarray,
    row_index: np.ndarray,
    n_features: int,
    input_meta: dict,
) -> dict:
    require_file(affinity_path, "Leiden affinity cache")
    require_file(graph_path, "Leiden igraph edge cache")
    graph = sparse.load_npz(affinity_path)
    n = len(cell_ids)
    if graph.shape != (n, n):
        raise SystemExit(f"Affinity cache {affinity_path} shape {graph.shape} != {(n, n)}")
    if graph.dtype != np.float32:
        raise SystemExit(f"Affinity cache {affinity_path} dtype {graph.dtype} != float32")
    if graph.nnz == 0:
        raise SystemExit(f"Affinity cache {affinity_path} is empty")

    with np.load(graph_path, allow_pickle=True) as zf:
        required = {"edges", "weights", "cell_ids", "row_index_in_full_z", "n_vertices", "metadata_json"}
        missing = sorted(required.difference(zf.files))
        if missing:
            raise SystemExit(f"Edge cache {graph_path} missing required arrays: {missing}")
        edges = np.asarray(zf["edges"])
        weights = np.asarray(zf["weights"], dtype=np.float32)
        if edges.ndim != 2 or edges.shape[1] != 2:
            raise SystemExit(f"Edge cache {graph_path} edges must have shape n_edges x 2, got {edges.shape}")
        if weights.shape != (edges.shape[0],):
            raise SystemExit(f"Edge cache {graph_path} weights length does not match edges")
        if edges.size and (np.any(edges < 0) or np.any(edges >= n)):
            raise SystemExit(f"Edge cache {graph_path} contains out-of-range vertices")
        if not np.isfinite(weights).all() or np.any(weights <= 0):
            raise SystemExit(f"Edge cache {graph_path} contains invalid weights")
        if not np.array_equal(np.asarray(zf["cell_ids"]).astype(str), cell_ids.astype(str)):
            raise SystemExit(f"Edge cache {graph_path} cell_ids do not match the current input/sample")
        if not np.array_equal(np.asarray(zf["row_index_in_full_z"], dtype=np.int64), row_index):
            raise SystemExit(f"Edge cache {graph_path} row_index_in_full_z does not match the current input/sample")
        require_cache_equal(scalar_int_from_npz(zf, "n_vertices"), n, f"{graph_path} n_vertices")
        metadata = load_metadata_json(zf, "metadata_json")

    require_cache_equal(metadata.get("n_neighbors"), nn, f"{graph_path} metadata n_neighbors")
    require_cache_equal(metadata.get("n_vertices"), n, f"{graph_path} metadata n_vertices")
    require_cache_equal(metadata.get("metric"), metric, f"{graph_path} metadata metric")
    require_cache_equal(metadata.get("weight_mode"), weight_mode, f"{graph_path} metadata weight_mode")
    require_cache_equal(metadata.get("sample_tag"), tag, f"{graph_path} metadata sample_tag")
    require_cache_equal(metadata.get("n_features"), n_features, f"{graph_path} metadata n_features")
    for key, expected in input_meta.items():
        require_cache_equal(metadata.get(key), expected, f"{graph_path} metadata {key}")
    expected_edges = int(graph.nnz // 2)
    require_cache_equal(edges.shape[0], expected_edges, f"{graph_path} edge count")
    require_cache_equal(metadata.get("n_edges_undirected"), expected_edges, f"{graph_path} metadata edge count")
    return {
        "n_neighbors": nn,
        "n_vertices": n,
        "n_edges_undirected": expected_edges,
        "median_neighbor_distance": metadata.get("median_neighbor_distance", ""),
        "seconds": metadata.get("seconds", ""),
        "affinity_npz": relative_or_string(affinity_path),
        "igraph_edges_npz": relative_or_string(graph_path),
        "reused": True,
    }


def graph_from_neighbors(
    indices: np.ndarray,
    distances: np.ndarray,
    nn: int,
    weight_mode: str,
    metric: str,
) -> tuple[sparse.csr_matrix, dict]:
    started = time.perf_counter()
    n = indices.shape[0]
    use_indices = indices[:, :nn]
    use_distances = distances[:, :nn]
    sources = np.repeat(np.arange(n, dtype=np.int32), nn)
    targets = use_indices.reshape(-1).astype(np.int32)
    dist = use_distances.reshape(-1).astype(np.float32)
    if weight_mode == "exp_distance_median_scale":
        scale = float(np.median(dist))
        if not np.isfinite(scale) or scale <= 0:
            scale = 1.0
        weights = np.exp(-dist / scale).astype(np.float32)
    elif weight_mode == "connectivity":
        scale = float("nan")
        weights = np.ones_like(dist, dtype=np.float32)
    else:
        raise SystemExit(f"Unsupported weight_mode={weight_mode!r}")

    directed = sparse.csr_matrix((weights, (sources, targets)), shape=(n, n), dtype=np.float32)
    graph = directed.maximum(directed.T).tocsr()
    graph.setdiag(0)
    graph.eliminate_zeros()
    meta = {
        "n_neighbors": int(nn),
        "n_vertices": int(n),
        "n_edges_undirected": int(graph.nnz // 2),
        "metric": metric,
        "weight_mode": weight_mode,
        "median_neighbor_distance": scale,
        "seconds": float(time.perf_counter() - started),
    }
    return graph, meta


def save_edge_npz(graph: sparse.csr_matrix, meta: dict, cell_ids: np.ndarray, row_index: np.ndarray, path: Path) -> None:
    coo = sparse.triu(graph, k=1).tocoo()
    edges = np.column_stack([coo.row.astype(np.int64), coo.col.astype(np.int64)])
    weights = coo.data.astype(np.float32)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        path,
        edges=edges,
        weights=weights,
        cell_ids=cell_ids,
        row_index_in_full_z=row_index,
        row_index_in_full_z49=row_index,
        n_vertices=np.int64(graph.shape[0]),
        metadata_json=json.dumps(meta),
    )


def write_summary_tsv(rows: list[dict], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "n_neighbors",
        "n_vertices",
        "n_edges_undirected",
        "median_neighbor_distance",
        "seconds",
        "affinity_npz",
        "igraph_edges_npz",
        "reused",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fieldnames})


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--z-npz", type=Path, default=Path(os.environ.get("HLCA_REFERENCE_Z_NPZ", DEFAULT_Z_NPZ)))
    parser.add_argument("--matrix-key", default=os.environ.get("INPUT_MATRIX_KEY", "X_leiden"))
    parser.add_argument("--outdir", type=Path, default=Path(os.environ.get("OUTDIR", DEFAULT_OUTDIR)))
    parser.add_argument("--summary-dir", type=Path, default=Path(os.environ.get("SUMMARY_DIR", DEFAULT_SUMMARY_DIR)))
    parser.add_argument(
        "--n-neighbors",
        default=os.environ.get("N_NEIGHBORS_VALUES", "10,15,20,30,40"),
        help="Comma-separated neighbor counts.",
    )
    parser.add_argument("--metric", default=os.environ.get("METRIC", "euclidean"))
    parser.add_argument("--weight-mode", default=os.environ.get("WEIGHT_MODE", "exp_distance_median_scale"))
    parser.add_argument("--sample-n", type=int, default=int(os.environ.get("PRECOMPUTE_SAMPLE_N", "0")))
    parser.add_argument("--sample-seed", type=int, default=int(os.environ.get("PRECOMPUTE_SAMPLE_SEED", "20260822")))
    parser.add_argument("--expected-n-features", type=int, default=int(os.environ.get("EXPECTED_N_FEATURES", "49")))
    parser.add_argument(
        "--expected-dropped-component-1based",
        type=int,
        nargs="*",
        default=[25],
        help="Expected zero-core-overlap components dropped before graph construction.",
    )
    parser.add_argument("--n-jobs", type=int, default=int(os.environ.get("N_JOBS", "-1")))
    parser.add_argument("--force", action="store_true", default=os.environ.get("FORCE_RERUN", "0") == "1")
    parser.add_argument(
        "--allow-non-core-filtered",
        action="store_true",
        help="Do not require retained/dropped component metadata in the input NPZ.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.require_core_filtered = not args.allow_non_core_filtered
    args.outdir.mkdir(parents=True, exist_ok=True)
    args.summary_dir.mkdir(parents=True, exist_ok=True)

    nns = parse_ints(args.n_neighbors)
    max_nn = max(nns)
    tag = sample_tag(args.sample_n)
    x, cell_ids, row_index, n_full, input_meta = load_reference_matrix(args)
    threading = threading_report(args)

    neighbor_path = args.outdir / f"knn_neighbors_maxnn{max_nn}_{args.metric}_{tag}.npz"
    if args.force or not neighbor_path.exists():
        indices, distances = compute_neighbors(x, max_nn, args.metric, args.n_jobs)
        np.savez_compressed(
            neighbor_path,
            indices=indices,
            distances=distances,
            cell_ids=cell_ids,
            row_index_in_full_z=row_index,
            row_index_in_full_z49=row_index,
            n_full_cells=np.int64(n_full),
            n_cells=np.int64(x.shape[0]),
            n_features=np.int64(x.shape[1]),
            max_n_neighbors=np.int64(max_nn),
            metric=args.metric,
            threading_json=json.dumps(threading),
        )
    else:
        indices, distances = validate_neighbor_cache(
            path=neighbor_path,
            max_nn=max_nn,
            metric=args.metric,
            cell_ids=cell_ids,
            row_index=row_index,
            n_full=n_full,
            n_features=x.shape[1],
        )
        print(f"[reuse] {neighbor_path}", flush=True)

    graph_rows = []
    for nn in nns:
        affinity_path = args.outdir / f"leiden_affinity_nn{nn}_{args.metric}_{tag}.npz"
        graph_path = args.outdir / f"leiden_igraph_edges_nn{nn}_{args.metric}_{tag}.npz"
        if not args.force and affinity_path.exists() and graph_path.exists():
            cached_row = validate_graph_cache(
                affinity_path=affinity_path,
                graph_path=graph_path,
                nn=nn,
                metric=args.metric,
                weight_mode=args.weight_mode,
                tag=tag,
                cell_ids=cell_ids,
                row_index=row_index,
                n_features=x.shape[1],
                input_meta=input_meta,
            )
            print(f"[reuse] nn={nn}: {affinity_path} / {graph_path}", flush=True)
            graph_rows.append(cached_row)
            continue
        graph, meta = graph_from_neighbors(indices, distances, nn, args.weight_mode, args.metric)
        meta.update(
            {
                "sample_tag": tag,
                "neighbor_cache": relative_or_string(neighbor_path),
                "hostname": platform.node(),
                "z_npz": relative_or_string(args.z_npz),
                "input_matrix_key": args.matrix_key,
                "n_features": int(x.shape[1]),
                "threading": threading,
                **input_meta,
            }
        )
        sparse.save_npz(affinity_path, graph, compressed=True)
        save_edge_npz(graph, meta, cell_ids, row_index, graph_path)
        graph_rows.append(
            {
                "n_neighbors": nn,
                "n_vertices": meta["n_vertices"],
                "n_edges_undirected": meta["n_edges_undirected"],
                "median_neighbor_distance": meta["median_neighbor_distance"],
                "seconds": meta["seconds"],
                "affinity_npz": relative_or_string(affinity_path),
                "igraph_edges_npz": relative_or_string(graph_path),
                "reused": False,
            }
        )
        print(f"[graph] nn={nn} edges={meta['n_edges_undirected']:,} seconds={meta['seconds']:.2f}", flush=True)

    write_summary_tsv(graph_rows, args.summary_dir / f"leiden_precompute_summary_{tag}.tsv")
    run_summary = {
        "step": "step11_hlca_reference_projection",
        "operation": "precompute_hlca_reference_graphs",
        "sample_tag": tag,
        "n_cells": int(len(cell_ids)),
        "n_full_cells": int(n_full),
        "n_features": int(x.shape[1]),
        "n_neighbors_values": nns,
        "metric": args.metric,
        "weight_mode": args.weight_mode,
        "neighbor_cache": relative_or_string(neighbor_path),
        "threading": threading,
        "outputs": graph_rows,
        "input": {
            "z_npz": relative_or_string(args.z_npz),
            "matrix_key": args.matrix_key,
            **input_meta,
        },
    }
    (args.summary_dir / f"run_summary_{tag}.json").write_text(json.dumps(run_summary, indent=2) + "\n")
    print(json.dumps(run_summary, indent=2))


if __name__ == "__main__":
    main()
