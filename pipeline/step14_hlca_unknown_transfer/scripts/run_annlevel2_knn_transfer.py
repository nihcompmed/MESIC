#!/usr/bin/env python3
"""Run one Step14 KNN label-transfer pass from cached reference/query matrices.

This script performs the shared Step14 nearest-neighbor voting procedure. It
does not extract HLCA H5AD data or project expression into MESIC Z space; those
cache-building operations are handled by ``prepare_annlevel2_query_caches.py``,
``cache_banovich_reference_scanvi.py``, and
``run_annlevel2_unknown_newp_local_transfer.py``.

Required inputs are a reference NPZ matrix, a query NPZ matrix, and a
cell-ID-keyed reference-label TSV. The Step14c wrapper uses this script for the
scANVI expression-space comparator with ``X_scanvi_emb`` features and
``ann_level_2`` labels.

Default transfer choices through the wrapper are Euclidean brute-force
50-nearest-neighbor voting, HLCA-style distance weighting, and uncertainty
threshold ``0.2``. The confidence rule is therefore top-label weight at least
``0.8``. Outputs are the per-cell assignment table plus compact candidate,
transferred-label, status-count, and summary files under the requested output
directory.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors


def repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "pyproject.toml").exists() and (parent / "pipeline").is_dir():
            return parent
    return here.parents[3]


ROOT = repo_root()


def display_path(path: Path | str | None) -> str | None:
    if path is None:
        return None
    path = Path(path)
    try:
        return str(path.resolve().relative_to(ROOT.resolve()))
    except (OSError, ValueError):
        return str(path)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Run kNN uncertainty label transfer for one ann_level_2 feature space.")
    p.add_argument("--reference-npz", required=True)
    p.add_argument("--reference-key", required=True)
    p.add_argument("--reference-cell-id-key", default="cell_ids")
    p.add_argument("--query-npz", required=True)
    p.add_argument("--query-key", required=True)
    p.add_argument("--query-cell-id-key", default="cell_ids")
    p.add_argument("--reference-labels-tsv", required=True)
    p.add_argument("--reference-label-cell-id-col", default="cell_id")
    p.add_argument("--reference-label-col", default=os.environ.get("LABEL_COL", "ann_level_2"))
    p.add_argument("--query-metadata-tsv", default=os.environ.get("QUERY_METADATA_TSV"))
    p.add_argument("--outdir", required=True)
    p.add_argument("--prefix", required=True)
    p.add_argument("--feature-space-name", required=True)
    p.add_argument("--k", type=int, default=int(os.environ.get("KNN_K", "50")))
    p.add_argument("--uncertainty-threshold", type=float, default=float(os.environ.get("KNN_UNCERTAINTY_THRESHOLD", "0.2")))
    p.add_argument("--weighting", choices=["hlca", "uniform", "inverse_distance"], default=os.environ.get("KNN_WEIGHTING", "hlca"))
    p.add_argument("--metric", default=os.environ.get("KNN_METRIC", "euclidean"))
    p.add_argument("--algorithm", default=os.environ.get("KNN_ALGORITHM", "brute"))
    p.add_argument("--n-jobs", type=int, default=int(os.environ.get("KNN_N_JOBS", "1")))
    p.add_argument("--chunk-size", type=int, default=int(os.environ.get("CHUNK_N_CELLS", "5000")))
    return p.parse_args()


def decode_array(values: np.ndarray) -> np.ndarray:
    return np.asarray([x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in values], dtype=object)


def label_sort_key(value: object) -> tuple[int, str]:
    return (0, str(value))


def compute_weights(distances: np.ndarray, weighting: str) -> np.ndarray:
    distances64 = np.asarray(distances, dtype=np.float64)
    if weighting == "uniform":
        weights = np.ones_like(distances64, dtype=np.float64)
    elif weighting == "inverse_distance":
        weights = 1.0 / np.maximum(distances64, 1e-12)
    elif weighting == "hlca":
        row_std = np.std(distances64, axis=1)
        weights = np.empty_like(distances64, dtype=np.float64)
        flat = row_std <= 1e-12
        if np.any(~flat):
            scale = (2.0 / row_std[~flat]) ** 2
            weights[~flat, :] = np.exp(-distances64[~flat, :] / scale[:, None])
        if np.any(flat):
            weights[flat, :] = 1.0
    else:
        raise ValueError(f"Unsupported weighting: {weighting}")
    denom = weights.sum(axis=1, keepdims=True)
    denom[denom <= 0] = 1.0
    return weights / denom


def predict_from_neighbors(distances: np.ndarray, indices: np.ndarray, labels: np.ndarray, classes: np.ndarray, weighting: str) -> pd.DataFrame:
    neighbor_labels = labels[indices]
    weights = compute_weights(distances, weighting)
    n = distances.shape[0]
    scores = np.zeros((n, len(classes)), dtype=np.float64)
    counts = np.zeros((n, len(classes)), dtype=np.int32)
    for j, cls in enumerate(classes):
        mask = neighbor_labels == cls
        scores[:, j] = np.where(mask, weights, 0.0).sum(axis=1)
        counts[:, j] = mask.sum(axis=1)

    best_j = scores.argmax(axis=1)
    row_i = np.arange(n)
    return pd.DataFrame(
        {
            "candidate_label": classes[best_j].astype(str),
            "candidate_confidence": scores[row_i, best_j],
            "transfer_uncertainty": np.maximum(1.0 - scores[row_i, best_j], 0.0),
            "unweighted_vote_fraction": counts[row_i, best_j] / distances.shape[1],
            "n_neighbors_for_candidate": counts[row_i, best_j],
            "nearest_distance": distances[:, 0],
            "kth_neighbor_distance": distances[:, -1],
            "mean_neighbor_distance": distances.mean(axis=1),
        }
    )


def write_count_table(df: pd.DataFrame, col: str, out: Path) -> pd.DataFrame:
    tab = df[col].value_counts(dropna=False).rename_axis(col).reset_index(name="n")
    tab["fraction"] = tab["n"] / len(df)
    tab.to_csv(out, sep="\t", index=False)
    return tab


def main() -> None:
    args = parse_args()
    started = time.time()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    with np.load(args.reference_npz, allow_pickle=True) as z:
        x_ref = np.asarray(z[args.reference_key], dtype=np.float32)
        ref_cell_ids = decode_array(np.asarray(z[args.reference_cell_id_key]))
    with np.load(args.query_npz, allow_pickle=True) as z:
        x_query = np.asarray(z[args.query_key], dtype=np.float32)
        query_cell_ids = decode_array(np.asarray(z[args.query_cell_id_key]))

    labels_df = pd.read_csv(args.reference_labels_tsv, sep="\t", usecols=[args.reference_label_cell_id_col, args.reference_label_col])
    label_series = labels_df.drop_duplicates(args.reference_label_cell_id_col).set_index(args.reference_label_cell_id_col)[args.reference_label_col]
    labels = label_series.reindex(pd.Index(ref_cell_ids, name=args.reference_label_cell_id_col))
    valid = labels.notna() & ~labels.astype(str).isin(["", "nan", "NA"])
    if not bool(valid.all()):
        x_ref = x_ref[valid.to_numpy()]
        ref_cell_ids = ref_cell_ids[valid.to_numpy()]
        labels = labels[valid]
    ref_labels = labels.astype(str).to_numpy(dtype=object)
    classes = np.asarray(sorted(pd.unique(ref_labels), key=label_sort_key), dtype=object)

    if x_ref.ndim != 2 or x_query.ndim != 2:
        raise ValueError(f"Expected 2D matrices, got reference={x_ref.shape}, query={x_query.shape}")
    if x_ref.shape[1] != x_query.shape[1]:
        raise ValueError(f"Feature mismatch: reference={x_ref.shape}, query={x_query.shape}")
    if args.k <= 0 or args.k >= x_ref.shape[0]:
        raise ValueError(f"k must be in [1, n_reference); got k={args.k}, n_reference={x_ref.shape[0]}")

    print(
        f"[fit] {args.feature_space_name}: reference={x_ref.shape}, query={x_query.shape}, "
        f"labels={len(classes)}, k={args.k}, threshold={args.uncertainty_threshold}",
        flush=True,
    )
    nn = NearestNeighbors(
        n_neighbors=args.k,
        metric=args.metric,
        algorithm=args.algorithm,
        n_jobs=args.n_jobs,
    )
    nn.fit(np.ascontiguousarray(x_ref, dtype=np.float32))

    chunks: list[pd.DataFrame] = []
    for start in range(0, x_query.shape[0], args.chunk_size):
        end = min(start + args.chunk_size, x_query.shape[0])
        print(f"[query] {start:,}-{end:,} / {x_query.shape[0]:,}", flush=True)
        distances, indices = nn.kneighbors(np.ascontiguousarray(x_query[start:end], dtype=np.float32), n_neighbors=args.k, return_distance=True)
        pred = predict_from_neighbors(distances, indices, ref_labels, classes, args.weighting)
        pred.insert(0, "row_index", np.arange(start, end, dtype=np.int64))
        pred.insert(1, "cell_id", query_cell_ids[start:end].astype(str))
        chunks.append(pred)

    assignments = pd.concat(chunks, ignore_index=True)
    assignments["transfer_status"] = np.where(assignments["transfer_uncertainty"] <= args.uncertainty_threshold, "confident", "low_confidence")
    assignments["transferred_label"] = assignments["candidate_label"].where(assignments["transfer_status"].eq("confident"), "low_confidence")

    assign_path = outdir / f"{args.prefix}_assignments.tsv.gz"
    assignments.to_csv(assign_path, sep="\t", index=False, compression="gzip")
    candidate_counts = write_count_table(assignments, "candidate_label", outdir / f"{args.prefix}_candidate_label_counts.tsv")
    transfer_counts = write_count_table(assignments, "transferred_label", outdir / f"{args.prefix}_transferred_label_counts.tsv")
    status_counts = write_count_table(assignments, "transfer_status", outdir / f"{args.prefix}_transfer_status_counts.tsv")

    merged_path = None
    if args.query_metadata_tsv and Path(args.query_metadata_tsv).exists():
        meta = pd.read_csv(args.query_metadata_tsv, sep="\t")
        keep_cols = ["cell_id"] + [c for c in meta.columns if c != "cell_id" and c not in assignments.columns]
        merged = assignments.merge(meta[keep_cols], on="cell_id", how="left")
        merged_path = outdir / f"{args.prefix}_assignments_with_metadata.tsv.gz"
        merged.to_csv(merged_path, sep="\t", index=False, compression="gzip")

    summary = {
        "feature_space": args.feature_space_name,
        "reference_npz": display_path(args.reference_npz),
        "reference_key": args.reference_key,
        "query_npz": display_path(args.query_npz),
        "query_key": args.query_key,
        "reference_labels_tsv": display_path(args.reference_labels_tsv),
        "reference_label_col": args.reference_label_col,
        "n_reference_cells": int(x_ref.shape[0]),
        "n_query_cells": int(x_query.shape[0]),
        "n_features": int(x_ref.shape[1]),
        "n_reference_labels": int(len(classes)),
        "reference_labels": [str(x) for x in classes],
        "k": int(args.k),
        "uncertainty_threshold": float(args.uncertainty_threshold),
        "weighting": args.weighting,
        "metric": args.metric,
        "algorithm": args.algorithm,
        "n_jobs": int(args.n_jobs),
        "chunk_size": int(args.chunk_size),
        "assignment_tsv": display_path(assign_path),
        "assignment_with_metadata_tsv": display_path(merged_path),
        "candidate_label_counts": candidate_counts.to_dict(orient="records"),
        "transferred_label_counts": transfer_counts.to_dict(orient="records"),
        "transfer_status_counts": status_counts.to_dict(orient="records"),
        "fraction_confident": float(assignments["transfer_status"].eq("confident").mean()),
        "median_candidate_confidence": float(assignments["candidate_confidence"].median()),
        "elapsed_seconds": float(time.time() - started),
    }
    with open(outdir / f"{args.prefix}_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
