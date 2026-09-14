#!/usr/bin/env python3
"""Project full-HLCA Unknown query cells into Step09 MESIC Z and transfer labels.

This script is Step14d. It consumes the Step14a query metadata cache, the
versioned full HLCA H5AD, the Step09 Banovich/Kropski 49-axis MESIC projection
NPZ, the Step09-prepared HLCA annotation CSR NPZ, and the Step12 final 0.95
Leiden-label table.

Processing:

1. project the full-HLCA ``ann_level_2 == Unknown`` query rows into the same
   49 retained MESIC axes as the Step09 Banovich/Kropski reference;
2. standardize query Z values with the Step09 reference mean and standard
   deviation;
3. build reference labels combining Step12 final clusters and HLCA
   ``ann_level_2`` annotations;
4. run Euclidean 50-nearest-neighbor voting in MESIC Z space for Step12 cluster
   labels and separately for HLCA ``ann_level_2`` labels;
5. join the MESIC cluster transfer to the Step14c scANVI ann_level_2 transfer
   for the confidence-category comparison.

The historical internal filenames use ``newP`` and ``z_blob``. In the current
public terminology these refer to the Step09 MESIC Z representation and Step12
final Leiden clusters. This script generates Step14 outputs; it does not read
Step15 manuscript-support files.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.neighbors import NearestNeighbors


def repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "pyproject.toml").exists() and (parent / "pipeline").is_dir():
            return parent
    return here.parents[3]


ROOT = repo_root()


def display_path(path: Path | str) -> str:
    path = Path(path)
    try:
        return str(path.resolve().relative_to(ROOT.resolve()))
    except (OSError, ValueError):
        return str(path)


DEFAULT_QUERY_METADATA = ROOT / "results/step14_hlca_unknown_transfer/query_cache/hlca_annlevel2_unknown_metadata.tsv.gz"
DEFAULT_FULL_H5AD = ROOT / "external_artifacts/hlca_full/hlca_lung_v1_0_full_2282447cells.h5ad"
DEFAULT_REFERENCE_NPZ = (
    ROOT
    / "results/step09_expression_projection/hlca_banovich_kropski"
    / "banovich_newP_corefiltered_for_leiden_precompute.npz"
)
DEFAULT_REFERENCE_ANNLEVELS_CSR = (
    ROOT
    / "external_artifacts/hlca_banovich_kropski"
    / "banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz"
)
DEFAULT_BLOB_LABELS = (
    ROOT
    / "results/step12_hlca_leiden_consensus/consensus/final_labels"
    / "final_consensus_labels_threshold_0p95.tsv"
)
DEFAULT_SCANVI_ANN2 = (
    ROOT
    / "results/step14_hlca_unknown_transfer"
    / "scanvi_ann_level_2_k50_u0p2_hlca_euclidean/scanvi_ann_level_2_assignments.tsv.gz"
)
DEFAULT_OUTDIR = ROOT / "results/step14_hlca_unknown_transfer"

SIX_BLOBS = {"C1", "C2", "C3", "C4", "C5", "C6"}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Project HLCA ann_level_2 Unknown cells into the newP corefiltered Z49 space and run kNN transfers."
    )
    p.add_argument("--query-metadata-tsv", default=os.environ.get("QUERY_METADATA_TSV", str(DEFAULT_QUERY_METADATA)))
    p.add_argument("--full-h5ad", default=os.environ.get("HLCA_FULL_H5AD", str(DEFAULT_FULL_H5AD)))
    p.add_argument(
        "--reference-npz",
        default=os.environ.get("STEP09_HLCA_REFERENCE_NPZ", os.environ.get("REFERENCE_NPZ", str(DEFAULT_REFERENCE_NPZ))),
    )
    p.add_argument("--reference-obs-tsv", default=os.environ.get("REFERENCE_OBS_TSV"))
    p.add_argument(
        "--reference-annlevels-csr-npz",
        default=os.environ.get("HLCA_BANOVICH_CSR_NPZ", str(DEFAULT_REFERENCE_ANNLEVELS_CSR)),
    )
    p.add_argument("--blob-labels-tsv", default=os.environ.get("STEP12_FINAL_LABELS_TSV", str(DEFAULT_BLOB_LABELS)))
    p.add_argument(
        "--scanvi-annlevel2-assignments",
        default=os.environ.get("SCANVI_ANNLEVEL2_ASSIGNMENTS", str(DEFAULT_SCANVI_ANN2)),
    )
    p.add_argument("--outdir", default=os.environ.get("STEP14_OUTDIR", str(DEFAULT_OUTDIR)))
    p.add_argument("--label-col", default="ann_level_2")
    p.add_argument("--unknown-value", default="Unknown")
    p.add_argument("--chunk-query-cells", type=int, default=int(os.environ.get("CHUNK_QUERY_CELLS", "1000")))
    p.add_argument("--knn-k", type=int, default=int(os.environ.get("KNN_K", "50")))
    p.add_argument("--uncertainty-threshold", type=float, default=float(os.environ.get("KNN_UNCERTAINTY_THRESHOLD", "0.2")))
    p.add_argument("--knn-weighting", choices=["hlca", "uniform", "inverse_distance"], default=os.environ.get("KNN_WEIGHTING", "hlca"))
    p.add_argument("--knn-metric", default=os.environ.get("KNN_METRIC", "euclidean"))
    p.add_argument("--knn-algorithm", default=os.environ.get("KNN_ALGORITHM", "brute"))
    p.add_argument("--knn-n-jobs", type=int, default=int(os.environ.get("KNN_N_JOBS", "8")))
    p.add_argument("--knn-chunk-size", type=int, default=int(os.environ.get("KNN_CHUNK_SIZE", "5000")))
    p.add_argument("--force-project", action="store_true")
    return p.parse_args()


def decode_value(value: object) -> str:
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def decode_array(values: np.ndarray) -> np.ndarray:
    return np.asarray([decode_value(x) for x in values], dtype=object)


def read_h5ad_column(parent: h5py.Group, name: str) -> np.ndarray:
    obj = parent[name]
    if isinstance(obj, h5py.Dataset):
        arr = obj[()]
        if arr.dtype.kind in {"S", "O", "U"}:
            return decode_array(arr)
        return np.asarray(arr)

    categories = decode_array(np.asarray(obj["categories"][()]))
    codes = np.asarray(obj["codes"][()])
    out = np.empty(codes.shape[0], dtype=object)
    ok = codes >= 0
    out[ok] = categories[codes[ok]]
    out[~ok] = ""
    return out.astype(str)


def scalar_str(value: object) -> str:
    arr = np.asarray(value)
    item = arr.ravel()[0] if arr.shape else arr.item()
    return decode_value(item)


def build_p_by_h5_var(
    h5_genes: np.ndarray,
    p_genes: np.ndarray,
    p_kept: np.ndarray,
    allowed_genes: set[str],
) -> tuple[np.ndarray, pd.DataFrame]:
    p_first: dict[str, int] = {}
    p_dup: set[str] = set()
    for i, gene in enumerate(p_genes.astype(str)):
        if gene in p_first:
            p_dup.add(gene)
        else:
            p_first[gene] = i

    seen_h5: set[str] = set()
    h5_dup: set[str] = set()
    rows = []
    p_by_h5 = np.zeros((len(h5_genes), p_kept.shape[1]), dtype=np.float32)
    for h5_i, gene in enumerate(h5_genes.astype(str)):
        if gene in seen_h5:
            h5_dup.add(gene)
            continue
        seen_h5.add(gene)
        if gene not in allowed_genes or gene not in p_first:
            continue
        p_i = p_first[gene]
        p_by_h5[h5_i, :] = p_kept[p_i, :]
        rows.append(
            {
                "gene": gene,
                "h5ad_gene_index": h5_i,
                "p_gene_index": p_i,
                "h5ad_duplicate_gene_symbol": gene in h5_dup,
                "p_duplicate_gene_symbol": gene in p_dup,
            }
        )
    return p_by_h5, pd.DataFrame(rows)


def get_x_shape(x: h5py.Group) -> tuple[int, int]:
    shape = x.attrs.get("shape")
    if shape is not None:
        return tuple(map(int, shape))
    return int(x["indptr"].shape[0] - 1), int(np.max(x["indices"][:])) + 1


def resolve_path(path_text: str) -> Path:
    path = Path(path_text)
    if path.exists():
        return path
    if not path.is_absolute():
        rooted = ROOT / path
        if rooted.exists():
            return rooted
    marker = "/GeneSPAR/"
    if marker in path_text:
        remapped = ROOT / path_text.split(marker, 1)[1]
        if remapped.exists():
            return remapped
    raise FileNotFoundError(path_text)


def expected_projection_summary(args: argparse.Namespace) -> dict[str, object]:
    return {
        "query_metadata_tsv": display_path(Path(args.query_metadata_tsv)),
        "full_h5ad": display_path(Path(args.full_h5ad)),
        "reference_npz": display_path(Path(args.reference_npz)),
    }


def validate_existing_projection_cache(
    *,
    summary_path: Path,
    query_npz: Path,
    matched_genes_tsv: Path,
    args: argparse.Namespace,
) -> dict:
    summary = json.loads(summary_path.read_text())
    expected = expected_projection_summary(args)
    mismatches = {
        key: {"expected": value, "observed": summary.get(key)}
        for key, value in expected.items()
        if summary.get(key) != value
    }
    if mismatches:
        raise RuntimeError(
            "Existing Step14 MESIC query projection cache does not match requested inputs. "
            f"Use --force-project to rebuild. Mismatches: {mismatches}"
        )
    if not matched_genes_tsv.exists() or matched_genes_tsv.stat().st_size == 0:
        raise RuntimeError(f"Existing projection summary is present but matched-gene TSV is missing: {matched_genes_tsv}")
    with np.load(query_npz, allow_pickle=False) as zf:
        required = {"Z_raw", "X_leiden", "cell_ids", "row_indices_in_full_hlca"}
        missing = required.difference(zf.files)
        if missing:
            raise RuntimeError(f"Existing Step14 MESIC query projection NPZ is missing keys: {sorted(missing)}")
        x_shape = tuple(np.asarray(zf["X_leiden"]).shape)
        n_cell_ids = int(np.asarray(zf["cell_ids"]).shape[0])
    if "n_query_cells" in summary and int(summary["n_query_cells"]) != x_shape[0]:
        raise RuntimeError(
            f"Projection summary n_query_cells={summary['n_query_cells']}, but query NPZ has {x_shape[0]:,} rows."
        )
    if "n_features" in summary and int(summary["n_features"]) != x_shape[1]:
        raise RuntimeError(
            f"Projection summary n_features={summary['n_features']}, but query NPZ has {x_shape[1]:,} columns."
        )
    if n_cell_ids != x_shape[0]:
        raise RuntimeError(f"Projection NPZ cell_ids length {n_cell_ids:,} != X_leiden rows {x_shape[0]:,}")
    return summary


def project_query_if_needed(args: argparse.Namespace, outdir: Path) -> tuple[Path, dict]:
    query_npz = outdir / "query_cache/hlca_annlevel2_unknown_newP_corefiltered_z49.npz"
    summary_path = outdir / "query_cache/projection_summary.json"
    matched_path = outdir / "query_cache/matched_genes_annlevel2_unknown_hlca_to_newP_corefiltered.tsv"
    if query_npz.exists() and summary_path.exists() and not args.force_project:
        summary = validate_existing_projection_cache(
            summary_path=summary_path,
            query_npz=query_npz,
            matched_genes_tsv=matched_path,
            args=args,
        )
        return query_npz, summary

    started = time.time()
    query_npz.parent.mkdir(parents=True, exist_ok=True)

    query_metadata_tsv = resolve_path(args.query_metadata_tsv)
    full_h5ad = resolve_path(args.full_h5ad)
    reference_npz = resolve_path(args.reference_npz)
    meta = pd.read_csv(query_metadata_tsv, sep="\t")
    needed = {"cell_id", "row_index_in_full_hlca", args.label_col}
    missing = needed.difference(meta.columns)
    if missing:
        raise ValueError(f"Missing query metadata columns: {sorted(missing)}")
    query_meta = meta[meta[args.label_col].astype(str).eq(args.unknown_value)].copy()
    query_meta = query_meta.sort_values("row_index").reset_index(drop=True)
    if query_meta.empty:
        raise ValueError(f"No rows with {args.label_col} == {args.unknown_value!r}")

    full_rows = query_meta["row_index_in_full_hlca"].to_numpy(dtype=np.int64)
    cell_ids = query_meta["cell_id"].astype(str).to_numpy(dtype=str)
    if np.any(np.diff(full_rows) < 0):
        raise ValueError("Expected query rows to be sorted by full HLCA row index")

    with np.load(reference_npz, allow_pickle=True) as ref:
        z_mean = np.asarray(ref["z_standardize_mean"], dtype=np.float32)
        z_sd = np.asarray(ref["z_standardize_sd"], dtype=np.float32)
        matched_genes = np.asarray(ref["matched_genes"]).astype(str)
        kept = np.asarray(ref["kept_component_0based"], dtype=np.int64)
        p_path = resolve_path(scalar_str(ref["p_path"]))
        ref_cell_ids = decode_array(np.asarray(ref["cell_ids"]))
        ref_shape = tuple(np.asarray(ref["X_leiden"]).shape)

    with np.load(p_path, allow_pickle=True) as pz:
        p_genes = np.asarray(pz["genes"]).astype(str)
        p_full = np.asarray(pz["P"], dtype=np.float32)
    p_kept = p_full[:, kept]
    if p_kept.shape[1] != z_mean.shape[0]:
        raise ValueError(f"Kept P columns={p_kept.shape[1]}, reference standardized dim={z_mean.shape[0]}")

    z_raw_parts: list[np.ndarray] = []
    z_std_parts: list[np.ndarray] = []
    nnz_total = 0

    with h5py.File(full_h5ad, "r") as h5:
        h5_genes = read_h5ad_column(h5["var"], "feature_name").astype(str)
        p_by_h5, matched = build_p_by_h5_var(h5_genes, p_genes, p_kept, set(matched_genes))
        matched.to_csv(matched_path, sep="\t", index=False)

        x = h5["X"]
        n_obs, n_vars = get_x_shape(x)
        if n_vars != p_by_h5.shape[0]:
            raise ValueError(f"X n_vars={n_vars}, p_by_h5 rows={p_by_h5.shape[0]}")
        if np.any(full_rows < 0) or np.any(full_rows >= n_obs):
            raise ValueError("Selected full row index outside HLCA X")

        indptr_all = x["indptr"][:]
        for start in range(0, full_rows.size, args.chunk_query_cells):
            end = min(start + args.chunk_query_cells, full_rows.size)
            rows = full_rows[start:end]
            data_parts = []
            index_parts = []
            indptr = [0]
            for row in rows:
                data_start = int(indptr_all[row])
                data_end = int(indptr_all[row + 1])
                index_parts.append(x["indices"][data_start:data_end].astype(np.int32, copy=False))
                data_parts.append(x["data"][data_start:data_end].astype(np.float32, copy=False))
                indptr.append(indptr[-1] + (data_end - data_start))
            if data_parts:
                data = np.concatenate(data_parts) if len(data_parts) > 1 else data_parts[0]
                indices = np.concatenate(index_parts) if len(index_parts) > 1 else index_parts[0]
            else:
                data = np.array([], dtype=np.float32)
                indices = np.array([], dtype=np.int32)
            x_chunk = sparse.csr_matrix(
                (data, indices, np.asarray(indptr, dtype=np.int64)),
                shape=(end - start, n_vars),
                dtype=np.float32,
            )
            nnz_total += int(x_chunk.nnz)
            z_raw = (x_chunk @ p_by_h5).astype(np.float32)
            z_std = ((z_raw - z_mean) / z_sd).astype(np.float32)
            z_raw_parts.append(z_raw)
            z_std_parts.append(z_std)
            print(
                f"[project] query cells {end:,}/{full_rows.size:,}; "
                f"chunk nnz={x_chunk.nnz:,}; elapsed={time.time() - started:.1f}s",
                flush=True,
            )

    z_raw_all = np.vstack(z_raw_parts).astype(np.float32)
    z_std_all = np.vstack(z_std_parts).astype(np.float32)
    np.savez_compressed(
        query_npz,
        Z_raw=z_raw_all,
        X_leiden=z_std_all,
        cell_ids=cell_ids,
        row_indices_in_full_hlca=full_rows,
        z_standardize_mean=z_mean,
        z_standardize_sd=z_sd,
        matched_genes=matched_genes,
        kept_component_0based=kept,
        kept_component_1based=kept + 1,
        p_path=str(p_path),
        reference_npz=display_path(reference_npz),
    )

    summary = {
        "step": "project_annlevel2_unknown_cells_to_newP_corefiltered_z49",
        "query_metadata_tsv": display_path(query_metadata_tsv),
        "full_h5ad": display_path(full_h5ad),
        "reference_npz": display_path(reference_npz),
        "p_npz": display_path(p_path),
        "query_npz": display_path(query_npz),
        "n_query_cells": int(full_rows.size),
        "n_features": int(z_std_all.shape[1]),
        "n_reference_cells": int(ref_shape[0]),
        "n_reference_features": int(ref_shape[1]),
        "n_reference_matched_genes": int(len(matched_genes)),
        "n_hlca_matched_genes": int(pd.read_csv(matched_path, sep="\t").shape[0]),
        "kept_component_1based": [int(x) for x in kept + 1],
        "dropped_component_1based": [int(x + 1) for x in sorted(set(range(50)).difference(set(kept)))],
        "query_nnz_total": int(nnz_total),
        "elapsed_seconds": float(time.time() - started),
        "reference_cell_id_count": int(ref_cell_ids.size),
        "matched_genes_tsv": display_path(matched_path),
    }
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)
    return query_npz, summary


def compute_weights(distances: np.ndarray, weighting: str) -> np.ndarray:
    distances64 = np.asarray(distances, dtype=np.float64)
    if weighting == "uniform":
        weights = np.ones_like(distances64)
    elif weighting == "inverse_distance":
        weights = 1.0 / np.maximum(distances64, 1e-12)
    elif weighting == "hlca":
        row_std = np.std(distances64, axis=1)
        weights = np.empty_like(distances64)
        flat = row_std <= 1e-12
        if np.any(~flat):
            scale = (2.0 / row_std[~flat]) ** 2
            weights[~flat, :] = np.exp(-distances64[~flat, :] / scale[:, None])
        if np.any(flat):
            weights[flat, :] = 1.0
    else:
        raise ValueError(weighting)
    denom = weights.sum(axis=1, keepdims=True)
    denom[denom <= 0] = 1.0
    return weights / denom


def predict_from_neighbors(
    distances: np.ndarray,
    indices: np.ndarray,
    labels: np.ndarray,
    classes: np.ndarray,
    weighting: str,
) -> pd.DataFrame:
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


def count_table(df: pd.DataFrame, col: str, out: Path) -> pd.DataFrame:
    tab = df[col].value_counts(dropna=False).rename_axis(col).reset_index(name="n")
    tab["fraction"] = tab["n"] / len(df)
    tab.to_csv(out, sep="\t", index=False)
    return tab


def run_transfer(
    *,
    args: argparse.Namespace,
    reference_npz: Path,
    query_npz: Path,
    reference_labels: pd.Series,
    label_name: str,
    feature_space_name: str,
    outdir: Path,
    query_metadata_tsv: Path,
) -> dict:
    started = time.time()
    outdir.mkdir(parents=True, exist_ok=True)
    with np.load(reference_npz, allow_pickle=True) as z:
        x_ref = np.asarray(z["X_leiden"], dtype=np.float32)
        ref_cell_ids = decode_array(np.asarray(z["cell_ids"]))
    with np.load(query_npz, allow_pickle=True) as z:
        x_query = np.asarray(z["X_leiden"], dtype=np.float32)
        query_cell_ids = decode_array(np.asarray(z["cell_ids"]))

    labels = reference_labels.reindex(pd.Index(ref_cell_ids, name="cell_id"))
    valid = labels.notna() & ~labels.astype(str).isin(["", "nan", "NA"])
    x_ref = x_ref[valid.to_numpy()]
    ref_labels = labels[valid].astype(str).to_numpy(dtype=object)
    classes = np.asarray(sorted(pd.unique(ref_labels), key=str), dtype=object)

    if x_ref.shape[1] != x_query.shape[1]:
        raise ValueError(f"Feature mismatch: reference={x_ref.shape}, query={x_query.shape}")
    print(
        f"[fit] {feature_space_name}: reference={x_ref.shape}, query={x_query.shape}, "
        f"labels={len(classes)}, k={args.knn_k}",
        flush=True,
    )
    nn = NearestNeighbors(
        n_neighbors=args.knn_k,
        metric=args.knn_metric,
        algorithm=args.knn_algorithm,
        n_jobs=args.knn_n_jobs,
    )
    nn.fit(np.ascontiguousarray(x_ref, dtype=np.float32))

    chunks = []
    for start in range(0, x_query.shape[0], args.knn_chunk_size):
        end = min(start + args.knn_chunk_size, x_query.shape[0])
        print(f"[query:{label_name}] {start:,}-{end:,}/{x_query.shape[0]:,}", flush=True)
        distances, indices = nn.kneighbors(
            np.ascontiguousarray(x_query[start:end], dtype=np.float32),
            n_neighbors=args.knn_k,
            return_distance=True,
        )
        pred = predict_from_neighbors(distances, indices, ref_labels, classes, args.knn_weighting)
        pred.insert(0, "row_index", np.arange(start, end, dtype=np.int64))
        pred.insert(1, "cell_id", query_cell_ids[start:end].astype(str))
        chunks.append(pred)

    assignments = pd.concat(chunks, ignore_index=True)
    assignments["transfer_status"] = np.where(
        assignments["transfer_uncertainty"] <= args.uncertainty_threshold,
        "confident",
        "low_confidence",
    )
    assignments["transferred_label"] = assignments["candidate_label"].where(
        assignments["transfer_status"].eq("confident"),
        "low_confidence",
    )

    prefix = f"{feature_space_name}_{label_name}"
    assign_path = outdir / f"{prefix}_assignments.tsv.gz"
    assignments.to_csv(assign_path, sep="\t", index=False, compression="gzip")
    candidate_counts = count_table(assignments, "candidate_label", outdir / f"{prefix}_candidate_label_counts.tsv")
    transfer_counts = count_table(assignments, "transferred_label", outdir / f"{prefix}_transferred_label_counts.tsv")
    status_counts = count_table(assignments, "transfer_status", outdir / f"{prefix}_transfer_status_counts.tsv")

    meta = pd.read_csv(query_metadata_tsv, sep="\t")
    keep_cols = ["cell_id"] + [c for c in meta.columns if c != "cell_id" and c not in assignments.columns]
    merged = assignments.merge(meta[keep_cols], on="cell_id", how="left", validate="one_to_one")
    merged_path = outdir / f"{prefix}_assignments_with_metadata.tsv.gz"
    merged.to_csv(merged_path, sep="\t", index=False, compression="gzip")

    summary = {
        "feature_space": feature_space_name,
        "label_name": label_name,
        "reference_npz": display_path(reference_npz),
        "query_npz": display_path(query_npz),
        "n_reference_cells_before_label_filter": int(ref_cell_ids.size),
        "n_reference_cells_after_label_filter": int(x_ref.shape[0]),
        "n_query_cells": int(x_query.shape[0]),
        "n_features": int(x_query.shape[1]),
        "reference_labels": [str(x) for x in classes],
        "k": int(args.knn_k),
        "uncertainty_threshold": float(args.uncertainty_threshold),
        "weighting": args.knn_weighting,
        "metric": args.knn_metric,
        "algorithm": args.knn_algorithm,
        "n_jobs": int(args.knn_n_jobs),
        "assignment_tsv": display_path(assign_path),
        "assignment_with_metadata_tsv": display_path(merged_path),
        "candidate_label_counts": candidate_counts.to_dict(orient="records"),
        "transferred_label_counts": transfer_counts.to_dict(orient="records"),
        "transfer_status_counts": status_counts.to_dict(orient="records"),
        "fraction_confident": float(assignments["transfer_status"].eq("confident").mean()),
        "median_candidate_confidence": float(assignments["candidate_confidence"].median()),
        "elapsed_seconds": float(time.time() - started),
    }
    (outdir / f"{prefix}_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)
    return summary


def make_reference_label_series(args: argparse.Namespace, outdir: Path) -> tuple[pd.Series, pd.Series, Path]:
    outdir.mkdir(parents=True, exist_ok=True)
    with np.load(args.reference_npz, allow_pickle=True) as ref:
        ref_cell_ids = decode_array(np.asarray(ref["cell_ids"]))

    if args.reference_obs_tsv:
        obs = pd.read_csv(resolve_path(args.reference_obs_tsv), sep="\t", usecols=["cell_id", "ann_level_2"])
        ann2 = obs.drop_duplicates("cell_id").set_index("cell_id")["ann_level_2"].astype(str)
    else:
        annlevels_npz = resolve_path(args.reference_annlevels_csr_npz)
        with np.load(annlevels_npz, allow_pickle=True) as ref_ann:
            required = {"cell_ids", "ann_level_2"}
            missing = required.difference(ref_ann.files)
            if missing:
                raise ValueError(f"Reference annotation NPZ missing keys {sorted(missing)}: {annlevels_npz}")
            ann_cell_ids = decode_array(np.asarray(ref_ann["cell_ids"]))
            ann2_values = decode_array(np.asarray(ref_ann["ann_level_2"]))
        ann2 = pd.Series(ann2_values, index=ann_cell_ids, name="ann_level_2")

    blob = pd.read_csv(resolve_path(args.blob_labels_tsv), sep="\t")
    if len(blob) != ref_cell_ids.size:
        raise ValueError(f"Blob label rows={len(blob):,}, reference cells={ref_cell_ids.size:,}")
    if not np.array_equal(blob["cell_index"].to_numpy(dtype=np.int64), np.arange(ref_cell_ids.size, dtype=np.int64)):
        raise ValueError("Blob label cell_index is not 0..n-1")
    blob_series = pd.Series(blob["leiden_final_label"].astype(str).to_numpy(), index=ref_cell_ids, name="newp_leiden_final_label")

    labels_out = outdir / "reference_labels_newP_corefiltered_consensus95_and_annlevel2.tsv"
    pd.DataFrame(
        {
            "cell_id": ref_cell_ids,
            "newp_leiden_final_label": blob_series.reindex(ref_cell_ids).to_numpy(),
            "ann_level_2": ann2.reindex(ref_cell_ids).astype(str).to_numpy(),
        }
    ).to_csv(labels_out, sep="\t", index=False)
    return blob_series, ann2, labels_out


def compare_with_scanvi(args: argparse.Namespace, outdir: Path, blob_summary: dict) -> dict:
    blob_path = Path(blob_summary["assignment_with_metadata_tsv"])
    if not blob_path.exists():
        blob_path = ROOT / blob_path
    try:
        scanvi_assignments = resolve_path(args.scanvi_annlevel2_assignments)
    except FileNotFoundError:
        return {"skipped": True, "reason": "scanvi ann_level_2 assignments not found"}

    compare_dir = outdir / "comparison_newP_blob_vs_scanvi_annlevel2"
    compare_dir.mkdir(parents=True, exist_ok=True)
    z = pd.read_csv(
        blob_path,
        sep="\t",
        usecols=[
            "cell_id",
            "ann_level_2",
            "candidate_label",
            "candidate_confidence",
            "transfer_uncertainty",
            "transfer_status",
            "transferred_label",
        ],
    )
    x = pd.read_csv(
        scanvi_assignments,
        sep="\t",
        usecols=[
            "cell_id",
            "candidate_label",
            "candidate_confidence",
            "transfer_uncertainty",
            "transfer_status",
            "transferred_label",
        ],
    )
    z = z.rename(
        columns={
            "candidate_label": "z_blob_candidate_label",
            "candidate_confidence": "z_blob_candidate_confidence",
            "transfer_uncertainty": "z_blob_uncertainty",
            "transfer_status": "z_blob_transfer_status",
            "transferred_label": "z_blob_transferred_label",
        }
    )
    x = x.rename(
        columns={
            "candidate_label": "x_annlevel2_candidate_label",
            "candidate_confidence": "x_annlevel2_candidate_confidence",
            "transfer_uncertainty": "x_annlevel2_uncertainty",
            "transfer_status": "x_annlevel2_transfer_status",
            "transferred_label": "x_annlevel2_transferred_label",
        }
    )
    joined = z.merge(x, on="cell_id", how="inner", validate="one_to_one")
    if len(joined) != len(z) or len(joined) != len(x):
        raise ValueError(f"ScanVI comparison join mismatch: z={len(z):,}, x={len(x):,}, joined={len(joined):,}")

    joined["z_blob_confident_any"] = joined["z_blob_transfer_status"].eq("confident")
    joined["z_blob_confident_six"] = joined["z_blob_confident_any"] & joined["z_blob_transferred_label"].isin(SIX_BLOBS)
    joined["z_blob_confident_uncertain"] = joined["z_blob_confident_any"] & joined["z_blob_transferred_label"].eq("uncertain")
    joined["x_annlevel2_confident"] = joined["x_annlevel2_transfer_status"].eq("confident")

    joined["six_blob_vs_x_category"] = "neither_x_annlevel2_nor_z_six_blob_confident"
    joined.loc[joined["z_blob_confident_six"] & joined["x_annlevel2_confident"], "six_blob_vs_x_category"] = "both_x_annlevel2_and_z_six_blob_confident"
    joined.loc[joined["z_blob_confident_six"] & ~joined["x_annlevel2_confident"], "six_blob_vs_x_category"] = "z_six_blob_confident_x_annlevel2_not"
    joined.loc[~joined["z_blob_confident_six"] & joined["x_annlevel2_confident"], "six_blob_vs_x_category"] = "x_annlevel2_confident_z_six_blob_not"

    joined_path = compare_dir / "annlevel2_unknown_x_scanvi_annlevel2_vs_newP_blob_transfer_joined.tsv.gz"
    joined.to_csv(joined_path, sep="\t", index=False, compression="gzip")
    six_counts = count_table(joined, "six_blob_vs_x_category", compare_dir / "six_blob_vs_scanvi_annlevel2_confidence_category_counts.tsv")
    z_counts = count_table(joined, "z_blob_transferred_label", compare_dir / "newP_blob_transferred_label_counts.tsv")
    x_counts = count_table(joined, "x_annlevel2_transferred_label", compare_dir / "scanvi_annlevel2_transferred_label_counts.tsv")

    summary_rows = [
        ("n_cells", len(joined)),
        ("z_blob_confident_six", int(joined["z_blob_confident_six"].sum())),
        ("z_blob_confident_six_fraction", float(joined["z_blob_confident_six"].mean())),
        ("z_blob_confident_any_including_uncertain", int(joined["z_blob_confident_any"].sum())),
        ("z_blob_confident_any_including_uncertain_fraction", float(joined["z_blob_confident_any"].mean())),
        ("z_blob_confident_uncertain", int(joined["z_blob_confident_uncertain"].sum())),
        ("x_annlevel2_confident", int(joined["x_annlevel2_confident"].sum())),
        ("x_annlevel2_confident_fraction", float(joined["x_annlevel2_confident"].mean())),
        ("both_x_annlevel2_and_z_six_blob_confident", int((joined["x_annlevel2_confident"] & joined["z_blob_confident_six"]).sum())),
        ("z_six_blob_confident_x_annlevel2_not", int((~joined["x_annlevel2_confident"] & joined["z_blob_confident_six"]).sum())),
        ("x_annlevel2_confident_z_six_blob_not", int((joined["x_annlevel2_confident"] & ~joined["z_blob_confident_six"]).sum())),
        ("neither_x_annlevel2_nor_z_six_blob_confident", int((~joined["x_annlevel2_confident"] & ~joined["z_blob_confident_six"]).sum())),
        ("pearson_uncertainty", float(joined["x_annlevel2_uncertainty"].corr(joined["z_blob_uncertainty"], method="pearson"))),
        ("spearman_uncertainty", float(joined["x_annlevel2_uncertainty"].corr(joined["z_blob_uncertainty"], method="spearman"))),
    ]
    summary_df = pd.DataFrame(summary_rows, columns=["metric", "value"])
    summary_tsv = compare_dir / "annlevel2_unknown_x_scanvi_annlevel2_vs_newP_blob_transfer_summary.tsv"
    summary_df.to_csv(summary_tsv, sep="\t", index=False)
    payload = {
        "joined_tsv": display_path(joined_path),
        "summary_tsv": display_path(summary_tsv),
        "six_blob_category_counts": six_counts.to_dict(orient="records"),
        "newP_blob_transferred_label_counts": z_counts.to_dict(orient="records"),
        "scanvi_annlevel2_transferred_label_counts": x_counts.to_dict(orient="records"),
        "summary": summary_df.to_dict(orient="records"),
    }
    (compare_dir / "annlevel2_unknown_x_scanvi_annlevel2_vs_newP_blob_transfer_summary.json").write_text(
        json.dumps(payload, indent=2) + "\n"
    )
    print(json.dumps(payload, indent=2), flush=True)
    return payload


def main() -> None:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    for path_text in [
        args.query_metadata_tsv,
        args.full_h5ad,
        args.reference_npz,
        args.reference_annlevels_csr_npz if not args.reference_obs_tsv else args.reference_obs_tsv,
        args.blob_labels_tsv,
    ]:
        resolve_path(path_text)

    query_npz, projection_summary = project_query_if_needed(args, outdir)
    blob_labels, ann2_labels, labels_out = make_reference_label_series(args, outdir / "reference")

    blob_summary = run_transfer(
        args=args,
        reference_npz=resolve_path(args.reference_npz),
        query_npz=query_npz,
        reference_labels=blob_labels,
        label_name="newP_blob",
        feature_space_name="newP_corefiltered_z49",
        outdir=outdir / "newP_corefiltered_blob_k50_u0p2_hlca_euclidean",
        query_metadata_tsv=resolve_path(args.query_metadata_tsv),
    )
    ann2_summary = run_transfer(
        args=args,
        reference_npz=resolve_path(args.reference_npz),
        query_npz=query_npz,
        reference_labels=ann2_labels,
        label_name="ann_level_2",
        feature_space_name="newP_corefiltered_z49",
        outdir=outdir / "newP_corefiltered_ann_level_2_k50_u0p2_hlca_euclidean",
        query_metadata_tsv=resolve_path(args.query_metadata_tsv),
    )
    comparison = compare_with_scanvi(args, outdir, blob_summary)

    run_summary = {
        "projection": projection_summary,
        "reference_labels_tsv": display_path(labels_out),
        "blob_transfer_summary_json": display_path(
            outdir
            / "newP_corefiltered_blob_k50_u0p2_hlca_euclidean"
            / "newP_corefiltered_z49_newP_blob_summary.json"
        ),
        "ann_level_2_transfer_summary_json": display_path(
            outdir
            / "newP_corefiltered_ann_level_2_k50_u0p2_hlca_euclidean"
            / "newP_corefiltered_z49_ann_level_2_summary.json"
        ),
        "comparison": comparison,
    }
    (outdir / "run_summary.json").write_text(json.dumps(run_summary, indent=2) + "\n")
    print(json.dumps(run_summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
