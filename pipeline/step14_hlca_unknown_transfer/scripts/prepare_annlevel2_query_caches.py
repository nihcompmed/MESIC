#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd


def repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "pyproject.toml").exists() and (parent / "pipeline").is_dir():
            return parent
    return here.parents[3]


ROOT = repo_root()
DEFAULT_FULL_H5AD = ROOT / "external_artifacts/hlca_full/hlca_lung_v1_0_full_2282447cells.h5ad"
DEFAULT_OUTDIR = ROOT / "results/step14_hlca_unknown_transfer/query_cache"
DEFAULT_OBS_COLUMNS = [
    "cell_type",
    "ann_level_1",
    "ann_level_2",
    "ann_level_3",
    "ann_level_4",
    "ann_level_5",
    "ann_finest_level",
    "scanvi_label",
    "dataset",
    "disease",
    "lung_condition",
    "donor_id",
    "assay",
    "tissue",
    "sex",
    "development_stage",
    "smoking_status",
    "is_primary_data",
    "log10_total_counts",
    "total_counts",
]


def display_path(path: Path | str) -> str:
    path = Path(path)
    try:
        return str(path.resolve().relative_to(ROOT.resolve()))
    except (OSError, ValueError):
        return str(path)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Prepare HLCA ann_level_2 Unknown query metadata and scANVI cache for Step14."
    )
    p.add_argument("--full-h5ad", default=os.environ.get("HLCA_FULL_H5AD", str(DEFAULT_FULL_H5AD)))
    p.add_argument("--outdir", default=os.environ.get("QUERY_CACHE_DIR", str(DEFAULT_OUTDIR)))
    p.add_argument("--cell-type-col", default=os.environ.get("CELL_TYPE_COL", "cell_type"))
    p.add_argument("--cell-type-value", default=os.environ.get("CELL_TYPE_VALUE", "unknown"))
    p.add_argument("--label-col", default=os.environ.get("LABEL_COL", "ann_level_2"))
    p.add_argument("--unknown-value", default=os.environ.get("UNKNOWN_VALUE", "Unknown"))
    p.add_argument("--embedding-key", default=os.environ.get("EMBEDDING_KEY", "X_scanvi_emb"))
    p.add_argument("--obs-columns", default=os.environ.get("OBS_COLUMNS", ",".join(DEFAULT_OBS_COLUMNS)))
    p.add_argument("--full-row-block-size", type=int, default=int(os.environ.get("FULL_ROW_BLOCK_SIZE", "100000")))
    p.add_argument("--force", type=int, default=int(os.environ.get("FORCE_REBUILD_QUERY_CACHE", "0")))
    return p.parse_args()


def resolve_path(path_text: str) -> Path:
    path = Path(path_text)
    if path.exists():
        return path
    if not path.is_absolute() and (ROOT / path).exists():
        return ROOT / path
    raise FileNotFoundError(path_text)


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
    return out


def extract_obsm_rows(ds: h5py.Dataset, row_indices: np.ndarray, block_size: int) -> np.ndarray:
    if block_size <= 0:
        raise ValueError("full-row-block-size must be positive")
    n_full, n_dim = int(ds.shape[0]), int(ds.shape[1])
    order = np.argsort(row_indices, kind="mergesort")
    sorted_rows = row_indices[order]
    out = np.empty((row_indices.size, n_dim), dtype=np.float32)
    n_done = 0

    for block_start in range(0, n_full, block_size):
        block_end = min(n_full, block_start + block_size)
        lo = np.searchsorted(sorted_rows, block_start, side="left")
        hi = np.searchsorted(sorted_rows, block_end, side="left")
        if hi <= lo:
            continue
        block = np.asarray(ds[block_start:block_end, :], dtype=np.float32)
        offsets = sorted_rows[lo:hi] - block_start
        original_positions = order[lo:hi]
        out[original_positions, :] = block[offsets, :]
        n_done += hi - lo
        print(
            f"[extract] full rows {block_start:,}-{block_end:,}; kept {hi - lo:,}; "
            f"done {n_done:,}/{row_indices.size:,}",
            flush=True,
        )
    if n_done != row_indices.size:
        raise RuntimeError(f"Extracted {n_done:,} rows, expected {row_indices.size:,}")
    return out


def main() -> None:
    args = parse_args()
    started = time.time()
    h5ad = resolve_path(args.full_h5ad)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    out_meta = outdir / "hlca_annlevel2_unknown_metadata.tsv.gz"
    out_scanvi = outdir / "hlca_annlevel2_unknown_scanvi.npz"
    out_summary = outdir / "query_cache_summary.json"
    if out_meta.exists() and out_scanvi.exists() and out_summary.exists() and not args.force:
        print(out_summary.read_text(), flush=True)
        return

    requested_columns = [x.strip() for x in str(args.obs_columns).split(",") if x.strip()]
    for required in ["_index", args.cell_type_col, args.label_col]:
        if required not in requested_columns:
            requested_columns.insert(0, required)

    with h5py.File(h5ad, "r") as h5:
        obs = h5["obs"]
        missing = [col for col in requested_columns if col != "_index" and col not in obs]
        if missing:
            raise KeyError(f"Missing requested obs columns: {missing}")
        cell_ids = read_h5ad_column(obs, "_index").astype(str)
        cell_type = read_h5ad_column(obs, args.cell_type_col).astype(str)
        labels = read_h5ad_column(obs, args.label_col).astype(str)
        keep = np.flatnonzero((cell_type == args.cell_type_value) & (labels == args.unknown_value))

        rows: dict[str, object] = {
            "row_index": np.arange(keep.size, dtype=np.int64),
            "cell_id": cell_ids[keep],
            "row_index_in_full_hlca": keep.astype(np.int64),
        }
        for col in requested_columns:
            if col == "_index" or col in rows:
                continue
            rows[col] = read_h5ad_column(obs, col)[keep]
        query_meta = pd.DataFrame(rows)

        h5_path = f"obsm/{args.embedding_key}"
        if h5_path not in h5:
            available = sorted(list(h5["obsm"].keys())) if "obsm" in h5 else []
            raise KeyError(f"Missing {h5_path}; available obsm keys={available}")
        scanvi = extract_obsm_rows(h5[h5_path], keep.astype(np.int64), args.full_row_block_size)

    query_meta.to_csv(out_meta, sep="\t", index=False, compression="gzip")
    np.savez_compressed(
        out_scanvi,
        X_scanvi_emb=scanvi,
        cell_ids=query_meta["cell_id"].astype(str).to_numpy(dtype=str),
        row_indices_in_full_hlca=keep.astype(np.int64),
    )

    summary = {
        "step": "step14_prepare_annlevel2_unknown_query_cache",
        "full_h5ad": display_path(h5ad),
        "query_filter": {
            "cell_type_col": args.cell_type_col,
            "cell_type_value": args.cell_type_value,
            "label_col": args.label_col,
            "unknown_value": args.unknown_value,
        },
        "embedding_key": args.embedding_key,
        "n_query_cells": int(keep.size),
        "metadata_tsv": display_path(out_meta),
        "scanvi_npz": display_path(out_scanvi),
        "scanvi_shape": [int(scanvi.shape[0]), int(scanvi.shape[1])],
        "full_row_index_min": int(keep.min()),
        "full_row_index_max": int(keep.max()),
        "obs_columns": requested_columns,
        "elapsed_seconds": float(time.time() - started),
    }
    out_summary.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
