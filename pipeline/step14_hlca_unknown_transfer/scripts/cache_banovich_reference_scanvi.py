#!/usr/bin/env python3
"""Cache Banovich/Kropski reference scANVI rows for Step14.

This script generates the reference-side cache for the Step14 scANVI
expression-space comparator. It reads row indices, cell IDs, and HLCA
``ann_level_2`` labels from the Step09-prepared Banovich/Kropski CSR NPZ, then
extracts those rows from ``obsm/X_scanvi_emb`` in the versioned HLCA core H5AD.

Default inputs:

- ``external_artifacts/hlca_core/hlca_lung_v1_0_core_584944cells.h5ad``
- ``external_artifacts/hlca_banovich_kropski/
  banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz``

Default outputs:

- ``results/step14_hlca_unknown_transfer/reference_scanvi/
  banovich_reference_obsm_cache.npz``
- ``results/step14_hlca_unknown_transfer/reference_scanvi/
  banovich_reference_labels.tsv``
- compact label-count and summary files in the same directory.

The generated reference cache is a local Step14 intermediate and is
intentionally not tracked by Git. Existing caches are schema-checked and reused
unless ``--force 1`` or ``FORCE_REBUILD_REFERENCE_CACHE=1`` is set.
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


def repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "pyproject.toml").exists() and (parent / "pipeline").is_dir():
            return parent
    return here.parents[3]


ROOT = repo_root()
DEFAULT_HLCA_CORE_H5AD = ROOT / "external_artifacts/hlca_core/hlca_lung_v1_0_core_584944cells.h5ad"
DEFAULT_REFERENCE_CSR_NPZ = (
    ROOT
    / "external_artifacts/hlca_banovich_kropski"
    / "banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz"
)
DEFAULT_OUTDIR = ROOT / "results/step14_hlca_unknown_transfer/reference_scanvi"


def display_path(path: Path | str) -> str:
    path = Path(path)
    try:
        return str(path.resolve().relative_to(ROOT.resolve()))
    except (OSError, ValueError):
        return str(path)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--h5ad", default=os.environ.get("HLCA_CORE_H5AD", str(DEFAULT_HLCA_CORE_H5AD)))
    p.add_argument("--reference-csr-npz", default=os.environ.get("HLCA_BANOVICH_CSR_NPZ", str(DEFAULT_REFERENCE_CSR_NPZ)))
    p.add_argument("--row-indices-npy", default=os.environ.get("BANOVICH_ROW_INDICES_NPY"))
    p.add_argument("--metadata-tsv", default=os.environ.get("BANOVICH_CELL_META_TSV"))
    p.add_argument("--outdir", default=os.environ.get("REFERENCE_CACHE_OUTDIR", str(DEFAULT_OUTDIR)))
    p.add_argument("--embedding-key", default=os.environ.get("EMBEDDING_KEY", "X_scanvi_emb"))
    p.add_argument("--label-col", default=os.environ.get("LABEL_COL", "ann_level_2"))
    p.add_argument("--full-row-block-size", type=int, default=int(os.environ.get("FULL_ROW_BLOCK_SIZE", "100000")))
    p.add_argument("--force", type=int, default=int(os.environ.get("FORCE_REBUILD_REFERENCE_CACHE", "0")))
    return p.parse_args()


def require_file(path_text: str | None, label: str) -> Path:
    if not path_text:
        raise ValueError(f"{label} is required")
    path = Path(path_text)
    if not path.is_file():
        raise FileNotFoundError(f"{label} not found: {path}")
    return path


def resolve_path(path_text: str) -> Path:
    path = Path(path_text)
    if path.exists():
        return path
    if not path.is_absolute() and (ROOT / path).exists():
        return ROOT / path
    raise FileNotFoundError(path_text)


def expected_reference_summary(args: argparse.Namespace) -> dict[str, object]:
    expected: dict[str, object] = {
        "h5ad": display_path(Path(args.h5ad)),
        "embedding_key": args.embedding_key,
        "label_col": args.label_col,
    }
    if args.reference_csr_npz:
        reference_csr = Path(args.reference_csr_npz)
        expected["row_indices_source"] = f"{display_path(reference_csr)}:row_index"
        expected["metadata_source"] = display_path(reference_csr)
    elif args.row_indices_npy and args.metadata_tsv:
        expected["row_indices_source"] = display_path(Path(args.row_indices_npy))
        expected["metadata_source"] = display_path(Path(args.metadata_tsv))
    return expected


def validate_existing_cache(
    *,
    summary_path: Path,
    reference_npz: Path,
    labels_tsv: Path,
    args: argparse.Namespace,
) -> dict[str, object]:
    summary = json.loads(summary_path.read_text())
    expected = expected_reference_summary(args)
    mismatches = {
        key: {"expected": value, "observed": summary.get(key)}
        for key, value in expected.items()
        if summary.get(key) != value
    }
    if mismatches:
        raise RuntimeError(
            "Existing Step14 reference scANVI cache does not match requested inputs/settings. "
            f"Use --force 1 or FORCE_REBUILD_REFERENCE_CACHE=1 to rebuild. Mismatches: {mismatches}"
        )
    labels = pd.read_csv(labels_tsv, sep="\t", usecols=["cell_id", args.label_col])
    with np.load(reference_npz, allow_pickle=False) as zf:
        required = {args.embedding_key, "cell_ids", "row_indices_in_hlca_core", "labels"}
        missing = required.difference(zf.files)
        if missing:
            raise RuntimeError(f"Existing Step14 reference scANVI cache NPZ is missing keys: {sorted(missing)}")
        shape = tuple(np.asarray(zf[args.embedding_key]).shape)
        n_cell_ids = int(np.asarray(zf["cell_ids"]).shape[0])
    if shape[0] != len(labels) or n_cell_ids != len(labels):
        raise RuntimeError(
            "Existing Step14 reference scANVI cache row counts disagree: "
            f"labels={len(labels):,}, embedding_rows={shape[0]:,}, cell_ids={n_cell_ids:,}"
        )
    if "n_reference_cells" in summary and int(summary["n_reference_cells"]) != len(labels):
        raise RuntimeError(
            f"Existing Step14 reference summary has n_reference_cells={summary['n_reference_cells']}, "
            f"but labels have {len(labels):,} rows."
        )
    return summary


def extract_obsm_rows(ds: h5py.Dataset, row_indices: np.ndarray, block_size: int, key: str) -> np.ndarray:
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
            f"[extract {key}] core rows {block_start:,}-{block_end:,}; "
            f"kept {hi - lo:,}; done {n_done:,}/{row_indices.size:,}",
            flush=True,
        )
    if n_done != row_indices.size:
        raise RuntimeError(f"Extracted {n_done:,} rows, expected {row_indices.size:,}")
    return out


def main() -> None:
    args = parse_args()
    started = time.time()
    h5ad = resolve_path(args.h5ad)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    out_npz = outdir / "banovich_reference_obsm_cache.npz"
    labels_tsv = outdir / "banovich_reference_labels.tsv"
    metadata_out = outdir / "banovich_reference_metadata.tsv"
    summary_path = outdir / "banovich_reference_obsm_cache_summary.json"
    if out_npz.exists() and labels_tsv.exists() and summary_path.exists() and not args.force:
        summary = validate_existing_cache(
            summary_path=summary_path,
            reference_npz=out_npz,
            labels_tsv=labels_tsv,
            args=args,
        )
        print(f"[skip] reference cache already exists and matches requested settings: {out_npz}", flush=True)
        print(json.dumps(summary, indent=2), flush=True)
        return

    if args.reference_csr_npz:
        reference_csr = resolve_path(args.reference_csr_npz)
        with np.load(reference_csr, allow_pickle=True) as ref:
            required = {"row_index", "cell_ids", args.label_col}
            missing = required.difference(ref.files)
            if missing:
                raise ValueError(f"Reference CSR NPZ missing keys {sorted(missing)}: {reference_csr}")
            row_indices = np.asarray(ref["row_index"], dtype=np.int64)
            cell_ids = np.asarray(ref["cell_ids"]).astype(str)
            labels = np.asarray(ref[args.label_col]).astype(str)
            metadata_cols = [
                c
                for c in [
                    "row_index",
                    "cell_ids",
                    "cell_type",
                    "ann_level_1",
                    "ann_level_2",
                    "ann_level_3",
                    "ann_level_4",
                    "ann_level_5",
                    "ann_finest_level",
                    "dataset",
                    "disease",
                    "lung_condition",
                    "donor_id",
                    "assay",
                    "tissue",
                ]
                if c in ref.files
            ]
            meta = pd.DataFrame(
                {
                    ("cell_id" if c == "cell_ids" else c): np.asarray(ref[c]).astype(str)
                    if np.asarray(ref[c]).dtype.kind in {"U", "S", "O"}
                    else np.asarray(ref[c])
                    for c in metadata_cols
                }
            )
        metadata_source = display_path(reference_csr)
        row_indices_source = f"{display_path(reference_csr)}:row_index"
    else:
        rows_path = require_file(args.row_indices_npy, "Banovich row indices NPY")
        meta_path = require_file(args.metadata_tsv, "Banovich metadata TSV")
        row_indices = np.load(rows_path).astype(np.int64)
        meta = pd.read_csv(meta_path, sep="\t")
        if "cell_id" not in meta.columns:
            raise ValueError("metadata must contain cell_id")
        if args.label_col not in meta.columns:
            raise ValueError(f"metadata must contain label column {args.label_col!r}")
        cell_ids = meta["cell_id"].astype(str).to_numpy(dtype=str)
        labels = meta[args.label_col].fillna("NA").astype(str).to_numpy(dtype=str)
        metadata_source = display_path(meta_path)
        row_indices_source = display_path(rows_path)

    if len(meta) != row_indices.size:
        raise ValueError(f"metadata rows {len(meta):,} != row indices {row_indices.size:,}")
    meta.to_csv(metadata_out, sep="\t", index=False)
    pd.DataFrame({"cell_id": cell_ids, args.label_col: labels}).to_csv(labels_tsv, sep="\t", index=False)

    with h5py.File(h5ad, "r") as h5:
        h5_key = f"obsm/{args.embedding_key}"
        if h5_key not in h5:
            obsm_keys = sorted(list(h5["obsm"].keys())) if "obsm" in h5 else []
            raise KeyError(f"Missing {h5_key}; available obsm keys={obsm_keys}")
        ds = h5[h5_key]
        if row_indices.max() >= ds.shape[0]:
            raise ValueError(f"row index max {row_indices.max():,} exceeds {h5_key} rows {ds.shape[0]:,}")
        x = extract_obsm_rows(ds, row_indices, args.full_row_block_size, args.embedding_key)

    np.savez(
        out_npz,
        **{
            args.embedding_key: x,
            "cell_ids": cell_ids,
            "row_indices_in_hlca_core": row_indices,
            "labels": labels,
            "label_col": np.asarray([args.label_col], dtype=str),
            "embedding_keys": np.asarray([args.embedding_key], dtype=str),
        },
    )

    safe_label_col = args.label_col.replace("/", "_").replace(" ", "_")
    label_counts = pd.Series(labels).value_counts().rename_axis(args.label_col).reset_index(name="n")
    label_counts["fraction"] = label_counts["n"] / len(labels)
    label_counts_tsv = outdir / f"banovich_reference_{safe_label_col}_label_counts.tsv"
    label_counts.to_csv(label_counts_tsv, sep="\t", index=False)

    summary = {
        "h5ad": display_path(h5ad),
        "row_indices_source": row_indices_source,
        "metadata_source": metadata_source,
        "outdir": display_path(outdir),
        "reference_npz": display_path(out_npz),
        "labels_tsv": display_path(labels_tsv),
        "metadata_copy_tsv": display_path(metadata_out),
        "label_counts_tsv": display_path(label_counts_tsv),
        "embedding_key": args.embedding_key,
        "label_col": args.label_col,
        "embedding_shape": [int(x.shape[0]), int(x.shape[1])],
        "n_reference_cells": int(x.shape[0]),
        "row_index_min": int(row_indices.min()),
        "row_index_max": int(row_indices.max()),
        "full_row_block_size": int(args.full_row_block_size),
        "elapsed_seconds": float(time.time() - started),
    }
    summary_path.write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
