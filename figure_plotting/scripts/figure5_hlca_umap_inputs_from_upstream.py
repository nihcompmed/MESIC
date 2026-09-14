#!/usr/bin/env python3
"""Build Figure 5 plotting tables directly from upstream generated outputs.

This is the stricter Figure 5 bridge. Unlike
`figure5_hlca_umap_inputs_from_step12.py`, it does not read the prepared
`figure5_hlca_umap_points.tsv.gz` table as input. It builds that table from:

- Step12 Leiden final labels;
- Step12h UMAP coordinates computed from the Step09 HLCA `X_leiden` matrix;
- Step12 spectral nn=30, k=6, threshold-0.95 final labels for panel B;
- Step09-prepared HLCA annotation metadata for `ann_level_2`;
- the tracked Figure 5 HLCA level-2 color key, which is a plotting design
  choice rather than a scientific upstream result.

UMAP coordinates are not treated as byte-identical across package/runtime
versions. The row contract is stricter: every row is still ordered by
`cell_index == 0..n-1`, and any available `cell_id` arrays must agree.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import figure5_hlca_umap_inputs_from_step12 as base


ROOT = base.ROOT
DATA_DIR = ROOT / "figure_plotting" / "data"
DEFAULT_STEP12_UMAP = (
    ROOT
    / "results"
    / "step12_hlca_leiden_consensus"
    / "umap"
    / "newP_corefiltered_z49_umap_nn40_min0p1_seed2023_consensus95.npz"
)
DEFAULT_ANNOTATION_SOURCE = (
    ROOT
    / "external_artifacts"
    / "hlca_banovich_kropski"
    / "banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz"
)
DEFAULT_AUDIT = DATA_DIR / "figure5_hlca_umap_upstream_source_audit.json"
ANNOTATION_COLUMNS = ["ann_level_1", "ann_level_2", "ann_level_3", "ann_level_4", "ann_level_5"]
UMAP_COORD_CANDIDATES = [
    ("umap_x", "umap_y"),
    ("newP_corefiltered_z49_umap_1", "newP_corefiltered_z49_umap_2"),
    ("newP_corefiltered_umap_1", "newP_corefiltered_umap_2"),
    ("newP_z49_umap_1", "newP_z49_umap_2"),
    ("z49_umap_1", "z49_umap_2"),
    ("umap_1", "umap_2"),
]


def repo_path(path: Path) -> Path:
    return path if path.is_absolute() else ROOT / path


def as_str(values: np.ndarray) -> np.ndarray:
    return np.asarray(values).astype(str)


def validate_cell_index(values: pd.Series, label: str) -> None:
    observed = values.to_numpy(dtype=np.int64)
    expected = np.arange(len(values), dtype=np.int64)
    if not np.array_equal(observed, expected):
        raise ValueError(f"{label} must have cell_index exactly 0..n-1")


def read_umap_source(path: Path) -> pd.DataFrame:
    base.require_file(path, "Step12h UMAP source")
    name = path.name
    if name.endswith(".npz"):
        with np.load(path, allow_pickle=True) as zf:
            if "umap" not in zf.files:
                raise ValueError(f"UMAP NPZ lacks `umap`: {path}")
            coords = np.asarray(zf["umap"], dtype=np.float32)
            if coords.ndim != 2 or coords.shape[1] != 2:
                raise ValueError(f"UMAP array must have shape n x 2, got {coords.shape}")
            out = pd.DataFrame(
                {
                    "cell_index": np.arange(coords.shape[0], dtype=np.int64),
                    "umap_x": coords[:, 0],
                    "umap_y": coords[:, 1],
                }
            )
            if "cell_ids" in zf.files:
                out["cell_id"] = as_str(zf["cell_ids"])
            for col in ANNOTATION_COLUMNS:
                if col in zf.files:
                    out[col] = as_str(zf[col])
        return out

    if name.endswith(".tsv") or name.endswith(".tsv.gz"):
        frame = pd.read_csv(path, sep="\t")
        pair = next(((x, y) for x, y in UMAP_COORD_CANDIDATES if x in frame.columns and y in frame.columns), None)
        if pair is None:
            raise ValueError(f"Could not find UMAP coordinate columns in {path}")
        x_col, y_col = pair
        out = pd.DataFrame({"umap_x": frame[x_col].astype(np.float32), "umap_y": frame[y_col].astype(np.float32)})
        if "cell_index" in frame.columns:
            validate_cell_index(frame["cell_index"], "UMAP source")
            out.insert(0, "cell_index", frame["cell_index"].astype(np.int64))
        else:
            out.insert(0, "cell_index", np.arange(len(frame), dtype=np.int64))
        if "cell_id" in frame.columns:
            out["cell_id"] = frame["cell_id"].astype(str)
        for col in ANNOTATION_COLUMNS:
            if col in frame.columns:
                out[col] = frame[col].astype(str)
        return out

    raise ValueError(f"Unsupported UMAP source suffix for {path}; expected .npz, .tsv, or .tsv.gz")


def read_annotation_source(path: Path, n_cells: int, expected_cell_ids: pd.Series | None) -> pd.DataFrame:
    base.require_file(path, "Step09-prepared HLCA annotation NPZ")
    with np.load(path, allow_pickle=True) as zf:
        required = {"cell_ids", "ann_level_2"}
        missing = sorted(required.difference(zf.files))
        if missing:
            raise ValueError(f"Annotation NPZ is missing required arrays: {missing}")
        cell_ids = as_str(zf["cell_ids"])
        if len(cell_ids) != n_cells:
            raise ValueError(f"Annotation NPZ rows {len(cell_ids)} != expected {n_cells}")
        if expected_cell_ids is not None and not np.array_equal(cell_ids, expected_cell_ids.astype(str).to_numpy()):
            raise ValueError("Annotation NPZ cell_ids do not match UMAP source cell_ids")
        out = pd.DataFrame({"cell_id": cell_ids})
        for col in ANNOTATION_COLUMNS:
            if col in zf.files:
                out[col] = as_str(zf[col])
    return out


def add_annotation_labels(umap_df: pd.DataFrame, annotation_path: Path) -> pd.DataFrame:
    if "ann_level_2" in umap_df.columns:
        return umap_df
    expected_ids = umap_df["cell_id"] if "cell_id" in umap_df.columns else None
    annotations = read_annotation_source(annotation_path, n_cells=len(umap_df), expected_cell_ids=expected_ids)
    cols = [col for col in annotations.columns if col not in set(umap_df.columns)]
    return pd.concat([umap_df.reset_index(drop=True), annotations[cols].reset_index(drop=True)], axis=1)


def figure5_spectral_labels(raw_spectral: pd.Series, step12_figure_labels: pd.Series) -> tuple[pd.Series, dict[str, object]]:
    alignment = base.align_spectral_to_step12(step12_figure_labels, raw_spectral)
    raw_to_step12 = alignment["raw_spectral_to_step12_label_mapping"]
    aligned_raw = raw_spectral.astype(str).map(lambda label: raw_to_step12.get(label, label))
    figure_labels = aligned_raw.map(base.SPECTRAL_TO_FIGURE5_LABEL)
    if figure_labels.isna().any():
        bad = sorted(set(aligned_raw[figure_labels.isna()].astype(str)))
        raise ValueError(f"Aligned spectral labels could not be mapped to Figure 5 display labels: {bad}")
    figure_labels.name = "spectral_label"
    return figure_labels, {
        **alignment,
        "raw_spectral_label_counts": base.count_dict(raw_spectral, base.RAW_FINAL_LABEL_ORDER),
        "aligned_spectral_label_counts": base.count_dict(aligned_raw, base.RAW_FINAL_LABEL_ORDER),
        "figure5_spectral_label_counts": base.count_dict(figure_labels, base.SPECTRAL_ORDER),
    }


def build_points(umap_df: pd.DataFrame, leiden_labels: pd.Series, spectral_labels: pd.Series) -> pd.DataFrame:
    required = {"cell_index", "umap_x", "umap_y", "ann_level_2"}
    missing = sorted(required.difference(umap_df.columns))
    if missing:
        raise ValueError(f"UMAP/annotation source is missing columns needed for Figure 5: {missing}")
    validate_cell_index(umap_df["cell_index"], "UMAP/annotation source")
    if len(umap_df) != len(leiden_labels) or len(umap_df) != len(spectral_labels):
        raise ValueError("UMAP, Leiden, and spectral inputs have different row counts")
    points = pd.DataFrame(
        {
            "umap_x": umap_df["umap_x"].to_numpy(dtype=np.float32),
            "umap_y": umap_df["umap_y"].to_numpy(dtype=np.float32),
            "leiden_label": leiden_labels.reset_index(drop=True).to_numpy(),
            "spectral_label": spectral_labels.reset_index(drop=True).to_numpy(),
            "ann_level_2": umap_df["ann_level_2"].astype(str).reset_index(drop=True).to_numpy(),
        }
    )
    return points.loc[:, base.POINT_COLUMNS]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--step12-final-labels", type=Path, default=base.DEFAULT_STEP12_LABELS)
    parser.add_argument("--umap-source", type=Path, default=DEFAULT_STEP12_UMAP)
    parser.add_argument("--annotation-source-npz", type=Path, default=DEFAULT_ANNOTATION_SOURCE)
    parser.add_argument("--spectral-nn30-final-labels", type=Path, default=base.DEFAULT_SPECTRAL_NN30_LABELS)
    parser.add_argument("--ann-level-2-color-key-tsv", type=Path, default=base.DEFAULT_COLOR_KEY)
    parser.add_argument("--panel-d-top-n", type=int, default=9)
    parser.add_argument("--points-out", type=Path, default=base.DEFAULT_POINTS)
    parser.add_argument("--category-counts-out", type=Path, default=base.DEFAULT_CATEGORY_COUNTS)
    parser.add_argument("--panel-d-counts-out", type=Path, default=base.DEFAULT_PANEL_D_COUNTS)
    parser.add_argument("--audit-out", type=Path, default=DEFAULT_AUDIT)
    parser.add_argument(
        "--strict-existing",
        action="store_true",
        help="Compare regenerated tables against the current checked-in Figure 5 plotting tables.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    step12_path = repo_path(args.step12_final_labels)
    umap_path = repo_path(args.umap_source)
    annotation_path = repo_path(args.annotation_source_npz)
    spectral_path = repo_path(args.spectral_nn30_final_labels)
    color_key_path = repo_path(args.ann_level_2_color_key_tsv)

    step12_labels, mapped_leiden = base.read_step12_labels(step12_path)
    umap_df = add_annotation_labels(read_umap_source(umap_path), annotation_path)
    spectral_df = base.read_spectral_final_labels(spectral_path, expected_n_cells=len(umap_df))
    spectral_labels, spectral_audit = figure5_spectral_labels(
        spectral_df["spectral_final_label"].astype(str),
        mapped_leiden,
    )
    points = build_points(umap_df, mapped_leiden, spectral_labels)
    color_key = base.read_color_key(color_key_path, points)
    category_counts = base.build_category_counts(points, color_key)
    panel_d_counts = base.build_panel_d_counts(points, color_key, top_n=args.panel_d_top_n)

    if args.strict_existing:
        base.assert_same_table(pd.read_csv(base.DEFAULT_POINTS, sep="\t"), points, "Figure 5 points table")
        base.assert_same_table(
            pd.read_csv(base.DEFAULT_CATEGORY_COUNTS, sep="\t"),
            category_counts,
            "Figure 5 category-count table",
        )
        base.assert_same_table(
            pd.read_csv(base.DEFAULT_PANEL_D_COUNTS, sep="\t"),
            panel_d_counts,
            "Figure 5 panel D count table",
        )

    points_out = repo_path(args.points_out)
    category_counts_out = repo_path(args.category_counts_out)
    panel_d_counts_out = repo_path(args.panel_d_counts_out)
    audit_out = repo_path(args.audit_out)
    base.write_tsv(points, points_out)
    base.write_tsv(category_counts, category_counts_out)
    base.write_tsv(panel_d_counts, panel_d_counts_out)
    audit = {
        "figure": "Figure 5",
        "bridge_script": "figure_plotting/scripts/figure5_hlca_umap_inputs_from_upstream.py",
        "purpose": "Regenerate Figure 5 notebook input tables from upstream generated outputs.",
        "does_not_read_prepared_points_table": True,
        "input_paths": {
            "step12_final_labels": base.display_path(step12_path),
            "step12_umap_source": base.display_path(umap_path),
            "annotation_source_npz": base.display_path(annotation_path),
            "spectral_nn30_final_labels": base.display_path(spectral_path),
            "ann_level_2_color_key": base.display_path(color_key_path),
        },
        "input_sha256": {
            "step12_final_labels": base.sha256_file(step12_path),
            "step12_umap_source": base.sha256_file(umap_path),
            "annotation_source_npz": base.sha256_file(annotation_path) if annotation_path.exists() else "",
            "spectral_nn30_final_labels": base.sha256_file(spectral_path),
            "ann_level_2_color_key": base.sha256_file(color_key_path),
        },
        "panel_sources": {
            "A": "Step12 Leiden labels plus Step12h shared UMAP coordinates.",
            "B": "Step12 spectral nn=30 consensus labels plus Step12h shared UMAP coordinates.",
            "C": "Step09-prepared HLCA ann_level_2 labels plus Step12h shared UMAP coordinates.",
            "D": "Step12 Leiden labels crossed with Step09-prepared HLCA ann_level_2 labels.",
        },
        "n_cells": int(len(points)),
        "step12_setting_ids": sorted(step12_labels["setting_id"].astype(str).unique().tolist()),
        "spectral_setting_ids": sorted(spectral_df["setting_id"].astype(str).unique().tolist()),
        "step12_label_counts_after_mapping": base.count_dict(points["leiden_label"], base.LEIDEN_ORDER),
        "spectral_provenance": spectral_audit,
        "panel_d_rows": panel_d_counts["ann_level_2"].astype(str).tolist(),
        "outputs": {
            "points": base.display_path(points_out),
            "category_counts": base.display_path(category_counts_out),
            "panel_d_counts": base.display_path(panel_d_counts_out),
            "audit_json": base.display_path(audit_out),
        },
    }
    audit_out.parent.mkdir(parents=True, exist_ok=True)
    audit_out.write_text(json.dumps(audit, indent=2) + "\n")

    print("Figure 5 upstream source bridge OK")
    print(f"Cells: {len(points):,}")
    print(f"Points: {base.display_path(points_out)}")
    print(f"Spectral mapping: {spectral_audit['raw_spectral_to_step12_label_mapping']}")
    print(f"Audit JSON: {base.display_path(audit_out)}")


if __name__ == "__main__":
    main()
