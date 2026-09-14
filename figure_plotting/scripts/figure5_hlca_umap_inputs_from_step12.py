#!/usr/bin/env python3
"""Validate and rebuild Figure 5 plotting inputs from Step12 Leiden labels.

This script is the executable bridge between Step12 and
`figure_plotting/notebooks/figure5_hlca_umap_consensus_spectral_annlevel2_heatmap.ipynb`.
The notebook plots from prepared tables; this script shows which parts of those
tables are derived from Step12 and which parts are not.

Inputs
------
Step12-derived input:

- `results/step12_hlca_leiden_consensus/consensus/final_labels/final_consensus_labels_threshold_0p95.tsv`

Non-Step12 plotting support:

- `figure_plotting/data/figure5_hlca_umap_points.tsv.gz`
- `figure_plotting/data/figure5_hlca_ann_level_2_color_key.tsv`

The points table supplies UMAP coordinates, spectral labels, and HLCA
annotation labels. This script replaces or validates only the `leiden_label`
column using Step12 `leiden_final_label`, mapped as `C1 -> L1` through
`C6 -> L6`, with `uncertain` unchanged.

Optional spectral-provenance input:

- `results/step12_hlca_spectral_consensus/consensus/final_labels/final_consensus_labels__spectral_nn30_k06_exact6__threshold_0p95.tsv`

If the optional Biowulf Task009 spectral-consensus label file is present, or if
`--require-spectral-provenance` is set, this script validates the prepared
Figure 5 `spectral_label` column against that nn=30, k=6, seed-1..1000,
threshold-0.95 consensus output. Raw spectral `C1` through `C6` labels are
aligned to the Step12 Leiden `C1` through `C6` labels by maximum overlap on
confident cells, then displayed as `S1` through `S6`. This validates the plotted
spectral labels, but it does not regenerate the 1,000-run spectral sweep.

The bridge does not derive UMAP coordinates or HLCA level-2 labels.

Important contract
------------------
The current Figure 5 points table does not contain a stable cell identifier.
Therefore the Step12 final-label table is aligned to the points table by row
order. The script requires Step12 `cell_index` to be exactly `0..n-1`; if the
points table later gains cell IDs, this bridge should be tightened to key-based
joining.

Outputs
-------
By default, the script validates the existing Figure 5 prepared tables and
writes:

- `figure_plotting/data/figure5_hlca_umap_step12_link_audit.json`

Optional `--points-out`, `--category-counts-out`, and `--panel-d-counts-out`
arguments write regenerated notebook-schema tables. Panel A and the Leiden
axis of panel D are Step12-derived. Panel B uses the prepared spectral labels,
with optional validation from the auxiliary Biowulf spectral-consensus output.
Panel C and the annotation axis of panel D use non-Step12 HLCA level-2 labels.
"""

from __future__ import annotations

import argparse
from itertools import permutations
import gzip
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal


LEIDEN_ORDER = [f"L{i}" for i in range(1, 7)] + ["uncertain"]
SPECTRAL_ORDER = [f"S{i}" for i in range(1, 7)] + ["uncertain"]
RAW_CLUSTER_ORDER = [f"C{i}" for i in range(1, 7)]
RAW_FINAL_LABEL_ORDER = RAW_CLUSTER_ORDER + ["uncertain"]
LEIDEN_COLORS = {
    "L1": "#009E73",
    "L2": "#E69F00",
    "L3": "#3B73D9",
    "L4": "#D81B60",
    "L5": "#6A5ACD",
    "L6": "#7CB342",
    "uncertain": "#9E9E9E",
}
SPECTRAL_COLORS = {f"S{i}": LEIDEN_COLORS[f"L{i}"] for i in range(1, 7)}
SPECTRAL_COLORS["uncertain"] = "#9E9E9E"
STEP12_TO_FIGURE5_LABEL = {f"C{i}": f"L{i}" for i in range(1, 7)}
STEP12_TO_FIGURE5_LABEL["uncertain"] = "uncertain"
FIGURE5_TO_STEP12_LABEL = {value: key for key, value in STEP12_TO_FIGURE5_LABEL.items()}
SPECTRAL_TO_FIGURE5_LABEL = {f"C{i}": f"S{i}" for i in range(1, 7)}
SPECTRAL_TO_FIGURE5_LABEL["uncertain"] = "uncertain"
POINT_COLUMNS = ["umap_x", "umap_y", "leiden_label", "spectral_label", "ann_level_2"]
CATEGORY_COUNT_COLUMNS = ["panel", "label", "n_cells", "color", "display_order"]


def find_repo_root() -> Path:
    """Find the MESIC repository root from the current working directory."""
    start = Path.cwd().resolve()
    for candidate in [start, *start.parents]:
        if (candidate / "figure_plotting").is_dir() and (
            candidate / "pipeline" / "step12_hlca_leiden_consensus"
        ).is_dir():
            return candidate
    here = Path(__file__).resolve()
    for candidate in here.parents:
        if (candidate / "figure_plotting").is_dir() and (
            candidate / "pipeline" / "step12_hlca_leiden_consensus"
        ).is_dir():
            return candidate
    raise RuntimeError("Could not find repository root. Run this script from the repository or a subdirectory.")


ROOT = find_repo_root()
DATA_DIR = ROOT / "figure_plotting" / "data"
DEFAULT_STEP12_LABELS = (
    ROOT
    / "results"
    / "step12_hlca_leiden_consensus"
    / "consensus"
    / "final_labels"
    / "final_consensus_labels_threshold_0p95.tsv"
)
DEFAULT_POINTS = DATA_DIR / "figure5_hlca_umap_points.tsv.gz"
DEFAULT_CATEGORY_COUNTS = DATA_DIR / "figure5_hlca_umap_category_counts.tsv"
DEFAULT_PANEL_D_COUNTS = DATA_DIR / "figure5_hlca_umap_panel_d_counts.tsv"
DEFAULT_COLOR_KEY = DATA_DIR / "figure5_hlca_ann_level_2_color_key.tsv"
DEFAULT_AUDIT = DATA_DIR / "figure5_hlca_umap_step12_link_audit.json"
DEFAULT_SPECTRAL_NN30_LABELS = (
    ROOT
    / "results"
    / "step12_hlca_spectral_consensus"
    / "consensus"
    / "final_labels"
    / "final_consensus_labels__spectral_nn30_k06_exact6__threshold_0p95.tsv"
)


def repo_path(path: Path) -> Path:
    return path if path.is_absolute() else ROOT / path


def display_path(path: Path) -> str:
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def require_file(path: Path, label: str) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty {label}: {path}")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_step12_labels(path: Path) -> tuple[pd.DataFrame, pd.Series]:
    require_file(path, "Step12 final labels")
    labels = pd.read_csv(path, sep="\t")
    required = {"cell_index", "leiden_final_label", "setting_id"}
    missing = required.difference(labels.columns)
    if missing:
        raise ValueError(f"Step12 final-label table is missing columns: {sorted(missing)}")

    expected_index = np.arange(len(labels), dtype=np.int64)
    observed_index = labels["cell_index"].to_numpy(dtype=np.int64)
    if not np.array_equal(observed_index, expected_index):
        raise ValueError("Step12 final-label table must have cell_index exactly 0..n-1 for row-order alignment.")

    raw = labels["leiden_final_label"].astype(str)
    unknown = sorted(set(raw) - set(STEP12_TO_FIGURE5_LABEL))
    if unknown:
        raise ValueError(f"Unexpected Step12 leiden_final_label values: {unknown}")

    mapped = raw.map(STEP12_TO_FIGURE5_LABEL)
    mapped.name = "leiden_label"
    return labels, mapped


def read_spectral_final_labels(path: Path, expected_n_cells: int) -> pd.DataFrame:
    require_file(path, "Biowulf Task009 spectral final labels")
    labels = pd.read_csv(path, sep="\t")
    required = {"cell_index", "spectral_final_label", "setting_id"}
    missing = required.difference(labels.columns)
    if missing:
        raise ValueError(f"Spectral final-label table is missing columns: {sorted(missing)}")
    if len(labels) != expected_n_cells:
        raise ValueError(
            f"Spectral final-label table has {len(labels)} rows, expected {expected_n_cells} rows from Figure 5 points"
        )

    expected_index = np.arange(len(labels), dtype=np.int64)
    observed_index = labels["cell_index"].to_numpy(dtype=np.int64)
    if not np.array_equal(observed_index, expected_index):
        raise ValueError("Spectral final-label table must have cell_index exactly 0..n-1 for row-order alignment.")

    raw = labels["spectral_final_label"].astype(str)
    unknown = sorted(set(raw) - set(RAW_FINAL_LABEL_ORDER))
    if unknown:
        raise ValueError(f"Unexpected spectral_final_label values: {unknown}")
    return labels


def read_points_support(path: Path) -> pd.DataFrame:
    require_file(path, "Figure 5 points table")
    points = pd.read_csv(path, sep="\t")
    required_support = {"umap_x", "umap_y", "spectral_label", "ann_level_2"}
    missing = required_support.difference(points.columns)
    if missing:
        raise ValueError(f"Figure 5 points table is missing non-Step12 support columns: {sorted(missing)}")
    return points


def read_color_key(path: Path, points: pd.DataFrame) -> pd.DataFrame:
    require_file(path, "Figure 5 HLCA level-2 color key")
    color_key = pd.read_csv(path, sep="\t")
    required = {"ann_level_2", "n_cells", "color"}
    missing = required.difference(color_key.columns)
    if missing:
        raise ValueError(f"HLCA level-2 color key is missing columns: {sorted(missing)}")

    color_key = color_key.copy()
    color_key["ann_level_2"] = color_key["ann_level_2"].astype(str)
    ann_counts = points["ann_level_2"].astype(str).value_counts()
    missing_labels = sorted(set(ann_counts.index) - set(color_key["ann_level_2"]))
    extra_labels = sorted(set(color_key["ann_level_2"]) - set(ann_counts.index))
    if missing_labels or extra_labels:
        raise ValueError(
            "HLCA level-2 color key does not match points annotations: "
            f"missing={missing_labels}, extra={extra_labels}"
        )
    expected_counts = color_key["ann_level_2"].map(ann_counts).astype(int)
    observed_counts = color_key["n_cells"].astype(int)
    if not expected_counts.equals(observed_counts):
        mismatched = color_key.loc[~expected_counts.eq(observed_counts), "ann_level_2"].tolist()
        raise ValueError(f"HLCA level-2 color key n_cells disagree with points table for: {mismatched}")
    return color_key


def rebuild_points(points: pd.DataFrame, leiden_labels: pd.Series) -> tuple[pd.DataFrame, int]:
    if len(points) != len(leiden_labels):
        raise ValueError(f"Row count mismatch: points has {len(points)} rows, Step12 has {len(leiden_labels)} rows")

    mismatch_count = 0
    if "leiden_label" in points.columns:
        mismatch_count = int((points["leiden_label"].astype(str).reset_index(drop=True) != leiden_labels).sum())
        if mismatch_count:
            raise ValueError(
                "Existing Figure 5 leiden_label column does not match Step12-mapped labels "
                f"by row order: {mismatch_count} mismatches"
            )

    rebuilt = points.copy()
    rebuilt["leiden_label"] = leiden_labels.to_numpy()
    return rebuilt.loc[:, POINT_COLUMNS], mismatch_count


def build_count_rows(panel: str, values: pd.Series, order: list[str], colors: dict[str, str]) -> list[dict[str, object]]:
    counts = values.astype(str).value_counts()
    unknown = sorted(set(counts.index) - set(order))
    if unknown:
        raise ValueError(f"Unexpected labels for {panel}: {unknown}")
    rows = []
    for display_order, label in enumerate(order, start=1):
        rows.append(
            {
                "panel": panel,
                "label": label,
                "n_cells": int(counts.get(label, 0)),
                "color": colors[label],
                "display_order": display_order,
            }
        )
    return rows


def build_category_counts(points: pd.DataFrame, color_key: pd.DataFrame) -> pd.DataFrame:
    rows = []
    rows.extend(build_count_rows("A_leiden_consensus", points["leiden_label"], LEIDEN_ORDER, LEIDEN_COLORS))
    rows.extend(build_count_rows("B_spectral_consensus", points["spectral_label"], SPECTRAL_ORDER, SPECTRAL_COLORS))
    ann_counts = points["ann_level_2"].astype(str).value_counts()
    for display_order, row in enumerate(color_key.itertuples(index=False), start=1):
        label = str(row.ann_level_2)
        rows.append(
            {
                "panel": "C_hlca_level_2",
                "label": label,
                "n_cells": int(ann_counts.get(label, 0)),
                "color": str(row.color),
                "display_order": display_order,
            }
        )
    return pd.DataFrame(rows, columns=CATEGORY_COUNT_COLUMNS)


def build_panel_d_counts(points: pd.DataFrame, color_key: pd.DataFrame, top_n: int) -> pd.DataFrame:
    if top_n < 1:
        raise ValueError("--panel-d-top-n must be positive")
    row_order = color_key["ann_level_2"].astype(str).head(top_n).tolist()
    counts = pd.crosstab(points["ann_level_2"].astype(str), points["leiden_label"].astype(str))
    counts = counts.reindex(index=row_order, columns=LEIDEN_ORDER, fill_value=0).astype(int)
    counts.index.name = "ann_level_2"
    counts.columns.name = None
    return counts.reset_index()


def assert_same_table(actual: pd.DataFrame, expected: pd.DataFrame, label: str) -> None:
    try:
        assert_frame_equal(actual.reset_index(drop=True), expected.reset_index(drop=True), check_dtype=False)
    except AssertionError as error:
        raise ValueError(f"{label} does not match regenerated Step12-connected table:\n{error}") from error


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.name.endswith(".gz"):
        with path.open("wb") as raw:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
                with io.TextIOWrapper(gz, encoding="utf-8", newline="") as text:
                    df.to_csv(text, sep="\t", index=False)
    else:
        df.to_csv(path, sep="\t", index=False)


def count_dict(values: pd.Series, order: list[str]) -> dict[str, int]:
    counts = values.astype(str).value_counts()
    return {label: int(counts.get(label, 0)) for label in order}


def align_spectral_to_step12(
    step12_figure_labels: pd.Series,
    spectral_raw_labels: pd.Series,
) -> dict[str, object]:
    step12_raw = step12_figure_labels.astype(str).map(FIGURE5_TO_STEP12_LABEL)
    spectral_raw = spectral_raw_labels.astype(str)
    assigned = step12_raw.isin(RAW_CLUSTER_ORDER) & spectral_raw.isin(RAW_CLUSTER_ORDER)
    if int(assigned.sum()) == 0:
        raise ValueError("No confident cells are available for spectral-to-Leiden label alignment.")

    overlap = pd.crosstab(spectral_raw[assigned], step12_raw[assigned])
    overlap = overlap.reindex(index=RAW_CLUSTER_ORDER, columns=RAW_CLUSTER_ORDER, fill_value=0).astype(int)

    best_score = -1
    best_mappings: list[dict[str, str]] = []
    for target_order in permutations(RAW_CLUSTER_ORDER):
        mapping = dict(zip(RAW_CLUSTER_ORDER, target_order))
        score = int(sum(overlap.loc[source, target] for source, target in mapping.items()))
        if score > best_score:
            best_score = score
            best_mappings = [mapping]
        elif score == best_score:
            best_mappings.append(mapping)

    chosen = best_mappings[0]
    return {
        "raw_spectral_to_step12_label_mapping": chosen,
        "n_confident_cells_used_for_alignment": int(assigned.sum()),
        "max_overlap_assigned_cells": int(best_score),
        "n_tied_optimal_mappings": len(best_mappings),
        "overlap_table_spectral_rows_step12_columns": {
            source: {target: int(overlap.loc[source, target]) for target in RAW_CLUSTER_ORDER}
            for source in RAW_CLUSTER_ORDER
        },
    }


def validate_spectral_provenance(
    spectral_path: Path,
    require_spectral_provenance: bool,
    step12_figure_labels: pd.Series,
    points: pd.DataFrame,
) -> dict[str, object]:
    if not spectral_path.exists() or spectral_path.stat().st_size == 0:
        if require_spectral_provenance:
            require_file(spectral_path, "required Biowulf Task009 spectral final labels")
        return {
            "status": "not_checked",
            "reason": "Optional Biowulf Task009 spectral final-label file was not found.",
            "expected_path": display_path(spectral_path),
        }

    spectral_labels = read_spectral_final_labels(spectral_path, expected_n_cells=len(points))
    raw_spectral = spectral_labels["spectral_final_label"].astype(str)
    alignment = align_spectral_to_step12(step12_figure_labels, raw_spectral)
    raw_to_step12 = alignment["raw_spectral_to_step12_label_mapping"]
    aligned_raw = raw_spectral.map(lambda label: raw_to_step12.get(label, label))
    expected_figure5_spectral = aligned_raw.map(SPECTRAL_TO_FIGURE5_LABEL)

    if expected_figure5_spectral.isna().any():
        bad = sorted(set(aligned_raw[expected_figure5_spectral.isna()].astype(str)))
        raise ValueError(f"Aligned spectral labels could not be mapped to Figure 5 display labels: {bad}")

    plotted = points["spectral_label"].astype(str).reset_index(drop=True)
    mismatch_mask = plotted.ne(expected_figure5_spectral.reset_index(drop=True))
    mismatch_count = int(mismatch_mask.sum())
    if mismatch_count:
        first = int(np.flatnonzero(mismatch_mask.to_numpy())[0])
        raise ValueError(
            "Existing Figure 5 spectral_label column does not match aligned Biowulf Task009 nn=30 labels "
            f"by row order: {mismatch_count} mismatches; first mismatch at row {first}"
        )

    return {
        "status": "validated",
        "input_path": display_path(spectral_path),
        "input_sha256": sha256_file(spectral_path),
        "setting_ids": sorted(spectral_labels["setting_id"].astype(str).unique().tolist()),
        "source_method": "Biowulf Task009 spectral nn=30, k=6, exact-six-cluster consensus over seeds 1..1000.",
        "display_mapping": SPECTRAL_TO_FIGURE5_LABEL,
        "existing_points_spectral_mismatches": mismatch_count,
        "raw_spectral_label_counts": count_dict(raw_spectral, RAW_FINAL_LABEL_ORDER),
        "aligned_spectral_label_counts": count_dict(aligned_raw, RAW_FINAL_LABEL_ORDER),
        "figure5_spectral_label_counts": count_dict(plotted, SPECTRAL_ORDER),
        **alignment,
    }


def build_audit(
    step12_path: Path,
    points_path: Path,
    category_counts_path: Path,
    panel_d_counts_path: Path,
    color_key_path: Path,
    spectral_path: Path,
    step12_labels: pd.DataFrame,
    points: pd.DataFrame,
    rebuilt_points: pd.DataFrame,
    panel_d_counts: pd.DataFrame,
    mismatch_count: int,
    spectral_provenance: dict[str, object],
) -> dict[str, object]:
    all_panel_d_counts = pd.crosstab(rebuilt_points["ann_level_2"], rebuilt_points["leiden_label"]).reindex(
        columns=LEIDEN_ORDER, fill_value=0
    )
    omitted = all_panel_d_counts.loc[
        [label for label in all_panel_d_counts.index if label not in set(panel_d_counts["ann_level_2"])]
    ]
    return {
        "figure": "Figure 5",
        "bridge_script": "figure_plotting/scripts/figure5_hlca_umap_inputs_from_step12.py",
        "purpose": "Connect Step12 final Leiden consensus labels to the prepared Figure 5 plotting tables.",
        "does_not_read_step15": True,
        "input_paths": {
            "step12_final_labels": display_path(step12_path),
            "points_support": display_path(points_path),
            "category_counts_existing": display_path(category_counts_path),
            "panel_d_counts_existing": display_path(panel_d_counts_path),
            "ann_level_2_color_key": display_path(color_key_path),
            "spectral_nn30_final_labels_optional": display_path(spectral_path),
        },
        "input_sha256": {
            "step12_final_labels": sha256_file(step12_path),
            "points_support": sha256_file(points_path),
            "category_counts_existing": sha256_file(category_counts_path),
            "panel_d_counts_existing": sha256_file(panel_d_counts_path),
            "ann_level_2_color_key": sha256_file(color_key_path),
            "spectral_nn30_final_labels_optional": spectral_provenance.get("input_sha256", ""),
        },
        "row_alignment_contract": (
            "Step12 rows are aligned to Figure 5 points by row order because the current points table has no "
            "stable cell ID. Step12 cell_index must be exactly 0..n-1."
        ),
        "label_mapping": STEP12_TO_FIGURE5_LABEL,
        "panel_sources": {
            "A": "Step12 leiden_final_label mapped to Figure 5 L labels; UMAP coordinates come from points support.",
            "B": (
                "Prepared spectral_label from points support; optionally validated against the auxiliary "
                "Biowulf Task009 nn=30 spectral consensus final-label TSV."
            ),
            "C": "Non-Step12 HLCA ann_level_2 from points support and color key.",
            "D": "Counts crossing Step12-derived Leiden labels with non-Step12 HLCA ann_level_2 labels.",
        },
        "spectral_provenance": spectral_provenance,
        "n_cells": int(len(points)),
        "step12_setting_ids": sorted(step12_labels["setting_id"].astype(str).unique().tolist()),
        "existing_points_leiden_mismatches": mismatch_count,
        "step12_label_counts_after_mapping": count_dict(rebuilt_points["leiden_label"], LEIDEN_ORDER),
        "spectral_label_counts": count_dict(rebuilt_points["spectral_label"], SPECTRAL_ORDER),
        "panel_d_rows": panel_d_counts["ann_level_2"].astype(str).tolist(),
        "panel_d_omitted_ann_level_2_counts": {
            str(label): {cluster: int(value) for cluster, value in row.items()} for label, row in omitted.iterrows()
        },
        "validated_existing_tables": {
            "points_leiden_label": True,
            "category_counts": True,
            "panel_d_counts": True,
            "ann_level_2_color_key_counts": True,
        },
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--step12-final-labels", type=Path, default=DEFAULT_STEP12_LABELS)
    parser.add_argument("--points-tsv", type=Path, default=DEFAULT_POINTS)
    parser.add_argument("--category-counts-tsv", type=Path, default=DEFAULT_CATEGORY_COUNTS)
    parser.add_argument("--panel-d-counts-tsv", type=Path, default=DEFAULT_PANEL_D_COUNTS)
    parser.add_argument("--ann-level-2-color-key-tsv", type=Path, default=DEFAULT_COLOR_KEY)
    parser.add_argument("--spectral-nn30-final-labels", type=Path, default=DEFAULT_SPECTRAL_NN30_LABELS)
    parser.add_argument(
        "--require-spectral-provenance",
        action="store_true",
        help="Fail unless the optional Biowulf Task009 nn=30 spectral final-label TSV is present and matches.",
    )
    parser.add_argument("--panel-d-top-n", type=int, default=9)
    parser.add_argument("--audit-out", type=Path, default=DEFAULT_AUDIT)
    parser.add_argument("--no-audit", action="store_true", help="Validate without writing the audit JSON.")
    parser.add_argument("--points-out", type=Path, help="Optional regenerated Figure 5 points table.")
    parser.add_argument("--category-counts-out", type=Path, help="Optional regenerated Figure 5 category counts TSV.")
    parser.add_argument("--panel-d-counts-out", type=Path, help="Optional regenerated Figure 5 panel D counts TSV.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    step12_path = repo_path(args.step12_final_labels)
    points_path = repo_path(args.points_tsv)
    category_counts_path = repo_path(args.category_counts_tsv)
    panel_d_counts_path = repo_path(args.panel_d_counts_tsv)
    color_key_path = repo_path(args.ann_level_2_color_key_tsv)
    spectral_path = repo_path(args.spectral_nn30_final_labels)
    audit_out = repo_path(args.audit_out)

    step12_labels, mapped_leiden = read_step12_labels(step12_path)
    points = read_points_support(points_path)
    rebuilt_points, mismatch_count = rebuild_points(points, mapped_leiden)
    color_key = read_color_key(color_key_path, rebuilt_points)

    regenerated_category_counts = build_category_counts(rebuilt_points, color_key)
    regenerated_panel_d_counts = build_panel_d_counts(rebuilt_points, color_key, top_n=args.panel_d_top_n)
    spectral_provenance = validate_spectral_provenance(
        spectral_path=spectral_path,
        require_spectral_provenance=args.require_spectral_provenance,
        step12_figure_labels=rebuilt_points["leiden_label"],
        points=rebuilt_points,
    )

    require_file(category_counts_path, "Figure 5 category-count table")
    existing_category_counts = pd.read_csv(category_counts_path, sep="\t")
    assert_same_table(existing_category_counts, regenerated_category_counts, "Figure 5 category-count table")

    require_file(panel_d_counts_path, "Figure 5 panel D count table")
    existing_panel_d_counts = pd.read_csv(panel_d_counts_path, sep="\t")
    assert_same_table(existing_panel_d_counts, regenerated_panel_d_counts, "Figure 5 panel D count table")

    if args.points_out is not None:
        write_tsv(rebuilt_points, repo_path(args.points_out))
    if args.category_counts_out is not None:
        write_tsv(regenerated_category_counts, repo_path(args.category_counts_out))
    if args.panel_d_counts_out is not None:
        write_tsv(regenerated_panel_d_counts, repo_path(args.panel_d_counts_out))

    if not args.no_audit:
        audit = build_audit(
            step12_path=step12_path,
            points_path=points_path,
            category_counts_path=category_counts_path,
            panel_d_counts_path=panel_d_counts_path,
            color_key_path=color_key_path,
            step12_labels=step12_labels,
            points=points,
            rebuilt_points=rebuilt_points,
            panel_d_counts=regenerated_panel_d_counts,
            mismatch_count=mismatch_count,
            spectral_path=spectral_path,
            spectral_provenance=spectral_provenance,
        )
        audit_out.parent.mkdir(parents=True, exist_ok=True)
        audit_out.write_text(json.dumps(audit, indent=2) + "\n")

    print("Figure 5 Step12 bridge OK")
    print(f"Cells: {len(rebuilt_points):,}")
    print(f"Step12 labels: {display_path(step12_path)}")
    print(f"Mapped Leiden counts: {count_dict(rebuilt_points['leiden_label'], LEIDEN_ORDER)}")
    print(f"Spectral provenance: {spectral_provenance['status']}")
    if spectral_provenance["status"] == "validated":
        print(f"Spectral mapping: {spectral_provenance['raw_spectral_to_step12_label_mapping']}")
    print(f"Panel D rows: {regenerated_panel_d_counts['ann_level_2'].astype(str).tolist()}")
    if not args.no_audit:
        print(f"Audit JSON: {display_path(audit_out)}")


if __name__ == "__main__":
    main()
