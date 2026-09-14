#!/usr/bin/env python3
"""Plot the Step14 unknown-cell transfer composition panel.

This Step14 plotting script reads the joined Step14 comparison ledger generated
by ``run_annlevel2_unknown_newp_local_transfer.py`` and writes a two-panel
composition plot under ``results/step14_hlca_unknown_transfer/figures/``.
It also exports the same segment tables used by
``figure_plotting/notebooks/figure7_hlca_unknown_transfer_composition.ipynb``.

The L2 reference-composition note is derived from the Step14 reference-label
table, which Step14d builds from the Step12 final 0.95 labels and Step09 HLCA
annotation arrays. This script does not read Step15 manuscript-support files.

Historical filenames and internal column names still contain ``newP`` and
``z_blob``. In the current manuscript terminology those refer to the MESIC
Z-space representation and Step12 final Leiden clusters.
"""

from __future__ import annotations

import json
import os
import textwrap
from pathlib import Path


def repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "pyproject.toml").exists() and (parent / "pipeline").is_dir():
            return parent
    return here.parents[3]


ROOT = repo_root()
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplconfig"))

import matplotlib.pyplot as plt
import pandas as pd


def display_path(path: Path | str) -> str:
    path = Path(path)
    try:
        return str(path.resolve().relative_to(ROOT.resolve()))
    except (OSError, ValueError):
        return str(path)


RESULT_ROOT = ROOT / "results/step14_hlca_unknown_transfer"
COMPARE_DIR = RESULT_ROOT / "comparison_newP_blob_vs_scanvi_annlevel2"
JOINED = COMPARE_DIR / "annlevel2_unknown_x_scanvi_annlevel2_vs_newP_blob_transfer_joined.tsv.gz"
REFERENCE_LABELS_TSV = (
    RESULT_ROOT
    / "reference"
    / "reference_labels_newP_corefiltered_consensus95_and_annlevel2.tsv"
)
FIGURE_PLOTTING_DATA_DIR = ROOT / "figure_plotting" / "data"
FIGURE7_SEGMENTS_TSV = FIGURE_PLOTTING_DATA_DIR / "figure7_hlca_unknown_transfer_composition_segments.tsv"
FIGURE7_EXACT_SEGMENTS_TSV = (
    FIGURE_PLOTTING_DATA_DIR / "figure7_hlca_unknown_transfer_composition_exact_segments.tsv"
)
FIGURE7_L2_REFERENCE_TSV = FIGURE_PLOTTING_DATA_DIR / "figure7_hlca_unknown_transfer_l2_reference_composition.tsv"

OUTDIR = RESULT_ROOT / "figures/annlevel2_unknown_newp_transfer_composition"
STEM = "fig_hlca_annlevel2_unknown_newp_transfer_composition_notitle"
ALL_CONFIDENT_STEM = "fig_hlca_annlevel2_unknown_newp_transfer_composition_all_confident_notitle"

SUBSETS = [
    (
        "z_six_blob_confident_x_annlevel2_not",
        "MESIC confident\nexpression-space not confident",
        "z_blob_transferred_label",
        "split by L1-L6",
        ["z_six_blob_confident_x_annlevel2_not"],
    ),
    (
        "x_annlevel2_confident_z_six_blob_not",
        "expression-space confident\nMESIC not confident",
        "x_annlevel2_transferred_label",
        "split by level-2 label",
        ["x_annlevel2_confident_z_six_blob_not"],
    ),
]

ALL_CONFIDENT_SUBSETS = [
    (
        "z_six_blob_confident_any_x",
        "MESIC confident",
        "z_blob_transferred_label",
        "split by L1-L6",
        [
            "both_x_annlevel2_and_z_six_blob_confident",
            "z_six_blob_confident_x_annlevel2_not",
        ],
    ),
    (
        "x_annlevel2_confident_any_z",
        "expression-space confident",
        "x_annlevel2_transferred_label",
        "split by level-2 label",
        [
            "both_x_annlevel2_and_z_six_blob_confident",
            "x_annlevel2_confident_z_six_blob_not",
        ],
    ),
]

Z_LABEL_DISPLAY = {f"C{i}": f"L{i}" for i in range(1, 7)}
Z_ORDER = ["L1", "L2", "L3", "L4", "L5", "L6"]
X_ORDER = [
    "Alveolar epithelium",
    "Myeloid",
    "Lymphoid",
    "Airway epithelium",
    "Fibroblast lineage",
    "Blood vessels",
    "Mesothelium",
    "Lymphatic EC",
    "Smooth muscle",
]

X_COLORS = {
    "Alveolar epithelium": "#F28E2B",
    "Myeloid": "#4E79A7",
    "Lymphoid": "#59A14F",
    "Airway epithelium": "#B07AA1",
    "Fibroblast lineage": "#76B7B2",
    "Blood vessels": "#E15759",
    "Mesothelium": "#9C755F",
    "Lymphatic EC": "#EDC948",
    "Smooth muscle": "#BAB0AC",
}

Z_COLORS = {
    "L1": "#00796B",
    "L2": "#E6550D",
    "L3": "#3366CC",
    "L4": "#C51B5A",
    "L5": "#6F42C1",
    "L6": "#4C8C2B",
}

L2_REFERENCE_CLUSTER = "C2"
L2_REFERENCE_TOP_N = 4


def wrap_label(text: str, width: int = 18) -> str:
    wrapped_lines: list[str] = []
    for line in str(text).split("\n"):
        wrapped = textwrap.wrap(line, width=width, break_long_words=False)
        wrapped_lines.extend(wrapped if wrapped else [""])
    return "\n".join(wrapped_lines)


def format_segment_value(count: int, percent: float) -> str:
    return f"{count:,} ({percent:.1f}%)"


def is_z_subset(subset_key: str) -> bool:
    return subset_key.startswith("z_")


def is_x_subset(subset_key: str) -> bool:
    return subset_key.startswith("x_")


def color_for(label: str, subset_key: str) -> str:
    if is_z_subset(subset_key):
        return Z_COLORS.get(label, "#777777")
    return X_COLORS.get(label, "#777777")


def counts_for_subset(
    df: pd.DataFrame,
    subset_key: str,
    value_col: str,
    category_keys: list[str],
) -> pd.DataFrame:
    sub = df[df["six_blob_vs_x_category"].isin(category_keys)].copy()
    if value_col == "z_blob_transferred_label":
        sub[value_col] = sub[value_col].map(Z_LABEL_DISPLAY).fillna(sub[value_col])

    counts = sub[value_col].value_counts().rename_axis("label").reset_index(name="count")
    total = int(counts["count"].sum())
    counts["percent"] = counts["count"] / total * 100.0 if total else 0.0
    counts["subset_key"] = subset_key
    counts["total"] = total
    return counts[["subset_key", "label", "count", "percent", "total"]]


def ordered_counts(counts: pd.DataFrame, subset_key: str) -> pd.DataFrame:
    if is_z_subset(subset_key):
        order = {label: i for i, label in enumerate(Z_ORDER)}
        return (
            counts.assign(_order=counts["label"].map(order).fillna(999))
            .sort_values(["_order", "count"], ascending=[True, False])
            .drop(columns="_order")
        )
    if is_x_subset(subset_key):
        order = {label: i for i, label in enumerate(X_ORDER)}
        return (
            counts.assign(_order=counts["label"].map(order).fillna(999))
            .sort_values(["_order", "count"], ascending=[True, False])
            .drop(columns="_order")
        )
    return counts.sort_values("count", ascending=False)


def collapse_small_segments(counts: pd.DataFrame, subset_key: str) -> pd.DataFrame:
    return ordered_counts(counts, subset_key).reset_index(drop=True)


def load_l2_reference_composition() -> list[dict[str, object]]:
    if not REFERENCE_LABELS_TSV.exists() or REFERENCE_LABELS_TSV.stat().st_size == 0:
        raise FileNotFoundError(
            "Missing Step14 reference labels used for the L2 composition note: "
            f"{REFERENCE_LABELS_TSV}. Run "
            "pipeline/step14_hlca_unknown_transfer/run_step14d_newp_transfer_and_compare.sh first."
        )
    reference = pd.read_csv(
        REFERENCE_LABELS_TSV,
        sep="\t",
        usecols=["newp_leiden_final_label", "ann_level_2"],
        dtype=str,
    )
    subset = reference[reference["newp_leiden_final_label"].eq(L2_REFERENCE_CLUSTER)].copy()
    if subset.empty:
        raise ValueError(f"{L2_REFERENCE_CLUSTER} missing from {REFERENCE_LABELS_TSV}")
    total = int(len(subset))
    if total <= 0:
        return []
    top = (
        subset["ann_level_2"]
        .fillna("")
        .astype(str)
        .str.strip()
        .loc[lambda values: values.ne("")]
        .value_counts()
        .head(L2_REFERENCE_TOP_N)
    )
    return [
        {
            "label": str(label),
            "count": float(count),
            "percent": float(count / total * 100.0),
            "total": total,
        }
        for label, count in top.items()
    ]


def write_figure7_notebook_inputs(
    *,
    exact: pd.DataFrame,
    plotted: pd.DataFrame,
    l2_reference: list[dict[str, object]],
    stem: str,
) -> None:
    """Write the Figure 7 notebook input tables for the main composition panel."""
    if stem != STEM:
        return
    FIGURE_PLOTTING_DATA_DIR.mkdir(parents=True, exist_ok=True)
    plotted.to_csv(FIGURE7_SEGMENTS_TSV, sep="\t", index=False)
    exact.to_csv(FIGURE7_EXACT_SEGMENTS_TSV, sep="\t", index=False)
    pd.DataFrame(
        [
            {
                "ann_level_2": row["label"],
                "count": row["count"],
                "total": row["total"],
                "percent": row["percent"],
            }
            for row in l2_reference
        ],
        columns=["ann_level_2", "count", "total", "percent"],
    ).to_csv(FIGURE7_L2_REFERENCE_TSV, sep="\t", index=False)


def format_xtick_label(label: str, subset_key: str) -> str:
    if is_z_subset(subset_key):
        return label
    return wrap_label(label, width=12)


def add_bar_value_label(ax: plt.Axes, x: float, percent: float, count: int) -> None:
    if percent >= 12.0:
        ax.text(
            x,
            percent + 1.1,
            f"{count:,}\n({percent:.1f}%)",
            ha="center",
            va="bottom",
            fontsize=8.4,
            color="#202020",
            fontweight="bold",
            linespacing=0.95,
        )
    else:
        ax.text(
            x,
            percent + 1.2,
            format_segment_value(count, percent),
            ha="center",
            va="bottom",
            rotation=90,
            fontsize=7.6,
            color="#202020",
            fontweight="bold",
        )


def add_l2_reference_bar_note(
    ax: plt.Axes,
    x: float,
    percent: float,
    reference: list[dict[str, object]],
) -> None:
    if percent < 30 or len(reference) < 4:
        return
    ax.text(
        0.98,
        0.74,
        "\n".join(
            [
                "L2 reference composition",
                f"{reference[0]['label']} {reference[0]['percent']:.1f}%",
                f"{reference[1]['label']} {reference[1]['percent']:.1f}%",
                f"{reference[2]['label']} {reference[2]['percent']:.1f}%",
                f"{reference[3]['label']} {reference[3]['percent']:.1f}%",
            ]
        ),
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=7.3,
        color="#202020",
        fontweight="bold",
        linespacing=1.05,
        bbox={
            "boxstyle": "round,pad=0.28",
            "facecolor": "white",
            "edgecolor": "#BBBBBB",
            "linewidth": 0.8,
            "alpha": 0.94,
        },
    )


def draw_vertical_panel(
    ax: plt.Axes,
    counts: pd.DataFrame,
    subset_key: str,
    _row_label: str,
    _label_type: str,
    panel_letter: str,
    l2_reference: list[dict[str, object]],
) -> None:
    x_positions = list(range(len(counts)))
    percents = counts["percent"].astype(float).tolist()
    labels = counts["label"].astype(str).tolist()
    bar_colors = [color_for(label, subset_key) for label in labels]

    bars = ax.bar(
        x_positions,
        percents,
        color=bar_colors,
        edgecolor="white",
        linewidth=1.0,
        width=0.78,
    )

    for bar, row in zip(bars, counts.itertuples(index=False)):
        x = bar.get_x() + bar.get_width() / 2
        percent = float(row.percent)
        count = int(row.count)
        add_bar_value_label(ax, x, percent, count)
        if is_z_subset(subset_key) and str(row.label) == "L2":
            add_l2_reference_bar_note(ax, x, percent, l2_reference)

    ax.text(
        -0.10,
        1.03,
        panel_letter,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=15.0,
        fontweight="bold",
        color="#202020",
        clip_on=False,
    )
    ax.set_xticks(x_positions)
    ax.set_xticklabels(
        [format_xtick_label(label, subset_key) for label in labels],
        rotation=0 if is_z_subset(subset_key) else 38,
        ha="center" if is_z_subset(subset_key) else "right",
        rotation_mode="anchor",
        fontsize=9.4 if is_z_subset(subset_key) else 8.1,
    )
    ax.set_ylim(0, 86)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E6E6E6", linewidth=1.0)
    ax.tick_params(axis="x", length=0)
    ax.tick_params(axis="y", labelsize=9.4)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_linewidth(0.9)
    ax.spines["bottom"].set_linewidth(0.9)


def plot_composition(
    df: pd.DataFrame,
    subsets: list[tuple[str, str, str, str, list[str]]],
    stem: str,
) -> dict[str, object]:
    OUTDIR.mkdir(parents=True, exist_ok=True)

    all_counts = []
    plot_counts = []
    for subset_key, _, value_col, _, category_keys in subsets:
        counts = counts_for_subset(df, subset_key, value_col, category_keys)
        all_counts.append(ordered_counts(counts, subset_key))
        plot_counts.append(collapse_small_segments(counts, subset_key))

    exact = pd.concat(all_counts, ignore_index=True)
    plotted = pd.concat(plot_counts, ignore_index=True)
    l2_reference = load_l2_reference_composition()
    exact_path = OUTDIR / f"{stem}_exact_segments.tsv"
    plotted_path = OUTDIR / f"{stem}_plotted_segments.tsv"
    exact.to_csv(exact_path, sep="\t", index=False)
    plotted.to_csv(plotted_path, sep="\t", index=False)
    write_figure7_notebook_inputs(exact=exact, plotted=plotted, l2_reference=l2_reference, stem=stem)

    fig, axes = plt.subplots(
        1,
        len(subsets),
        figsize=(9.0, 3.85),
        dpi=300,
        sharey=True,
        gridspec_kw={"width_ratios": [1.0, 1.45] if len(subsets) == 2 else None},
    )
    if len(subsets) == 1:
        axes = [axes]

    for i, (ax, (subset_key, row_label, _, label_type, _), counts) in enumerate(
        zip(axes, subsets, plot_counts)
    ):
        draw_vertical_panel(
            ax,
            counts,
            subset_key,
            row_label,
            label_type,
            chr(ord("A") + i),
            l2_reference,
        )

    axes[0].set_ylabel("Share within confidence subset (%)", fontsize=10.8)
    fig.tight_layout(rect=(0.01, 0.04, 1.0, 0.98), w_pad=1.4)

    outputs = []
    for ext in ["png", "pdf", "svg"]:
        out_path = OUTDIR / f"{stem}.{ext}"
        fig.savefig(out_path, dpi=300, bbox_inches="tight")
        outputs.append(display_path(out_path))
    plt.close(fig)

    summary = {
        "joined_tsv": display_path(JOINED),
        "n_cells": int(len(df)),
        "subsets": [
            {
                "subset_key": subset_key,
                "display": row_label.replace("\n", " "),
                "n": int(counts["total"].iloc[0]) if not counts.empty else 0,
                "label_type": label_type,
            }
            for (subset_key, row_label, _, label_type, _), counts in zip(subsets, plot_counts)
        ],
        "outputs": outputs,
        "exact_segments_tsv": display_path(exact_path),
        "plotted_segments_tsv": display_path(plotted_path),
        "l2_reference_composition_top4": l2_reference,
    }
    (OUTDIR / f"{stem}_run_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "axes.labelcolor": "#202020",
            "xtick.color": "#202020",
            "ytick.color": "#202020",
        }
    )
    df = pd.read_csv(
        JOINED,
        sep="\t",
        usecols=[
            "six_blob_vs_x_category",
            "z_blob_transferred_label",
            "x_annlevel2_transferred_label",
        ],
    )
    summaries = {
        STEM: plot_composition(df, SUBSETS, STEM),
        ALL_CONFIDENT_STEM: plot_composition(df, ALL_CONFIDENT_SUBSETS, ALL_CONFIDENT_STEM),
    }
    print(json.dumps(summaries, indent=2), flush=True)


if __name__ == "__main__":
    main()
