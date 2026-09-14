#!/usr/bin/env python3
"""Render a combined Step14 uncertainty and Z-UMAP diagnostic figure.

This Step14 plotting helper assembles one uncertainty-density panel plus
Z-UMAP panels built from generated Step14 transfer outputs and the Step12 MESIC
Z-UMAP cache. It writes the combined 2x3 diagnostic figure and compact summary
tables under ``results/step14_hlca_unknown_transfer/figures``.

The script is a figure renderer only. It does not build Step14 caches, rerun
KNN transfer, or read Step15 manuscript-support files.
"""

from __future__ import annotations

import importlib.util
import os
from pathlib import Path

import numpy as np
import pandas as pd


def repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "pyproject.toml").exists() and (parent / "pipeline").is_dir():
            return parent
    return here.parents[3]


ROOT = repo_root()
SCRIPT_DIR = Path(__file__).resolve().parent
RESULT_ROOT = ROOT / "results/step14_hlca_unknown_transfer"
OUTDIR = RESULT_ROOT / "figures/annlevel2_unknown_newp_transfer_combined_2x3"

os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplconfig"))

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402


JOINED = (
    RESULT_ROOT
    / "comparison_newP_blob_vs_scanvi_annlevel2"
    / "annlevel2_unknown_x_scanvi_annlevel2_vs_newP_blob_transfer_joined.tsv.gz"
)
Z_UMAP_HELPER = SCRIPT_DIR / "make_annlevel2_unknown_newp_transfer_z_umap_four_panel.py"
STEM = "fig_hlca_annlevel2_unknown_newp_transfer_combined_2x3_notitle"
SUMMARY_TSV = OUTDIR / f"{STEM}_summary.tsv"
QUADRANT_COUNTS_TSV = OUTDIR / f"{STEM}_confidence_category_counts.tsv"

THRESHOLD = 0.2
DENSITY_BINS = 20
CATEGORY_ORDER = [
    "z_six_blob_confident_x_annlevel2_not",
    "x_annlevel2_confident_z_six_blob_not",
    "both_x_annlevel2_and_z_six_blob_confident",
]
PANEL_CATEGORY = {
    "B": "z_six_blob_confident_x_annlevel2_not",
    "C": "x_annlevel2_confident_z_six_blob_not",
    "D": "both_x_annlevel2_and_z_six_blob_confident",
}
CLUSTER_DISPLAY_LABELS = {f"C{i}": f"L{i}" for i in range(1, 7)}
CLUSTER_DISPLAY_LABELS["uncertain"] = "uncertain"


def load_z_umap_helper():
    spec = importlib.util.spec_from_file_location("annlevel2_newp_z_umap_helper", Z_UMAP_HELPER)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load helper script: {Z_UMAP_HELPER}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def add_panel_label(ax: plt.Axes, label: str) -> None:
    ax.text(
        -0.045,
        1.02,
        label,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=22,
        fontweight="bold",
        clip_on=False,
    )


def clean_umap_axis(ax: plt.Axes) -> None:
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)


def set_umap_limits(axes: list[plt.Axes], ref: pd.DataFrame, table: pd.DataFrame) -> None:
    xs = np.concatenate([ref["z_umap_1"].to_numpy(float), table["z_ref_umap_1"].to_numpy(float)])
    ys = np.concatenate([ref["z_umap_2"].to_numpy(float), table["z_ref_umap_2"].to_numpy(float)])
    x_min, x_max = np.nanmin(xs), np.nanmax(xs)
    y_min, y_max = np.nanmin(ys), np.nanmax(ys)
    pad = 0.045 * max(x_max - x_min, y_max - y_min)
    for ax in axes:
        ax.set_xlim(x_min - pad, x_max + pad)
        ax.set_ylim(y_min - pad, y_max + pad)


def plot_reference(ax: plt.Axes, ref: pd.DataFrame, helper) -> None:
    for label in helper.Z_BLOB_ORDER:
        sub = ref[ref["leiden_consensus_label"].eq(label)]
        if sub.empty:
            continue
        ax.scatter(
            sub["z_umap_1"],
            sub["z_umap_2"],
            s=0.16 if label != "uncertain" else 0.24,
            c=helper.Z_BLOB_COLORS.get(label, "#8C8C8C"),
            alpha=0.82 if label != "uncertain" else 0.48,
            linewidths=0,
            rasterized=True,
        )
    clean_umap_axis(ax)


def plot_query_category(ax: plt.Axes, ref: pd.DataFrame, table: pd.DataFrame, category: str, helper) -> None:
    ax.scatter(
        ref["z_umap_1"],
        ref["z_umap_2"],
        s=0.055,
        c="#D7D7D7",
        alpha=0.15,
        linewidths=0,
        rasterized=True,
    )
    panel = table[table["six_blob_vs_x_category"].eq(category)]
    if category == "x_annlevel2_confident_z_six_blob_not":
        label_order = helper.ANN2_ORDER
        color_map = helper.ANN2_COLORS
        point_size = 1.22
    else:
        label_order = helper.Z_BLOB_ORDER
        color_map = helper.Z_BLOB_COLORS
        point_size = 0.95

    for label in label_order:
        sub = panel[panel["plot_label"].eq(label)]
        if sub.empty:
            continue
        ax.scatter(
            sub["z_ref_umap_1"],
            sub["z_ref_umap_2"],
            s=point_size,
            c=color_map.get(label, "#8C8C8C"),
            alpha=0.74,
            linewidths=0,
            rasterized=True,
        )
    clean_umap_axis(ax)


def plot_uncertainty_density(ax: plt.Axes, df: pd.DataFrame):
    x = df["x_annlevel2_uncertainty"].to_numpy(float)
    z = df["z_blob_uncertainty"].to_numpy(float)
    hist, _, _ = np.histogram2d(x, z, bins=np.linspace(0, 1, DENSITY_BINS + 1))
    color_values = np.log10(hist.T + 1.0)
    im = ax.imshow(
        color_values,
        origin="lower",
        extent=(0, 1, 0, 1),
        aspect="equal",
        cmap="viridis",
        vmin=0,
        vmax=max(1.0, float(color_values.max())),
        interpolation="nearest",
    )
    ax.axvline(THRESHOLD, color="white", linestyle="--", linewidth=1.1)
    ax.axhline(THRESHOLD, color="white", linestyle="--", linewidth=1.1)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Expression uncertainty", fontsize=15.8)
    ax.set_ylabel("Cell-embedding uncertainty", fontsize=15.8)
    ax.tick_params(labelsize=14.4, length=2.8)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    return im


def add_legends(ax: plt.Axes, im, fig: plt.Figure, helper) -> None:
    ax.axis("off")
    z_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markerfacecolor=helper.Z_BLOB_COLORS.get(label, "#8C8C8C"),
            markeredgecolor="none",
            markersize=5.4,
            label=CLUSTER_DISPLAY_LABELS.get(label, label),
        )
        for label in helper.Z_BLOB_ORDER
    ]
    ann2_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markerfacecolor=helper.ANN2_COLORS[label],
            markeredgecolor="none",
            markersize=5.2,
            label=label,
        )
        for label in helper.ANN2_ORDER
    ]
    leg1 = ax.legend(
        handles=z_handles,
        title="Cell-embedding cluster\n(A, B, D)",
        loc="upper left",
        bbox_to_anchor=(0.00, 1.01),
        frameon=False,
        fontsize=13.9,
        title_fontsize=14.8,
        handletextpad=0.45,
        borderaxespad=0,
        labelspacing=0.32,
        columnspacing=0.95,
        ncol=4,
    )
    ax.add_artist(leg1)
    leg2 = ax.legend(
        handles=ann2_handles,
        title="Expression level-2 label\n(C)",
        loc="upper left",
        bbox_to_anchor=(0.00, 0.60),
        frameon=False,
        fontsize=12.9,
        title_fontsize=14.0,
        handletextpad=0.35,
        borderaxespad=0,
        labelspacing=0.26,
        columnspacing=0.75,
        ncol=2,
    )
    ax.add_artist(leg2)

    cax = ax.inset_axes([0.00, 0.035, 0.86, 0.045])
    cbar = fig.colorbar(im, cax=cax, orientation="horizontal")
    cbar.set_label(r"$\log_{10}(\mathrm{count}+1)$ for E", fontsize=13.4, labelpad=1.6)
    cbar.ax.tick_params(labelsize=12.9, length=2.2, pad=1.0)


def write_summaries(ref: pd.DataFrame, table: pd.DataFrame, density_df: pd.DataFrame) -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    summary_rows = [
        {"panel": "A", "content": "reference clusters", "n_cells": len(ref)},
        {
            "panel": "B",
            "content": "cell-embedding confident, expression-based not confident",
            "n_cells": int((table["six_blob_vs_x_category"] == PANEL_CATEGORY["B"]).sum()),
        },
        {
            "panel": "C",
            "content": "expression-based confident, cell-embedding not confident",
            "n_cells": int((table["six_blob_vs_x_category"] == PANEL_CATEGORY["C"]).sum()),
        },
        {
            "panel": "D",
            "content": "both transfer approaches confident",
            "n_cells": int((table["six_blob_vs_x_category"] == PANEL_CATEGORY["D"]).sum()),
        },
        {"panel": "E", "content": "joint transfer uncertainty density", "n_cells": len(density_df)},
    ]
    summary = pd.DataFrame(summary_rows)
    summary["x_uncertainty_pearson_with_z"] = np.nan
    summary.loc[summary["panel"].eq("E"), "x_uncertainty_pearson_with_z"] = density_df[
        "x_annlevel2_uncertainty"
    ].corr(density_df["z_blob_uncertainty"], method="pearson")
    summary["x_uncertainty_spearman_with_z"] = np.nan
    summary.loc[summary["panel"].eq("E"), "x_uncertainty_spearman_with_z"] = density_df[
        "x_annlevel2_uncertainty"
    ].corr(density_df["z_blob_uncertainty"], method="spearman")
    summary.to_csv(SUMMARY_TSV, sep="\t", index=False)

    counts = (
        density_df["six_blob_vs_x_category"]
        .value_counts()
        .rename_axis("category")
        .reset_index(name="n_cells")
    )
    counts["fraction"] = counts["n_cells"] / len(density_df)
    counts.to_csv(QUADRANT_COUNTS_TSV, sep="\t", index=False)


def save_figure(fig: plt.Figure) -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTDIR / f"{STEM}.png", dpi=450, bbox_inches="tight")
    fig.savefig(OUTDIR / f"{STEM}.pdf", bbox_inches="tight")
    fig.savefig(OUTDIR / f"{STEM}.svg", bbox_inches="tight")


def main() -> None:
    helper = load_z_umap_helper()
    ref, ref_x = helper.load_reference()
    table = helper.get_plot_table(ref_x, ref)
    density_df = pd.read_csv(
        JOINED,
        sep="\t",
        usecols=[
            "x_annlevel2_uncertainty",
            "z_blob_uncertainty",
            "six_blob_vs_x_category",
        ],
    )
    write_summaries(ref, table, density_df)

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
    fig, axes = plt.subplots(
        2,
        3,
        figsize=(14.0, 8.4),
        dpi=220,
        gridspec_kw={"width_ratios": [1.0, 1.0, 1.6], "height_ratios": [1.0, 1.0]},
    )

    ax_a, ax_b, ax_legend = axes[0]
    ax_c, ax_d, ax_e = axes[1]

    plot_reference(ax_a, ref, helper)
    plot_query_category(ax_b, ref, table, PANEL_CATEGORY["B"], helper)
    plot_query_category(ax_c, ref, table, PANEL_CATEGORY["C"], helper)
    plot_query_category(ax_d, ref, table, PANEL_CATEGORY["D"], helper)
    set_umap_limits([ax_a, ax_b, ax_c, ax_d], ref, table)

    ax_a.set_ylabel("Z-UMAP 2", fontsize=15.8)
    ax_c.set_ylabel("Z-UMAP 2", fontsize=15.8)
    ax_c.set_xlabel("Z-UMAP 1", fontsize=15.8)
    ax_d.set_xlabel("Z-UMAP 1", fontsize=15.8)

    im = plot_uncertainty_density(ax_e, density_df)
    add_legends(ax_legend, im, fig, helper)

    for label, ax in [("A", ax_a), ("B", ax_b), ("C", ax_c), ("D", ax_d), ("E", ax_e)]:
        add_panel_label(ax, label)

    fig.subplots_adjust(left=0.055, right=0.985, bottom=0.07, top=0.965, wspace=0.17, hspace=0.18)
    save_figure(fig)
    plt.close(fig)

    print(f"wrote {OUTDIR / (STEM + '.png')}")
    print(f"wrote {SUMMARY_TSV}")
    print(f"wrote {QUADRANT_COUNTS_TSV}")


if __name__ == "__main__":
    main()
