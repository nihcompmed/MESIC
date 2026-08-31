#!/usr/bin/env python3
from __future__ import annotations

import os
from pathlib import Path
import textwrap

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/genespar_mpl_cache")

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


def find_repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in [here.parent, *here.parents]:
        if (parent / "pipeline").is_dir() and (parent / "results").is_dir():
            return parent
    raise RuntimeError(f"Could not find repository root from {here}")


ROOT = find_repo_root()
JOINED = (
    ROOT
    / "results/step15_manuscript_figures/figure_support"
    / "leiden_spectral_consensus_joined_labels_umap.tsv.gz"
)
ANN_COLOR_KEY = (
    ROOT / "results/step15_manuscript_figures/figure_support/hlca_ann_level_2_color_key.tsv"
)
OUTDIR = ROOT / "results/step15_manuscript_figures/figures"
OUTSTEM = "fig_hlca_newp_z_umap_consensus_spectral_annlevel2_heatmap_four_panel_2x2_experiment"

XCOL = "newP_corefiltered_z49_umap_1"
YCOL = "newP_corefiltered_z49_umap_2"
LEIDEN_COL = "leiden_final_label"
SPECTRAL_COL = "spectral_nn30_label_aligned_to_leiden"
ANN_COL = "ann_level_2"
LEIDEN_DISPLAY_COL = "leiden_display_label"
SPECTRAL_DISPLAY_COL = "spectral_display_label"

LEIDEN_ORDER = [f"L{i}" for i in range(1, 7)]
SPECTRAL_ORDER = [f"S{i}" for i in range(1, 7)]
LEIDEN_DISPLAY_MAP = {f"C{i}": f"L{i}" for i in range(1, 7)} | {"uncertain": "uncertain"}
SPECTRAL_DISPLAY_MAP = {f"C{i}": f"S{i}" for i in range(1, 7)} | {"uncertain": "uncertain"}
LEIDEN_COLORS = {
    "L1": "#009E73",
    "L2": "#E69F00",
    "L3": "#3B73D9",
    "L4": "#D81B60",
    "L5": "#6A5ACD",
    "L6": "#7CB342",
    "uncertain": "#9E9E9E",
}
SPECTRAL_COLORS = {f"S{i}": LEIDEN_COLORS[f"L{i}"] for i in range(1, 7)} | {"uncertain": "#9E9E9E"}

def require_file(path: Path) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit(f"Missing or empty file: {path}")


def read_inputs() -> tuple[pd.DataFrame, dict[str, str]]:
    require_file(JOINED)
    require_file(ANN_COLOR_KEY)
    usecols = [
        "cell_index",
        "cell_id",
        XCOL,
        YCOL,
        ANN_COL,
        LEIDEN_COL,
        SPECTRAL_COL,
    ]
    df = pd.read_csv(JOINED, sep="\t", usecols=usecols)
    missing = [col for col in usecols if col not in df.columns]
    if missing:
        raise SystemExit(f"Missing expected columns in {JOINED}: {missing}")
    if df["cell_index"].duplicated().any():
        raise SystemExit("Duplicated cell_index values in joined label table.")
    df[LEIDEN_DISPLAY_COL] = df[LEIDEN_COL].astype(str).map(LEIDEN_DISPLAY_MAP).fillna(
        df[LEIDEN_COL].astype(str)
    )
    df[SPECTRAL_DISPLAY_COL] = (
        df[SPECTRAL_COL].astype(str).map(SPECTRAL_DISPLAY_MAP).fillna(df[SPECTRAL_COL].astype(str))
    )

    key = pd.read_csv(ANN_COLOR_KEY, sep="\t")
    ann_colors = dict(zip(key["label"].astype(str), key["color_hex"].astype(str)))
    return df, ann_colors


def load_panel_d_counts(
    df: pd.DataFrame,
    ann_order: list[str],
    leiden_order: list[str],
) -> tuple[pd.DataFrame, pd.Series, pd.Series]:
    display_ann_order = [
        label
        for label in ann_order
        if label not in {"Hematopoietic stem cells", "Submucosal Gland"}
    ]
    counts = pd.crosstab(
        df[ANN_COL].fillna("Unknown").astype(str),
        df[LEIDEN_DISPLAY_COL].fillna("Unknown").astype(str),
    )
    counts = counts.reindex(index=display_ann_order, columns=leiden_order, fill_value=0)
    return counts, counts.sum(axis=1), counts.sum(axis=0)


def legend_handles(
    labels: list[str],
    colors: dict[str, str],
    counts: pd.Series,
    *,
    include_counts: bool,
    marker_size: float,
) -> list[Line2D]:
    handles: list[Line2D] = []
    for label in labels:
        count = int(counts.get(label, 0))
        text = f"{label} ({count:,})" if include_counts and count else label
        handles.append(
            Line2D(
                [0],
                [0],
                marker="o",
                color="none",
                markerfacecolor=colors[label],
                markeredgecolor="none",
                markersize=marker_size,
                label=text,
            )
        )
    return handles


def draw_categorical_umap(
    ax: plt.Axes,
    df: pd.DataFrame,
    col: str,
    order: list[str],
    colors: dict[str, str],
    *,
    point_size: float,
    alpha: float,
    uncertain_first: bool = False,
) -> None:
    x = df[XCOL].to_numpy()
    y = df[YCOL].to_numpy()
    labels = df[col].fillna("Unknown").astype(str)

    draw_order = order
    if uncertain_first and "uncertain" in order:
        draw_order = ["uncertain"] + [x for x in order if x != "uncertain"]

    for label in draw_order:
        mask = labels == label
        if not mask.any():
            continue
        size = point_size * 0.75 if label == "uncertain" else point_size
        panel_alpha = 0.35 if label == "uncertain" else alpha
        ax.scatter(
            x[mask],
            y[mask],
            s=size,
            c=colors.get(label, "#333333"),
            alpha=panel_alpha,
            linewidths=0,
            rasterized=True,
        )


def style_umap_axis(ax: plt.Axes, letter: str, xlim: tuple[float, float], ylim: tuple[float, float]) -> None:
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_facecolor("white")
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("#404040")
        spine.set_linewidth(1.2)
    ax.text(
        -0.065,
        1.03,
        letter,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=44,
        fontweight="bold",
    )


def draw_legend_axis(
    ax: plt.Axes,
    handles: list[Line2D],
    title: str,
    *,
    fontsize: float,
    title_fontsize: float | None = None,
) -> None:
    ax.axis("off")
    ax.legend(
        handles=handles,
        title=title,
        loc="center left",
        bbox_to_anchor=(0.0, 0.5),
        frameon=False,
        fontsize=fontsize,
        title_fontsize=title_fontsize or fontsize + 2,
        borderaxespad=0.0,
        handletextpad=0.45,
        labelspacing=0.42,
    )


def format_count(value: int) -> str:
    if value >= 1000:
        return f"{value / 1000:.1f}k"
    return str(value)


def wrap_label(label: str, width: int = 14) -> str:
    return "\n".join(textwrap.wrap(label, width=width, break_long_words=False))


def draw_panel_d(
    ax: plt.Axes,
    cax: plt.Axes,
    df: pd.DataFrame,
    ann_order: list[str],
    leiden_order: list[str],
) -> None:
    counts, _, _ = load_panel_d_counts(df, ann_order, leiden_order)
    values = counts.to_numpy(dtype=float)
    log_values = np.log10(values + 1.0)
    vmax = float(np.max(log_values))

    im = ax.imshow(log_values, cmap="YlGnBu", vmin=0, vmax=vmax, aspect="auto")
    cbar = ax.figure.colorbar(im, cax=cax)
    cbar.set_label(r"$\log_{10}(\mathrm{count} + 1)$", fontsize=28, labelpad=12)
    cbar.ax.tick_params(labelsize=25)

    ax.set_xticks(np.arange(counts.shape[1]))
    x_ticklabels = ax.set_xticklabels(
        [wrap_label(label, width=9) for label in counts.columns],
        fontsize=24,
        rotation=0,
        ha="center",
    )
    for ticklabel in x_ticklabels:
        if ticklabel.get_text() == "uncertain":
            ticklabel.set_fontsize(20)
    ax.set_yticks(np.arange(counts.shape[0]))
    ax.set_yticklabels(
        [wrap_label(label, width=24) for label in counts.index],
        fontsize=23,
    )
    ax.set_xlabel("")
    ax.set_ylabel("")

    ax.set_xticks(np.arange(-0.5, counts.shape[1], 1), minor=True)
    ax.set_yticks(np.arange(-0.5, counts.shape[0], 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.3)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.tick_params(axis="both", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)

    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            value = int(values[i, j])
            if value == 0:
                continue
            color = "white" if log_values[i, j] > 3.0 else "#202020"
            weight = "bold" if log_values[i, j] > 3.0 else "normal"
            ax.text(
                j,
                i,
                format_count(value),
                ha="center",
                va="center",
                fontsize=21,
                color=color,
                weight=weight,
            )

    ax.text(
        -0.10,
        1.08,
        "D",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=44,
        fontweight="bold",
    )


def write_counts(df: pd.DataFrame, ann_order: list[str], leiden_order: list[str]) -> None:
    records = []
    for panel, col in [
        ("A_leiden_consensus", LEIDEN_DISPLAY_COL),
        ("B_spectral_k6_consensus_aligned", SPECTRAL_DISPLAY_COL),
        ("C_ann_level_2", ANN_COL),
    ]:
        counts = df[col].fillna("Unknown").astype(str).value_counts()
        for label, count in counts.items():
            records.append({"panel": panel, "label": label, "n_cells": int(count)})
    panel_d, ann_totals, cluster_totals = load_panel_d_counts(df, ann_order, leiden_order)
    for label, count in ann_totals.items():
        records.append({"panel": "D_hlca_level_2_all_cells", "label": label, "n_cells": int(count)})
    for label, count in cluster_totals.items():
        records.append({"panel": "D_leiden_all_cells", "label": label, "n_cells": int(count)})

    out = pd.DataFrame.from_records(records)
    panel_d = panel_d.reset_index().rename(columns={"index": "HLCA level-2 label"})
    OUTDIR.mkdir(parents=True, exist_ok=True)
    out.to_csv(OUTDIR / f"{OUTSTEM}_counts.tsv", sep="\t", index=False)
    panel_d.to_csv(OUTDIR / f"{OUTSTEM}_panelD_displayed_counts.tsv", sep="\t", index=False)


def apply_manual_layout(
    ax_a: plt.Axes,
    ax_a_leg: plt.Axes,
    ax_b: plt.Axes,
    ax_b_leg: plt.Axes,
    ax_c: plt.Axes,
    ax_c_leg: plt.Axes,
    ax_d: plt.Axes,
    ax_d_cbar: plt.Axes,
) -> None:
    umap_width = 0.205
    umap_height = 0.380
    ax_a.set_position([0.035, 0.590, umap_width, umap_height])
    ax_b.set_position([0.535, 0.590, umap_width, umap_height])
    ax_c.set_position([0.035, 0.080, umap_width, umap_height])

    ax_a_leg.set_position([0.265, 0.610, 0.225, 0.320])
    ax_b_leg.set_position([0.765, 0.610, 0.225, 0.320])
    ax_c_leg.set_position([0.265, 0.105, 0.255, 0.315])

    ax_d.set_position([0.625, 0.110, 0.300, 0.330])
    ax_d_cbar.set_position([0.940, 0.110, 0.018, 0.330])


def main() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.linewidth": 0.8,
        }
    )
    df, ann_colors = read_inputs()

    x = df[XCOL]
    y = df[YCOL]
    pad_x = (x.max() - x.min()) * 0.035
    pad_y = (y.max() - y.min()) * 0.035
    xlim = (x.min() - pad_x, x.max() + pad_x)
    ylim = (y.min() - pad_y, y.max() + pad_y)

    ann_counts = df[ANN_COL].fillna("Unknown").astype(str).value_counts()
    ann_order = [label for label in ann_counts.index if label in ann_colors]
    for label in ann_counts.index:
        if label not in ann_colors:
            ann_colors[label] = "#444444"
            ann_order.append(label)

    leiden_order = LEIDEN_ORDER + ["uncertain"]
    spectral_order = SPECTRAL_ORDER + ["uncertain"]
    write_counts(df, ann_order, leiden_order)

    fig = plt.figure(figsize=(34.0, 17.2), dpi=300)
    outer = fig.add_gridspec(
        nrows=2,
        ncols=2,
        height_ratios=[0.90, 1.10],
        left=0.035,
        right=0.985,
        bottom=0.06,
        top=0.965,
        wspace=0.20,
        hspace=0.09,
    )
    panel_a = outer[0, 0].subgridspec(1, 2, width_ratios=[1.05, 0.86], wspace=0.07)
    panel_b = outer[0, 1].subgridspec(1, 2, width_ratios=[1.05, 0.86], wspace=0.07)
    panel_c = outer[1, 0].subgridspec(1, 2, width_ratios=[1.15, 0.93], wspace=0.08)
    panel_d = outer[1, 1].subgridspec(
        3,
        3,
        height_ratios=[0.16, 0.68, 0.16],
        width_ratios=[0.10, 0.82, 0.055],
        wspace=0.06,
        hspace=0.0,
    )

    ax_a = fig.add_subplot(panel_a[0, 0])
    ax_a_leg = fig.add_subplot(panel_a[0, 1])
    ax_b = fig.add_subplot(panel_b[0, 0])
    ax_b_leg = fig.add_subplot(panel_b[0, 1])
    ax_c = fig.add_subplot(panel_c[0, 0])
    ax_c_leg = fig.add_subplot(panel_c[0, 1])
    ax_d = fig.add_subplot(panel_d[1, 1])
    ax_d_cbar = fig.add_subplot(panel_d[1, 2])

    draw_categorical_umap(
        ax_a,
        df,
        LEIDEN_DISPLAY_COL,
        leiden_order,
        LEIDEN_COLORS,
        point_size=0.55,
        alpha=0.86,
        uncertain_first=True,
    )
    style_umap_axis(ax_a, "A", xlim, ylim)

    draw_categorical_umap(
        ax_b,
        df,
        SPECTRAL_DISPLAY_COL,
        spectral_order,
        SPECTRAL_COLORS,
        point_size=0.55,
        alpha=0.86,
        uncertain_first=True,
    )
    style_umap_axis(ax_b, "B", xlim, ylim)

    draw_categorical_umap(
        ax_c,
        df,
        ANN_COL,
        ann_order,
        ann_colors,
        point_size=0.52,
        alpha=0.82,
    )
    style_umap_axis(ax_c, "C", xlim, ylim)

    leiden_counts = df[LEIDEN_DISPLAY_COL].fillna("Unknown").astype(str).value_counts()
    spectral_counts = df[SPECTRAL_DISPLAY_COL].fillna("Unknown").astype(str).value_counts()
    leiden_handles = legend_handles(
        leiden_order,
        LEIDEN_COLORS,
        leiden_counts,
        include_counts=True,
        marker_size=17.0,
    )
    spectral_handles = legend_handles(
        spectral_order,
        SPECTRAL_COLORS,
        spectral_counts,
        include_counts=True,
        marker_size=17.0,
    )
    ann_handles = legend_handles(
        ann_order,
        ann_colors,
        ann_counts,
        include_counts=True,
        marker_size=16.0,
    )
    draw_legend_axis(ax_a_leg, leiden_handles, "Leiden cluster label", fontsize=30)
    draw_legend_axis(ax_b_leg, spectral_handles, "Spectral cluster label", fontsize=30)
    draw_legend_axis(ax_c_leg, ann_handles, "HLCA level-2 types", fontsize=26, title_fontsize=28)
    draw_panel_d(ax_d, ax_d_cbar, df, ann_order, leiden_order)
    apply_manual_layout(ax_a, ax_a_leg, ax_b, ax_b_leg, ax_c, ax_c_leg, ax_d, ax_d_cbar)

    OUTDIR.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(OUTDIR / f"{OUTSTEM}.{ext}", bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)


if __name__ == "__main__":
    main()
