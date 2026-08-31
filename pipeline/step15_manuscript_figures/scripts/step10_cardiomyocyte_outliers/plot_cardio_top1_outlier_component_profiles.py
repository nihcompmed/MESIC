#!/usr/bin/env python3
from __future__ import annotations

import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/matplotlib")

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


def find_repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in [here.parent, *here.parents]:
        if (parent / "pipeline").is_dir() and (parent / "results").is_dir():
            return parent
    raise RuntimeError(f"Could not find repository root from {here}")


ROOT = find_repo_root()
RESULT_DIR = ROOT / "results" / "step10_cardiomyocyte_outliers"
Z_NPZ = ROOT / "results" / "step09_expression_projection" / "cardiomyocyte" / "z_cell_k50_ls1_seed021.npz"
GLOBAL_DIR = RESULT_DIR / "global_ledoitwolf_mahalanobis_drop_zero_core"
RANKED_TSV = GLOBAL_DIR / "global_mahalanobis_ranked.tsv"
RUN_METADATA_JSON = GLOBAL_DIR / "run_metadata.json"

OUT_DIR = ROOT / "results" / "step15_manuscript_figures" / "figures"
OUT_PNG = OUT_DIR / "fig_supp_cardio_top1_outlier_component_profiles.png"
OUT_PDF = OUT_DIR / "fig_supp_cardio_top1_outlier_component_profiles.pdf"
OUT_HIGHLIGHT_TSV = OUT_DIR / "fig_supp_cardio_top1_outlier_component_profiles_highlighted_cells.tsv"
OUT_SUMMARY_TSV = OUT_DIR / "fig_supp_cardio_top1_outlier_component_profiles_summary.tsv"

RANDOM_SEED = 20260827

OUTLIER_COLOR = "#0072B2"
HIGHLIGHT_COLORS = ["#111111", "#6A3D9A", "#008B6F", "#B87500", "#7A7A7A"]
LR_COMPONENTS = [11, 30, 12, 8, 36]


def line_collection(
    x: np.ndarray,
    y: np.ndarray,
    color: str,
    alpha: float,
    linewidth: float,
    zorder: float = 1,
) -> LineCollection:
    segments = [np.column_stack([x, row]) for row in y]
    return LineCollection(
        segments,
        colors=color,
        alpha=alpha,
        linewidths=linewidth,
        rasterized=True,
        zorder=zorder,
    )


def choose_highlight_rows(top: pd.DataFrame) -> pd.DataFrame:
    choices: list[tuple[str, pd.Series]] = []

    def add_choice(reason: str, frame: pd.DataFrame) -> None:
        if frame.empty:
            return
        row = frame.sort_values("global_mahalanobis_rank").iloc[0]
        if any(str(existing.cell_id) == str(row.cell_id) for _, existing in choices):
            return
        choices.append((reason, row))

    add_choice("highest-ranked HCM outlier", top.loc[top["disease"].eq("HCM")])
    add_choice("highest-ranked NF outlier", top.loc[top["disease"].eq("NF")])
    add_choice("highest-ranked DCM outlier", top.loc[top["disease"].eq("DCM")])

    hcm = top.loc[top["disease"].eq("HCM")].sort_values("global_mahalanobis_rank")
    if not hcm.empty:
        median_i = len(hcm) // 2
        row = hcm.iloc[median_i]
        if not any(str(existing.cell_id) == str(row.cell_id) for _, existing in choices):
            choices.append(("median-ranked HCM outlier", row))

    boundary = top.sort_values("global_mahalanobis_rank").iloc[-1]
    if not any(str(existing.cell_id) == str(boundary.cell_id) for _, existing in choices):
        choices.append(("top-one-percent boundary outlier", boundary))

    rows = []
    for i, (reason, row) in enumerate(choices[: len(HIGHLIGHT_COLORS)]):
        out = row.to_dict()
        out["selection_reason"] = reason
        out["plot_color"] = HIGHLIGHT_COLORS[i]
        rows.append(out)
    return pd.DataFrame(rows)


def avoid_label_collisions(y: np.ndarray, ymin: float, ymax: float, min_gap: float = 0.42) -> np.ndarray:
    adjusted = np.asarray(y, dtype=float).copy()
    order = np.argsort(adjusted)
    for pos in range(1, len(order)):
        prev = order[pos - 1]
        curr = order[pos]
        if adjusted[curr] - adjusted[prev] < min_gap:
            adjusted[curr] = adjusted[prev] + min_gap
    overflow = adjusted.max(initial=ymin) - (ymax - 0.35)
    if overflow > 0:
        adjusted -= overflow
    order = np.argsort(adjusted)[::-1]
    for pos in range(1, len(order)):
        prev = order[pos - 1]
        curr = order[pos]
        if adjusted[prev] - adjusted[curr] < min_gap:
            adjusted[curr] = adjusted[prev] - min_gap
    underflow = (ymin + 0.35) - adjusted.min(initial=ymax)
    if underflow > 0:
        adjusted += underflow
    return adjusted


def summarize_profiles(ranked: pd.DataFrame, z_keep: np.ndarray) -> pd.DataFrame:
    rows = []
    groups = [
        (
            "remaining_cardiomyocytes",
            ranked.loc[~ranked["global_top_0p01"].astype(bool), "z_matrix_row_index"].to_numpy(dtype=int),
        ),
        (
            "top1pct_outliers_all",
            ranked.loc[ranked["global_top_0p01"].astype(bool), "z_matrix_row_index"].to_numpy(dtype=int),
        ),
    ]
    for disease in ["HCM", "DCM", "NF"]:
        groups.append(
            (
                f"top1pct_outliers_{disease}",
                ranked.loc[
                    ranked["global_top_0p01"].astype(bool) & ranked["disease"].eq(disease),
                    "z_matrix_row_index",
                ].to_numpy(dtype=int),
            )
        )

    for label, indices in groups:
        values = np.abs(z_keep[indices, :])
        per_cell_max = values.max(axis=1)
        n_abs_ge_2 = (values >= 2).sum(axis=1)
        n_abs_ge_3 = (values >= 3).sum(axis=1)
        rows.append(
            {
                "group": label,
                "n_cells": int(values.shape[0]),
                "median_abs_component_score": float(np.median(values)),
                "median_max_abs_component_score_per_cell": float(np.median(per_cell_max)),
                "median_n_components_abs_ge_2_per_cell": float(np.median(n_abs_ge_2)),
                "median_n_components_abs_ge_3_per_cell": float(np.median(n_abs_ge_3)),
                "max_abs_component_score": float(values.max()),
            }
        )
    return pd.DataFrame(rows)


def trace_alpha(n_profiles: int) -> float:
    if n_profiles <= 25:
        return 0.55
    if n_profiles <= 50:
        return 0.38
    return 0.20


def draw_profile_panel(
    ax: plt.Axes,
    panel_letter: str,
    title: str,
    profile_z: np.ndarray,
    background_z: np.ndarray,
    x_pos: np.ndarray,
    keep_components: np.ndarray,
    y_min: float,
    y_max: float,
    highlights: pd.DataFrame | None = None,
    highlight_z: np.ndarray | None = None,
    show_xlabel: bool = False,
    show_ylabel: bool = False,
) -> None:
    for component in LR_COMPONENTS:
        if component in keep_components:
            local = int(np.flatnonzero(keep_components == component)[0])
            ax.axvspan(local - 0.42, local + 0.42, color="#eadfb8", alpha=0.30, lw=0, zorder=-3)

    ax.fill_between(
        x_pos,
        np.quantile(background_z, 0.10, axis=0),
        np.quantile(background_z, 0.90, axis=0),
        color="#bcbcbc",
        alpha=0.55,
        linewidth=0,
        zorder=-2,
    )
    ax.vlines(x_pos, y_min, y_max, color="#e2e2e2", linewidth=0.48, alpha=0.88, zorder=0)
    ax.add_collection(
        line_collection(
            x_pos,
            profile_z,
            OUTLIER_COLOR,
            trace_alpha(profile_z.shape[0]),
            0.66,
            zorder=1.5,
        )
    )

    if highlights is not None and highlight_z is not None:
        final_y = highlight_z[:, -1]
        label_y = avoid_label_collisions(final_y, y_min, y_max, min_gap=0.62)
        for i, (_, row) in enumerate(highlights.iterrows()):
            color = row["plot_color"]
            y = highlight_z[i, :]
            ax.plot(
                x_pos,
                y,
                color=color,
                linewidth=2.45,
                solid_joinstyle="round",
                solid_capstyle="round",
                zorder=5,
                path_effects=[pe.Stroke(linewidth=3.7, foreground="white", alpha=0.85), pe.Normal()],
            )
            label = f"rank {int(row['global_mahalanobis_rank'])}, {row['disease']}"
            ax.annotate(
                label,
                xy=(x_pos[-1], y[-1]),
                xytext=(x_pos[-1] + 1.05, label_y[i]),
                ha="left",
                va="center",
                color=color,
                fontsize=8.3,
                fontweight="bold",
                arrowprops={
                    "arrowstyle": "-",
                    "color": color,
                    "linewidth": 1.0,
                    "shrinkA": 0,
                    "shrinkB": 0,
                    "alpha": 0.9,
                },
                zorder=6,
            )

    ax.axhline(0, color="#202020", linewidth=0.92, alpha=0.72, zorder=2)
    for y in [-4, -2, 2, 4, 6]:
        ax.axhline(y, color="#d8d8d8", linewidth=0.64, zorder=0)

    ax.set_xlim(-0.5, len(keep_components) + 6.4)
    ax.set_ylim(y_min, y_max)
    ax.set_yticks([-6, -4, -2, 0, 2, 4, 6])
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"C{c:02d}" for c in keep_components], rotation=90, fontsize=6.4)
    if not show_xlabel:
        ax.tick_params(axis="x", labelbottom=False)
    else:
        ax.set_xlabel("MESIC component")
    if show_ylabel:
        ax.set_ylabel("standardized score")

    for tick, component in zip(ax.get_xticklabels(), keep_components):
        if int(component) in LR_COMPONENTS:
            tick.set_fontweight("bold")
            tick.set_color("#5f4b00")

    ax.text(
        0.004,
        0.94,
        panel_letter,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=13,
        fontweight="bold",
    )
    ax.set_title(title, loc="left", fontsize=11.5, pad=7)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ranked = pd.read_csv(RANKED_TSV, sep="\t")
    with np.load(Z_NPZ, allow_pickle=True) as z:
        x_full = np.asarray(z["X_leiden"], dtype=np.float32)

    with RUN_METADATA_JSON.open() as handle:
        metadata = json.load(handle)
    keep_components = np.asarray(metadata["keep_components_1based"], dtype=int)
    z_keep = x_full[:, keep_components - 1]
    x_pos = np.arange(len(keep_components))

    top = ranked.loc[ranked["global_top_0p01"].astype(bool)].copy()
    top = top.sort_values("global_mahalanobis_rank").reset_index(drop=True)
    top_indices = top["z_matrix_row_index"].to_numpy(dtype=int)
    non_top_indices = ranked.loc[~ranked["global_top_0p01"].astype(bool), "z_matrix_row_index"].to_numpy(dtype=int)

    highlights = choose_highlight_rows(top)
    highlight_indices = highlights["z_matrix_row_index"].to_numpy(dtype=int)

    summary = summarize_profiles(ranked, z_keep)
    summary.to_csv(OUT_SUMMARY_TSV, sep="\t", index=False)

    highlight_out = highlights[
        [
            "selection_reason",
            "plot_color",
            "global_mahalanobis_rank",
            "cell_id",
            "disease",
            "donor_id",
            "biosample_id",
            "cell_type_leiden0.6",
            "SubCluster",
            "global_mahalanobis_d2",
            "global_mahalanobis_d",
            "z_matrix_row_index",
        ]
    ].copy()
    highlight_z = z_keep[highlight_indices, :]
    highlight_out["max_abs_standardized_component_score"] = np.max(np.abs(highlight_z), axis=1)
    highlight_out["n_components_abs_ge_2"] = np.sum(np.abs(highlight_z) >= 2, axis=1)
    highlight_out["n_components_abs_ge_3"] = np.sum(np.abs(highlight_z) >= 3, axis=1)
    highlight_out.to_csv(OUT_HIGHLIGHT_TSV, sep="\t", index=False)

    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 11,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 1.0,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )

    fig, axes = plt.subplots(4, 1, figsize=(15.8, 12.0), dpi=320, sharex=True, sharey=True)
    y_min, y_max = -6.2, 7.4
    background_z = z_keep[non_top_indices, :]

    panels = [
        (
            "A",
            f"All top-1% outliers (n={len(top_indices):,})",
            top_indices,
            highlights,
            highlight_z,
        ),
        (
            "B",
            f"HCM outliers only (n={(top['disease'] == 'HCM').sum():,})",
            top.loc[top["disease"].eq("HCM"), "z_matrix_row_index"].to_numpy(dtype=int),
            None,
            None,
        ),
        (
            "C",
            f"DCM outliers only (n={(top['disease'] == 'DCM').sum():,})",
            top.loc[top["disease"].eq("DCM"), "z_matrix_row_index"].to_numpy(dtype=int),
            None,
            None,
        ),
        (
            "D",
            f"NF outliers only (n={(top['disease'] == 'NF').sum():,})",
            top.loc[top["disease"].eq("NF"), "z_matrix_row_index"].to_numpy(dtype=int),
            None,
            None,
        ),
    ]

    for panel_index, (ax, panel) in enumerate(zip(axes, panels)):
        panel_letter, title, panel_indices, panel_highlights, panel_highlight_z = panel
        draw_profile_panel(
            ax,
            panel_letter,
            title,
            z_keep[panel_indices, :],
            background_z,
            x_pos,
            keep_components,
            y_min,
            y_max,
            highlights=panel_highlights,
            highlight_z=panel_highlight_z,
            show_xlabel=panel_index == len(panels) - 1,
            show_ylabel=True,
        )

    handles = [
        Patch(facecolor="#bcbcbc", edgecolor="none", alpha=0.55, label=f"remaining cells 10-90% (n={len(non_top_indices):,})"),
        Line2D([0], [0], color=OUTLIER_COLOR, lw=2.0, alpha=0.85, label=f"top 1% outliers (n={len(top_indices):,})"),
        Line2D([0], [0], color="#111111", lw=2.8, alpha=0.95, label="labeled outlier examples"),
        Patch(facecolor="#eadfb8", edgecolor="none", alpha=0.55, label="Figure 4B components"),
    ]
    fig.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(0.055, 0.985),
        ncol=4,
        frameon=False,
        handlelength=1.8,
        columnspacing=1.25,
        fontsize=9.8,
    )
    fig.suptitle(
        "Cardiomyocyte top-1% Mahalanobis outlier profiles across standardized MESIC components",
        x=0.055,
        y=0.997,
        ha="left",
        fontsize=14,
    )

    fig.tight_layout(rect=(0, 0, 1, 0.95), h_pad=0.65)
    fig.savefig(OUT_PNG, bbox_inches="tight")
    fig.savefig(OUT_PDF, bbox_inches="tight")
    plt.close(fig)

    print(f"Wrote {OUT_PNG}")
    print(f"Wrote {OUT_PDF}")
    print(f"Wrote {OUT_HIGHLIGHT_TSV}")
    print(f"Wrote {OUT_SUMMARY_TSV}")


if __name__ == "__main__":
    main()
