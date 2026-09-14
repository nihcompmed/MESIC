#!/usr/bin/env python3
"""Render Step14 transferred Unknown cells on the Step12 MESIC Z UMAP.

This Step14 plotting helper reads the Step09 Banovich/Kropski MESIC Z NPZ, the
Step12 consensus UMAP cache, the Step14 query MESIC Z cache, and the Step14
joined transfer comparison ledger. It projects selected query cells onto the
reference Z-UMAP by distance-weighted reference-neighbor averaging, then writes
a four-panel diagnostic plot and compact plotting ledgers under
``results/step14_hlca_unknown_transfer/figures``.

The script only renders/exports plot support from generated upstream outputs.
It does not rerun Step12 consensus clustering, does not change Step14 transfer
assignments, and does not read Step15 manuscript-support files.
"""

from __future__ import annotations

import os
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
RESULT_ROOT = ROOT / "results/step14_hlca_unknown_transfer"
OUTDIR = RESULT_ROOT / "figures/annlevel2_unknown_newp_transfer_z_umap_four_panel"

os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplconfig"))

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402


REFERENCE_Z_NPZ = (
    ROOT
    / "results/step09_expression_projection/hlca_banovich_kropski"
    / "banovich_newP_corefiltered_for_leiden_precompute.npz"
)
REFERENCE_UMAP_NPZ = (
    ROOT
    / "results/step12_hlca_leiden_consensus/consensus/umap"
    / "newP_corefiltered_z49_umap_nn40_min0p1_seed2023_consensus95.npz"
)
QUERY_NPZ = RESULT_ROOT / "query_cache/hlca_annlevel2_unknown_newP_corefiltered_z49.npz"
JOINED = (
    RESULT_ROOT
    / "comparison_newP_blob_vs_scanvi_annlevel2"
    / "annlevel2_unknown_x_scanvi_annlevel2_vs_newP_blob_transfer_joined.tsv.gz"
)
BLOB_ASSIGNMENTS = (
    RESULT_ROOT
    / "newP_corefiltered_blob_k50_u0p2_hlca_euclidean"
    / "newP_corefiltered_z49_newP_blob_assignments.tsv.gz"
)

STEM = "fig_hlca_annlevel2_unknown_newp_transfer_z_umap_four_panel"
PLOT_TABLE = OUTDIR / f"{STEM}_plot_table.tsv.gz"
SUMMARY_TSV = OUTDIR / f"{STEM}_summary.tsv"
LABEL_COUNTS_TSV = OUTDIR / f"{STEM}_label_counts.tsv"

K = 50
Z_BLOB_ORDER = ["C1", "C2", "C3", "C4", "C5", "C6", "uncertain"]
Z_BLOB_COLORS = {
    "C1": "#00897B",
    "C2": "#E66100",
    "C3": "#3366CC",
    "C4": "#C2185B",
    "C5": "#6F42C1",
    "C6": "#558B2F",
    "uncertain": "#8C8C8C",
}
CATEGORY_ORDER = [
    "z_six_blob_confident_x_annlevel2_not",
    "x_annlevel2_confident_z_six_blob_not",
    "both_x_annlevel2_and_z_six_blob_confident",
]
CATEGORY_TITLES = {
    "z_six_blob_confident_x_annlevel2_not": "Cell-embedding only",
    "x_annlevel2_confident_z_six_blob_not": "Expression-based only",
    "both_x_annlevel2_and_z_six_blob_confident": "Both confident",
}
ANN2_ORDER = [
    "Alveolar epithelium",
    "Airway epithelium",
    "Myeloid",
    "Lymphoid",
    "Blood vessels",
    "Lymphatic EC",
    "Fibroblast lineage",
    "Smooth muscle",
    "Mesothelium",
]
ANN2_COLORS = {
    "Alveolar epithelium": "#D55E00",
    "Airway epithelium": "#CC79A7",
    "Myeloid": "#0072B2",
    "Lymphoid": "#56B4E9",
    "Blood vessels": "#009E73",
    "Lymphatic EC": "#78B7C5",
    "Fibroblast lineage": "#6F42C1",
    "Smooth muscle": "#E69F00",
    "Mesothelium": "#8C6D31",
}


def decode_array(values: np.ndarray) -> np.ndarray:
    return np.asarray(
        [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in values],
        dtype=object,
    )


def compute_weights(distances: np.ndarray) -> np.ndarray:
    distances64 = np.asarray(distances, dtype=np.float64)
    row_std = np.std(distances64, axis=1)
    weights = np.empty_like(distances64, dtype=np.float64)

    flat = row_std <= 1e-12
    if np.any(~flat):
        scale = (2.0 / row_std[~flat]) ** 2
        weights[~flat, :] = np.exp(-distances64[~flat, :] / scale[:, None])
    if np.any(flat):
        weights[flat, :] = 1.0

    denom = weights.sum(axis=1, keepdims=True)
    denom[denom <= 0] = 1.0
    return weights / denom


def load_reference() -> tuple[pd.DataFrame, np.ndarray]:
    with np.load(REFERENCE_Z_NPZ, allow_pickle=True) as z_npz:
        ref_x = np.asarray(z_npz["X_leiden"], dtype=np.float32)
        ref_ids = decode_array(np.asarray(z_npz["cell_ids"]))
    with np.load(REFERENCE_UMAP_NPZ, allow_pickle=True) as umap_npz:
        umap = np.asarray(umap_npz["umap"], dtype=np.float32)
        umap_ids = decode_array(np.asarray(umap_npz["cell_ids"]))
        labels = decode_array(np.asarray(umap_npz["leiden_final_label"]))

    if not np.array_equal(ref_ids, umap_ids):
        mismatch = int(np.sum(ref_ids != umap_ids))
        raise ValueError(f"{mismatch:,} reference cell-id mismatches between Z and UMAP files.")

    ref = pd.DataFrame(
        {
            "cell_id": ref_ids,
            "z_umap_1": umap[:, 0],
            "z_umap_2": umap[:, 1],
            "leiden_consensus_label": labels,
        }
    )
    return ref, ref_x


def build_plot_table(ref_x: np.ndarray, ref: pd.DataFrame) -> pd.DataFrame:
    joined_cols = [
        "cell_id",
        "z_blob_candidate_label",
        "z_blob_candidate_confidence",
        "z_blob_transfer_status",
        "z_blob_transferred_label",
        "x_annlevel2_candidate_label",
        "x_annlevel2_candidate_confidence",
        "x_annlevel2_transfer_status",
        "x_annlevel2_transferred_label",
        "z_blob_confident_six",
        "x_annlevel2_confident",
        "six_blob_vs_x_category",
    ]
    joined = pd.read_csv(JOINED, sep="\t", usecols=joined_cols)
    rows = pd.read_csv(BLOB_ASSIGNMENTS, sep="\t", usecols=["cell_id", "row_index"])
    joined = joined.merge(rows, on="cell_id", how="left", validate="one_to_one")
    selected = joined[joined["six_blob_vs_x_category"].isin(CATEGORY_ORDER)].copy()
    selected = selected.sort_values("row_index").reset_index(drop=True)

    if selected["row_index"].isna().any():
        missing = int(selected["row_index"].isna().sum())
        raise ValueError(f"{missing:,} selected cells lack query row indices.")

    with np.load(QUERY_NPZ, allow_pickle=True) as query_npz:
        query_x = np.asarray(query_npz["X_leiden"], dtype=np.float32)
        query_ids = decode_array(np.asarray(query_npz["cell_ids"]))

    row_index = selected["row_index"].to_numpy(dtype=np.int64)
    expected_ids = selected["cell_id"].astype(str).to_numpy(dtype=object)
    observed_ids = query_ids[row_index]
    if not np.array_equal(expected_ids, observed_ids):
        mismatch = int(np.sum(expected_ids != observed_ids))
        raise ValueError(f"{mismatch:,} row-index/cell-id mismatches in selected cells.")

    nn = NearestNeighbors(n_neighbors=K, metric="euclidean", algorithm="brute", n_jobs=-1)
    nn.fit(np.ascontiguousarray(ref_x, dtype=np.float32))
    distances, indices = nn.kneighbors(
        np.ascontiguousarray(query_x[row_index], dtype=np.float32),
        n_neighbors=K,
        return_distance=True,
    )
    weights = compute_weights(distances)
    ref_umap = ref[["z_umap_1", "z_umap_2"]].to_numpy(dtype=np.float32)
    coords = np.einsum("ij,ijk->ik", weights, ref_umap[indices]).astype(np.float32)

    selected["z_ref_umap_1"] = coords[:, 0]
    selected["z_ref_umap_2"] = coords[:, 1]
    selected["nearest_distance_recomputed"] = distances[:, 0]
    selected["kth_neighbor_distance_recomputed"] = distances[:, -1]

    selected["plot_label"] = selected["z_blob_transferred_label"]
    selected["plot_label_source"] = "Cell-embedding cluster"
    selected["plot_color_family"] = "z_blob"

    x_only = selected["six_blob_vs_x_category"].eq("x_annlevel2_confident_z_six_blob_not")
    selected.loc[x_only, "plot_label"] = selected.loc[x_only, "x_annlevel2_transferred_label"]
    selected.loc[x_only, "plot_label_source"] = "Expression-based ann_level_2"
    selected.loc[x_only, "plot_color_family"] = "ann_level_2"

    return selected


def get_plot_table(ref_x: np.ndarray, ref: pd.DataFrame) -> pd.DataFrame:
    if PLOT_TABLE.exists():
        return pd.read_csv(PLOT_TABLE, sep="\t")
    table = build_plot_table(ref_x, ref)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    table.to_csv(PLOT_TABLE, sep="\t", index=False, compression="gzip")
    return table


def set_shared_limits(axes: list[plt.Axes], ref: pd.DataFrame, query: pd.DataFrame) -> None:
    xs = np.concatenate([ref["z_umap_1"].to_numpy(float), query["z_ref_umap_1"].to_numpy(float)])
    ys = np.concatenate([ref["z_umap_2"].to_numpy(float), query["z_ref_umap_2"].to_numpy(float)])
    x_min, x_max = np.nanmin(xs), np.nanmax(xs)
    y_min, y_max = np.nanmin(ys), np.nanmax(ys)
    pad = 0.045 * max(x_max - x_min, y_max - y_min)
    for ax in axes:
        ax.set_xlim(x_min - pad, x_max + pad)
        ax.set_ylim(y_min - pad, y_max + pad)


def clean_axis(ax: plt.Axes) -> None:
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("Z-UMAP 1", fontsize=13)
    ax.set_ylabel("Z-UMAP 2", fontsize=13)
    for spine in ax.spines.values():
        spine.set_visible(False)


def add_panel_title(ax: plt.Axes, panel: str, title: str, detail: str) -> None:
    ax.text(
        -0.065,
        1.035,
        panel,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=19,
        fontweight="bold",
        clip_on=False,
    )
    ax.text(
        0.005,
        1.035,
        title,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=15,
        clip_on=False,
    )
    ax.text(
        0.005,
        0.985,
        detail,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=11.5,
        color="#3A3A3A",
        clip_on=False,
    )


def plot_reference_panel(ax: plt.Axes, ref: pd.DataFrame) -> None:
    for label in Z_BLOB_ORDER:
        sub = ref[ref["leiden_consensus_label"].eq(label)]
        if sub.empty:
            continue
        ax.scatter(
            sub["z_umap_1"],
            sub["z_umap_2"],
            s=0.20 if label != "uncertain" else 0.32,
            c=Z_BLOB_COLORS.get(label, "#8C8C8C"),
            alpha=0.84 if label != "uncertain" else 0.52,
            linewidths=0,
            rasterized=True,
        )
    clean_axis(ax)


def plot_category_panel(ax: plt.Axes, ref: pd.DataFrame, table: pd.DataFrame, category: str) -> None:
    ax.scatter(
        ref["z_umap_1"],
        ref["z_umap_2"],
        s=0.08,
        c="#D7D7D7",
        alpha=0.18,
        linewidths=0,
        rasterized=True,
    )
    panel = table[table["six_blob_vs_x_category"].eq(category)]
    if category == "x_annlevel2_confident_z_six_blob_not":
        label_order = ANN2_ORDER
        color_map = ANN2_COLORS
        point_size = 1.55
    else:
        label_order = Z_BLOB_ORDER
        color_map = Z_BLOB_COLORS
        point_size = 1.15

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
    clean_axis(ax)


def add_legends(fig: plt.Figure) -> None:
    z_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markerfacecolor=Z_BLOB_COLORS.get(label, "#8C8C8C"),
            markeredgecolor="none",
            markersize=6.8,
            label=label,
        )
        for label in Z_BLOB_ORDER
    ]
    ann2_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="none",
            markerfacecolor=ANN2_COLORS[label],
            markeredgecolor="none",
            markersize=6.8,
            label=label,
        )
        for label in ANN2_ORDER
    ]
    leg1 = fig.legend(
        handles=z_handles,
        title="Cell-embedding cluster\n(A,B,D)",
        loc="center right",
        bbox_to_anchor=(0.985, 0.68),
        frameon=False,
        fontsize=10.2,
        title_fontsize=11.2,
        borderaxespad=0,
        handletextpad=0.55,
    )
    fig.add_artist(leg1)
    fig.legend(
        handles=ann2_handles,
        title="Expression level-2 label\n(C)",
        loc="center right",
        bbox_to_anchor=(0.985, 0.27),
        frameon=False,
        fontsize=9.6,
        title_fontsize=10.6,
        borderaxespad=0,
        handletextpad=0.55,
    )


def write_summaries(table: pd.DataFrame, ref: pd.DataFrame) -> pd.DataFrame:
    rows = [
        {
            "panel": "A",
            "category": "leiden_consensus_reference",
            "n_cells": len(ref),
            "color_meaning": "Cell-embedding clusters C1-C6 and uncertain",
        }
    ]
    for panel, category in zip(["B", "C", "D"], CATEGORY_ORDER):
        sub = table[table["six_blob_vs_x_category"].eq(category)]
        rows.append(
            {
                "panel": panel,
                "category": category,
                "n_cells": len(sub),
                "color_meaning": sub["plot_label_source"].iloc[0] if len(sub) else "",
            }
        )
    summary = pd.DataFrame(rows)
    summary.to_csv(SUMMARY_TSV, sep="\t", index=False)

    label_counts = (
        table.groupby(["six_blob_vs_x_category", "plot_label_source", "plot_label"])
        .size()
        .rename("n_cells")
        .reset_index()
    )
    label_counts["percent_within_category"] = label_counts["n_cells"] / label_counts.groupby(
        "six_blob_vs_x_category"
    )["n_cells"].transform("sum") * 100.0
    label_counts.to_csv(LABEL_COUNTS_TSV, sep="\t", index=False)
    return summary


def save_figure(fig: plt.Figure) -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTDIR / f"{STEM}.png", dpi=450)
    fig.savefig(OUTDIR / f"{STEM}.pdf")
    fig.savefig(OUTDIR / f"{STEM}.svg")


def main() -> None:
    ref, ref_x = load_reference()
    table = get_plot_table(ref_x, ref)
    summary = write_summaries(table, ref)

    plt.rcParams.update(
        {
            "font.family": "Arial",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(12.9, 10.0), constrained_layout=False)
    axes_flat = axes.ravel()

    plot_reference_panel(axes_flat[0], ref)
    add_panel_title(
        axes_flat[0],
        "A",
        "Reference clusters",
        f"n={len(ref):,}; color=C1-C6/uncertain",
    )

    for ax, panel_label, category in zip(axes_flat[1:], ["B", "C", "D"], CATEGORY_ORDER):
        plot_category_panel(ax, ref, table, category)
        sub = table[table["six_blob_vs_x_category"].eq(category)]
        if category == "x_annlevel2_confident_z_six_blob_not":
            detail = f"n={len(sub):,}; color=expression level-2"
        else:
            detail = f"n={len(sub):,}; color=C1-C6"
        add_panel_title(ax, panel_label, CATEGORY_TITLES[category], detail)

    set_shared_limits(list(axes_flat), ref, table)
    add_legends(fig)
    fig.subplots_adjust(left=0.065, right=0.78, bottom=0.055, top=0.94, wspace=0.12, hspace=0.20)
    save_figure(fig)
    plt.close(fig)

    print(summary.to_string(index=False))
    print(f"wrote {OUTDIR / (STEM + '.png')}")


if __name__ == "__main__":
    main()
