#!/usr/bin/env python3
"""Plot the Step14 uncertainty-density comparison.

This Step14 plotting helper reads the joined Step14 comparison ledger produced
by ``run_annlevel2_unknown_newp_local_transfer.py`` and writes a diagnostic
two-dimensional density plot of scANVI ann_level_2 transfer uncertainty versus
MESIC Z-space cluster-transfer uncertainty. It also writes compact summary and
quadrant-count TSV files under ``results/step14_hlca_unknown_transfer/figures``.

The script only renders/exports diagnostic figure support from already
generated Step14 outputs. It does not build query/reference caches, rerun KNN
transfer, or read Step15 manuscript-support files.
"""

from __future__ import annotations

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
RESULT_ROOT = ROOT / "results/step14_hlca_unknown_transfer"
OUTDIR = RESULT_ROOT / "figures/annlevel2_unknown_newp_transfer_uncertainty_density"

os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplconfig"))

import matplotlib.pyplot as plt  # noqa: E402


JOINED = (
    RESULT_ROOT
    / "comparison_newP_blob_vs_scanvi_annlevel2"
    / "annlevel2_unknown_x_scanvi_annlevel2_vs_newP_blob_transfer_joined.tsv.gz"
)
STEM = "fig_hlca_annlevel2_unknown_newp_transfer_uncertainty_density_notitle"
SUMMARY_TSV = OUTDIR / f"{STEM}_summary.tsv"
COUNTS_TSV = OUTDIR / f"{STEM}_quadrant_counts.tsv"

THRESHOLD = 0.2


def load_data() -> pd.DataFrame:
    return pd.read_csv(
        JOINED,
        sep="\t",
        usecols=[
            "cell_id",
            "x_annlevel2_uncertainty",
            "z_blob_uncertainty",
            "x_annlevel2_confident",
            "z_blob_confident_six",
            "six_blob_vs_x_category",
        ],
    )


def summarize(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    x = df["x_annlevel2_uncertainty"]
    z = df["z_blob_uncertainty"]
    summary = pd.DataFrame(
        [
            ("n_cells", len(df)),
            ("pearson_uncertainty", x.corr(z, method="pearson")),
            ("spearman_uncertainty", x.corr(z, method="spearman")),
            ("threshold", THRESHOLD),
            ("x_annlevel2_confident_fraction", float(df["x_annlevel2_confident"].astype(bool).mean())),
            ("z_blob_candidate_uncertainty_lt_threshold_fraction", float((z < THRESHOLD).mean())),
            ("z_blob_confident_six_fraction", float(df["z_blob_confident_six"].astype(bool).mean())),
        ],
        columns=["metric", "value"],
    )
    counts = (
        df["six_blob_vs_x_category"]
        .value_counts()
        .rename_axis("category")
        .reset_index(name="n_cells")
    )
    counts["fraction"] = counts["n_cells"] / len(df)
    return summary, counts


def save_figure(fig: plt.Figure) -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTDIR / f"{STEM}.png", dpi=450, bbox_inches="tight")
    fig.savefig(OUTDIR / f"{STEM}.pdf", bbox_inches="tight")
    fig.savefig(OUTDIR / f"{STEM}.svg", bbox_inches="tight")


def main() -> None:
    df = load_data()
    summary, counts = summarize(df)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    summary.to_csv(SUMMARY_TSV, sep="\t", index=False)
    counts.to_csv(COUNTS_TSV, sep="\t", index=False)

    x = df["x_annlevel2_uncertainty"].to_numpy(float)
    z = df["z_blob_uncertainty"].to_numpy(float)
    hist, xedges, yedges = np.histogram2d(x, z, bins=np.linspace(0, 1, 51))
    color_values = np.log10(hist.T + 1.0)
    vmax = max(1.0, float(color_values.max()))

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )
    fig, ax = plt.subplots(figsize=(5.4, 4.8), dpi=220)
    im = ax.imshow(
        color_values,
        origin="lower",
        extent=(0, 1, 0, 1),
        aspect="equal",
        cmap="viridis",
        vmin=0,
        vmax=vmax,
        interpolation="nearest",
    )
    ax.axvline(THRESHOLD, color="white", linestyle="--", linewidth=1.2)
    ax.axhline(THRESHOLD, color="white", linestyle="--", linewidth=1.2)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Expression-based transfer uncertainty", fontsize=11.5)
    ax.set_ylabel("Cell-embedding transfer uncertainty", fontsize=11.5)
    ax.tick_params(labelsize=9.5)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)

    pearson = float(summary.loc[summary["metric"].eq("pearson_uncertainty"), "value"].iloc[0])
    spearman = float(summary.loc[summary["metric"].eq("spearman_uncertainty"), "value"].iloc[0])
    ax.text(
        0.985,
        0.035,
        f"n = {len(df):,}\nPearson r = {pearson:.3f}\nSpearman rho = {spearman:.3f}",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=8.6,
        bbox={"facecolor": "white", "edgecolor": "#D0D0D0", "boxstyle": "round,pad=0.35", "alpha": 0.92},
    )

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.035)
    cbar.set_label(r"$\log_{10}(\mathrm{count}+1)$", fontsize=9.5)
    cbar.ax.tick_params(labelsize=8.5)

    save_figure(fig)
    plt.close(fig)

    print(summary.to_string(index=False))
    print(counts.to_string(index=False))
    print(f"wrote {OUTDIR / (STEM + '.png')}")


if __name__ == "__main__":
    main()
