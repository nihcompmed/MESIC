#!/usr/bin/env python3
"""Plot a legacy optional Step14 confidence-overlap comparison.

This optional helper compares Step14 ann_level_2 confidence categories with a
locally generated level-1 diagnostic table when that optional table is present.
It writes a stacked-count figure and compact TSV under
``results/step14_hlca_unknown_transfer/figures``.

This script is not part of the primary Step14 transfer contract or the Figure 7
notebook bridge. It only renders an optional local diagnostic from generated
Step14 outputs and does not read Step15 manuscript-support files.
"""

from __future__ import annotations

import os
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
import numpy as np
import pandas as pd


TASK_FIG_DIR = ROOT / "results/step14_hlca_unknown_transfer/figures"

LEVEL1_UNCERTAINTIES = (
    ROOT
    / "results/step14_hlca_unknown_transfer/level1_optional"
    / "annlevel1_unknown_x_scanvi_vs_z49_knn_uncertainties.tsv.gz"
)
LEVEL2_CATEGORY_COUNTS = (
    ROOT
    / "results/step14_hlca_unknown_transfer/comparison_newP_blob_vs_scanvi_annlevel2"
    / "six_blob_vs_scanvi_annlevel2_confidence_category_counts.tsv"
)

CATEGORIES = [
    "Both confident",
    "Cell-embedding only",
    "Expression-based only",
    "Neither confident",
]
COLORS = {
    "Both confident": "#1F7A68",
    "Cell-embedding only": "#55B99C",
    "Expression-based only": "#68778D",
    "Neither confident": "#D7D7D7",
}


def _as_bool(series: pd.Series) -> np.ndarray:
    return series.astype(str).str.lower().isin({"true", "1", "yes"}).to_numpy()


def level1_counts() -> dict[str, int | str]:
    df = pd.read_csv(LEVEL1_UNCERTAINTIES, sep="\t")
    x_conf = _as_bool(df["x_confident_ann1"])
    z_conf = _as_bool(df["z_confident_six_blob"])
    return {
        "level": f"Level 1\nn={len(df):,}",
        "Both confident": int(np.sum(z_conf & x_conf)),
        "Cell-embedding only": int(np.sum(z_conf & ~x_conf)),
        "Expression-based only": int(np.sum(~z_conf & x_conf)),
        "Neither confident": int(np.sum(~z_conf & ~x_conf)),
    }


def level2_counts() -> dict[str, int | str]:
    counts = pd.read_csv(LEVEL2_CATEGORY_COUNTS, sep="\t")
    observed = dict(zip(counts["six_blob_vs_x_category"], counts["n"]))
    total = int(counts["n"].sum())
    return {
        "level": f"Level 2\nn={total:,}",
        "Both confident": int(observed["both_x_annlevel2_and_z_six_blob_confident"]),
        "Cell-embedding only": int(observed["z_six_blob_confident_x_annlevel2_not"]),
        "Expression-based only": int(observed["x_annlevel2_confident_z_six_blob_not"]),
        "Neither confident": int(observed["neither_x_annlevel2_nor_z_six_blob_confident"]),
    }


def save(fig: plt.Figure, stem: str) -> None:
    TASK_FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(TASK_FIG_DIR / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(TASK_FIG_DIR / f"{stem}.pdf", bbox_inches="tight")


def plot_stacked_overlap() -> None:
    data = pd.DataFrame([level1_counts(), level2_counts()]).set_index("level")
    totals = data.sum(axis=1)
    perc = data.div(totals, axis=0) * 100.0

    TASK_FIG_DIR.mkdir(parents=True, exist_ok=True)
    data.to_csv(TASK_FIG_DIR / "fig_hlca_unknown_transfer_confidence_overlap_stacked_counts.tsv", sep="\t")

    fig, ax = plt.subplots(figsize=(8.4, 3.2), dpi=220)
    y = np.arange(len(data.index))
    left = np.zeros(len(data.index))
    for category in CATEGORIES:
        vals = perc[category].to_numpy()
        bars = ax.barh(
            y,
            vals,
            left=left,
            color=COLORS[category],
            height=0.48,
            label=category,
        )
        for i, (bar, pct, count) in enumerate(zip(bars, vals, data[category].to_numpy())):
            if pct < 7:
                continue
            x = left[i] + pct / 2.0
            text_color = "white" if category != "Neither confident" else "#202020"
            ax.text(
                x,
                bar.get_y() + bar.get_height() / 2,
                f"{pct:.1f}%\n{count:,}",
                ha="center",
                va="center",
                fontsize=9.0,
                color=text_color,
                fontweight="bold" if category != "Neither confident" else "normal",
            )
        left += vals

    ax.set_xlim(0, 100)
    ax.set_yticks(y, labels=data.index, fontsize=10.5)
    ax.invert_yaxis()
    ax.set_xlabel("Unknown cells (%)", fontsize=11.5)
    ax.grid(axis="x", color="#E8E8E8", linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ["top", "right", "left"]:
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.legend(
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=4,
        fontsize=8.8,
        handlelength=1.4,
        columnspacing=1.0,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.91))
    save(fig, "fig_hlca_unknown_transfer_confidence_overlap_stacked_notitle")
    plt.close(fig)


def main() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.labelcolor": "#202020",
            "xtick.color": "#202020",
            "ytick.color": "#202020",
        }
    )
    plot_stacked_overlap()


if __name__ == "__main__":
    main()
