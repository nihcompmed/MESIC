#!/usr/bin/env python3
"""Plot length distributions for the NCBI summary texts used for embedding."""

from __future__ import annotations

import os
import re
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/matplotlib")

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def find_repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in [here.parent, *here.parents]:
        if (parent / "pipeline").is_dir() and (parent / "results").is_dir():
            return parent
    raise RuntimeError(f"Could not find repository root from {here}")


ROOT = find_repo_root()
INPUT_TSV = (
    ROOT
    / "results/step01_ncbi_summary_texts"
    / "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv"
)
FIG_DIR = ROOT / "results/step15_manuscript_figures/figures"
OUT_STEM = "fig_supp_ncbi_summary_length_distribution"


def whitespace_token_count(text: str) -> int:
    return len(str(text).split())


def sentence_count(text: str) -> int:
    pieces = re.split(r"[.!?]+\s*", str(text).strip())
    return sum(1 for piece in pieces if piece)


def summarize(values: pd.Series) -> dict[str, float]:
    qs = values.quantile([0.1, 0.25, 0.5, 0.75, 0.9, 0.95]).to_dict()
    return {
        "min": float(values.min()),
        "p10": float(qs[0.1]),
        "p25": float(qs[0.25]),
        "median": float(qs[0.5]),
        "p75": float(qs[0.75]),
        "p90": float(qs[0.9]),
        "p95": float(qs[0.95]),
        "max": float(values.max()),
        "mean": float(values.mean()),
    }


def add_hist(ax: plt.Axes, values: pd.Series, bins: np.ndarray, xlabel: str) -> None:
    ax.hist(values, bins=bins, color="#4C78A8", edgecolor="white", linewidth=0.35)
    median = values.median()
    p90 = values.quantile(0.9)
    ax.axvline(median, color="#222222", linewidth=1.4)
    ax.axvline(p90, color="#C44E52", linewidth=1.4, linestyle="--")
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Genes")
    ax.grid(axis="y", color="#D9D9D9", linewidth=0.6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def main() -> None:
    df = pd.read_csv(INPUT_TSV, sep="\t")
    text = df["embedding_text_summary_only"].fillna("").astype(str)

    lengths = pd.DataFrame(
        {
            "gene_name": df["gene_name"],
            "summary_length_chars": text.str.len(),
            "summary_length_words": text.map(whitespace_token_count),
            "summary_sentence_count": text.map(sentence_count),
        }
    )

    summary_rows = []
    for column in ["summary_length_chars", "summary_length_words", "summary_sentence_count"]:
        row = {"metric": column, "n_genes": len(lengths)}
        row.update(summarize(lengths[column]))
        summary_rows.append(row)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    lengths.to_csv(FIG_DIR / f"{OUT_STEM}_per_gene.tsv", sep="\t", index=False)
    pd.DataFrame(summary_rows).to_csv(FIG_DIR / f"{OUT_STEM}_summary.tsv", sep="\t", index=False)

    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.5,
            "axes.labelsize": 9,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), dpi=320)
    char_bins = np.linspace(0, min(2600, lengths["summary_length_chars"].max()), 53)
    word_bins = np.linspace(0, min(430, lengths["summary_length_words"].max()), 44)
    add_hist(axes[0], lengths["summary_length_chars"], char_bins, "Summary length, characters")
    add_hist(axes[1], lengths["summary_length_words"], word_bins, "Summary length, whitespace tokens")

    for ax, label in zip(axes, ["A", "B"], strict=True):
        ax.text(-0.08, 1.03, label, transform=ax.transAxes, fontsize=11, fontweight="bold")

    handles = [
        mpl.lines.Line2D([0], [0], color="#222222", linewidth=1.4, label="Median"),
        mpl.lines.Line2D([0], [0], color="#C44E52", linewidth=1.4, linestyle="--", label="90th percentile"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.52, 1.02))
    fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=2.0)

    for ext in ["png", "pdf"]:
        fig.savefig(FIG_DIR / f"{OUT_STEM}.{ext}", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
