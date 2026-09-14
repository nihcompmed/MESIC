#!/usr/bin/env python3
"""Plot the compact Step10 cardiomyocyte outlier display figure.

This is a display helper, not a statistical-analysis step. It reads generated
Step10 outputs: the all-cell Mahalanobis ranking, the selected elastic-net
coefficient table, and the selected model summary. It then writes a PNG/PDF
figure plus a small audit table containing the plotted disease-composition and
coefficient summaries.

The script does not recompute MESIC projections, redefine outlier cells, refit
the elastic-net model, or change any Step10 statistical result. Component labels
are shortened only for display.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path.cwd() / ".mplconfig"))

import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import fisher_exact


ROOT = Path(__file__).resolve().parents[3]
DISEASE_ORDER = ["HCM", "DCM", "NF"]
DISEASE_COLORS = {"HCM": "#cf3f3c", "DCM": "#5f8fbd", "NF": "#8e8e8b"}
COMPONENT_COLOR = "#4C78A8"
GRID_COLOR = "#e7e1d8"
TOP_N_COMPONENTS = 5

SHORT_LABELS = {
    8: "fatty acid metabolism",
    11: "calcium entry/cation channel",
    12: "unresolved",
    28: "inositol phosphate phosphatase",
    30: "respiratory chain",
    41: "GTPase regulator",
    44: "RNA catabolism",
    47: "segmentation TFs",
}


def p_label(p_value: float) -> str:
    if p_value < 1e-3:
        return "%.1e" % p_value
    return "%.3f" % p_value


def short_label(component_1based: int, component_name: str) -> str:
    label = SHORT_LABELS.get(component_1based)
    if label is None:
        label = str(component_name).split(" + ")[0]
    return "C%02d  %s" % (component_1based, label)


def disease_percent_table(ranked: pd.DataFrame) -> tuple[pd.DataFrame, float, float]:
    all_cells = ranked.copy()
    top_cells = ranked.loc[ranked["global_top_0p01"].astype(bool)].copy()
    rows = []
    for group_name, df in [("All CM", all_cells), ("Top 1%\noutliers", top_cells)]:
        total = len(df)
        counts = df["disease"].value_counts()
        for disease in DISEASE_ORDER:
            n = int(counts.get(disease, 0))
            rows.append({"group": group_name, "disease": disease, "n": n, "total": total, "percent": 100.0 * n / total})

    all_hcm = int((all_cells["disease"] == "HCM").sum())
    top_hcm = int((top_cells["disease"] == "HCM").sum())
    all_nonhcm = len(all_cells) - all_hcm
    top_nonhcm = len(top_cells) - top_hcm
    _, p_value = fisher_exact(
        [[top_hcm, top_nonhcm], [all_hcm - top_hcm, all_nonhcm - top_nonhcm]],
        alternative="greater",
    )
    fold_enrichment = (top_hcm / len(top_cells)) / (all_hcm / len(all_cells))
    return pd.DataFrame(rows), fold_enrichment, p_value


def make_enet_audit(coef: pd.DataFrame, summary: pd.Series) -> pd.DataFrame:
    audit = coef.head(TOP_N_COMPONENTS).copy()
    audit["display_label"] = [
        short_label(int(c), n)
        for c, n in zip(audit["component_1based"], audit["suggested_component_label"])
    ]
    audit["coefficient_energy_percent"] = 100.0 * audit["coefficient_energy_fraction"]
    audit["coefficient_energy_cumulative_percent"] = 100.0 * audit["coefficient_energy_cumulative_fraction"]
    audit["coefficient_sign"] = audit["coefficient"].map(lambda x: "positive" if x > 0 else "negative")
    audit["selected_C"] = float(summary["C"])
    audit["selected_l1_ratio"] = float(summary["l1_ratio"])
    audit["cv_mean_auroc"] = float(summary["mean_val_roc_auc"])
    audit["cv_mean_average_precision"] = float(summary["mean_val_average_precision"])
    audit["cv_mean_f1_at_prevalence"] = float(summary["mean_val_f1_at_prevalence"])
    audit["final_top5_energy_fraction"] = float(summary["final_top5_energy_fraction"])
    audit["final_top10_energy_fraction"] = float(summary["final_top10_energy_fraction"])
    audit["final_effective_n_energy_ipr"] = float(summary["final_effective_n_energy_ipr"])
    return audit[
        [
            "rank_abs_coefficient",
            "component_1based",
            "suggested_component_label",
            "status",
            "coefficient",
            "abs_coefficient",
            "coefficient_sign",
            "coefficient_energy_fraction",
            "coefficient_energy_percent",
            "coefficient_energy_cumulative_fraction",
            "coefficient_energy_cumulative_percent",
            "n_core_genes_in_heart_matched",
            "core_genes_in_heart_matched",
            "selected_C",
            "selected_l1_ratio",
            "cv_mean_auroc",
            "cv_mean_average_precision",
            "cv_mean_f1_at_prevalence",
            "final_top5_energy_fraction",
            "final_top10_energy_fraction",
            "final_effective_n_energy_ipr",
            "display_label",
        ]
    ]


def plot_figure(
    disease_df: pd.DataFrame,
    audit: pd.DataFrame,
    fold_enrichment: float,
    p_value: float,
    out_png: Path,
    out_pdf: Path,
) -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 15,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 1.25,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    fig = plt.figure(figsize=(13.2, 5.35))
    gs = fig.add_gridspec(1, 2, width_ratios=[0.92, 2.48], left=0.07, right=0.99, bottom=0.18, top=0.86, wspace=0.30)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])

    group_labels = ["All CM", "Top 1%\noutliers"]
    for xpos, group in enumerate(group_labels):
        group_df = disease_df.loc[disease_df["group"] == group]
        bottom = 0.0
        total = int(group_df["total"].iloc[0])
        for disease in DISEASE_ORDER:
            row = group_df.loc[group_df["disease"] == disease].iloc[0]
            height = float(row["percent"])
            ax_a.bar(
                xpos,
                height,
                bottom=bottom,
                width=0.58,
                color=DISEASE_COLORS[disease],
                edgecolor="white",
                linewidth=1.0,
            )
            if height >= 6:
                ax_a.text(
                    xpos,
                    bottom + height / 2,
                    "%s\n%.1f%%" % (disease, height),
                    ha="center",
                    va="center",
                    color="white",
                    fontsize=15,
                    fontweight="bold",
                    linespacing=0.92,
                )
            bottom += height
        ax_a.text(xpos, -2.8, "%s\n(n=%s)" % (group, format(total, ",")), ha="center", va="top", fontsize=14)
    ax_a.text(
        0.50,
        101.2,
        "HCM: %.2f-fold, p = %s" % (fold_enrichment, p_label(p_value)),
        ha="center",
        va="bottom",
        fontsize=14.5,
    )
    ax_a.set_xlim(-0.37, 1.37)
    ax_a.set_ylim(0, 100)
    ax_a.set_xticks([])
    ax_a.set_yticks([0, 20, 40, 60, 80, 100])
    ax_a.tick_params(axis="y", labelsize=14)
    ax_a.set_ylabel("Disease composition (%)", fontsize=17)
    ax_a.grid(axis="y", color=GRID_COLOR, linewidth=0.9)
    ax_a.set_axisbelow(True)

    plot_df = audit.iloc[::-1].copy()
    y_positions = list(range(len(plot_df)))
    ax_b.barh(
        y_positions,
        plot_df["coefficient_energy_percent"],
        color=COMPONENT_COLOR,
        edgecolor="#303030",
        linewidth=0.9,
        height=0.70,
    )
    ax_b.set_yticks([])
    name_x = 10.55
    for ypos, row in zip(y_positions, plot_df.itertuples(index=False)):
        value = float(row.coefficient_energy_percent)
        pct = "%.1f%%" % row.coefficient_energy_percent
        if value >= 40:
            pct_x = value + 0.75
            pct_color = "#202020"
            pct_ha = "left"
        elif value >= 5.5:
            pct_x = value - 0.7
            pct_color = "white"
            pct_ha = "right"
        else:
            pct_x = value + 0.7
            pct_color = "#202020"
            pct_ha = "left"
        ax_b.text(pct_x, ypos, pct, va="center", ha=pct_ha, fontsize=14, color=pct_color, fontweight="bold")
        ax_b.text(name_x, ypos, row.display_label, va="center", ha="left", fontsize=14.2, color="#202020")
        sign = "-" if row.coefficient < 0 else "+"
        ax_b.text(47.8, ypos, sign, va="center", ha="center", fontsize=16, color="#202020", fontweight="bold")

    ax_b.set_xlim(0, 51)
    ax_b.set_xlabel("Elastic-net coefficient energy among top components (%)", fontsize=16)
    ax_b.set_title("Top outlier-associated MESIC components", loc="left", fontsize=17, pad=12)
    ax_b.set_axisbelow(True)
    ax_b.grid(axis="x", color=GRID_COLOR, linewidth=0.9)
    ax_b.set_yticklabels([])
    ax_b.tick_params(axis="x", labelsize=14)
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ranked-tsv",
        type=Path,
        default=ROOT
        / "results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_mahalanobis_ranked.tsv",
    )
    parser.add_argument(
        "--coefficients-tsv",
        type=Path,
        default=ROOT
        / "results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_selected_final_coefficients.tsv",
    )
    parser.add_argument(
        "--model-summary-tsv",
        type=Path,
        default=ROOT
        / "results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_selected_model_summary.tsv",
    )
    parser.add_argument("--outdir", type=Path, default=ROOT / "results/step10_cardiomyocyte_outliers/figures")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    ranked = pd.read_csv(args.ranked_tsv, sep="\t")
    coef = pd.read_csv(args.coefficients_tsv, sep="\t")
    summary = pd.read_csv(args.model_summary_tsv, sep="\t").iloc[0]
    disease_df, fold_enrichment, p_value = disease_percent_table(ranked)
    audit = make_enet_audit(coef, summary)
    audit.to_csv(args.outdir / "cardiomyocyte_seed021_outlier_enet_summary_figure_audit.tsv", sep="\t", index=False)
    plot_figure(
        disease_df,
        audit,
        fold_enrichment,
        p_value,
        args.outdir / "cardiomyocyte_seed021_outlier_enet_summary.png",
        args.outdir / "cardiomyocyte_seed021_outlier_enet_summary.pdf",
    )
    print("Saved Step10 figure outputs to %s" % args.outdir)


if __name__ == "__main__":
    main()
