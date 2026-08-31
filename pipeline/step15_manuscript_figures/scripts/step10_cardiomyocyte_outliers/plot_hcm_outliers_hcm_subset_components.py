#!/usr/bin/env python3
from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/matplotlib")

import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import fisher_exact


def find_repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in [here.parent, *here.parents]:
        if (parent / "pipeline").is_dir() and (parent / "results").is_dir():
            return parent
    raise RuntimeError(f"Could not find repository root from {here}")


ROOT = find_repo_root()
RESULT_DIR = ROOT / "results" / "step10_cardiomyocyte_outliers"
GLOBAL_DIR = RESULT_DIR / "global_ledoitwolf_mahalanobis_drop_zero_core"
ENET_DIR = RESULT_DIR / "outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core"
FIG_DIR = ROOT / "results" / "step15_manuscript_figures" / "figures"

RANKED_TSV = GLOBAL_DIR / "global_mahalanobis_ranked.tsv"
COEF_TSV = ENET_DIR / "enet_saga_selected_final_coefficients.tsv"
SUMMARY_TSV = ENET_DIR / "enet_saga_selected_model_summary.tsv"

OUT_PNG = FIG_DIR / "fig_hcm_outliers_hcm_subset_components.png"
OUT_PDF = FIG_DIR / "fig_hcm_outliers_hcm_subset_components.pdf"
OUT_AUDIT = FIG_DIR / "fig_hcm_outliers_hcm_subset_components_seed021_top1_outlier_enet_audit.tsv"


DISEASE_ORDER = ["HCM", "DCM", "NF"]
DISEASE_COLORS = {
    "HCM": "#cf3f3c",
    "DCM": "#5f8fbd",
    "NF": "#8e8e8b",
}
COMPONENT_COLOR = "#4C78A8"
EDGE_COLOR = "#303030"
GRID_COLOR = "#e7e1d8"
TOP_N_COMPONENTS = 5

SHORT_LABELS = {
    8: "fatty acid metabolism",
    9: "hexosyltransferase",
    10: "unresolved",
    11: "calcium entry/cation channel",
    12: "unresolved",
    15: "postsynaptic receptor",
    28: "inositol phosphate phosphatase",
    30: "respiratory chain",
    31: "chromatin / epigenetic regulation",
    36: "methyltransferase",
    41: "GTPase regulator",
    44: "RNA catabolism",
    42: "chromatin / ER-Golgi transport",
    47: "segmentation TFs",
}


def p_label(p_value: float) -> str:
    if p_value < 1e-3:
        return f"{p_value:.1e}"
    return f"{p_value:.3f}"


def short_label(component_1based: int, component_name: str) -> str:
    label = SHORT_LABELS.get(component_1based)
    if label is None:
        label = str(component_name).split(" + ")[0]
    return f"C{component_1based:02d}  {label}"


def disease_percent_table(ranked: pd.DataFrame) -> tuple[pd.DataFrame, float, float]:
    all_cells = ranked.copy()
    top_cells = ranked.loc[ranked["global_top_0p01"].astype(bool)].copy()

    rows = []
    for group_name, df in [("All CM", all_cells), ("Top 1%\noutliers", top_cells)]:
        total = len(df)
        counts = df["disease"].value_counts()
        for disease in DISEASE_ORDER:
            n = int(counts.get(disease, 0))
            rows.append(
                {
                    "group": group_name,
                    "disease": disease,
                    "n": n,
                    "total": total,
                    "percent": 100.0 * n / total,
                }
            )

    all_hcm = int((all_cells["disease"] == "HCM").sum())
    top_hcm = int((top_cells["disease"] == "HCM").sum())
    all_nonhcm = len(all_cells) - all_hcm
    top_nonhcm = len(top_cells) - top_hcm
    table = [[top_hcm, top_nonhcm], [all_hcm - top_hcm, all_nonhcm - top_nonhcm]]
    _, p_value = fisher_exact(table, alternative="greater")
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
    summary: pd.Series,
    fold_enrichment: float,
    p_value: float,
) -> None:
    mpl.rcParams.update(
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
    gs = fig.add_gridspec(
        1,
        2,
        width_ratios=[0.92, 2.48],
        left=0.07,
        right=0.99,
        bottom=0.18,
        top=0.86,
        wspace=0.30,
    )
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
                    f"{disease}\n{height:.1f}%",
                    ha="center",
                    va="center",
                    color="white",
                    fontsize=15,
                    fontweight="bold",
                    linespacing=0.92,
                )
            bottom += height
        ax_a.text(xpos, -2.8, f"{group}\n(n={total:,})", ha="center", va="top", fontsize=14)

    ax_a.text(
        0.50,
        101.2,
        f"HCM: {fold_enrichment:.2f}-fold, p = {p_label(p_value)}",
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
    colors = [COMPONENT_COLOR for _ in range(len(plot_df))]
    ax_b.barh(
        y_positions,
        plot_df["coefficient_energy_percent"],
        color=colors,
        edgecolor=EDGE_COLOR,
        linewidth=0.9,
        height=0.70,
    )
    ax_b.set_yticks([])

    name_x = 10.55
    for ypos, row in zip(y_positions, plot_df.itertuples(index=False)):
        value = float(row.coefficient_energy_percent)
        percent_label = f"{row.coefficient_energy_percent:.1f}%"
        if value >= 40:
            percent_x = value + 0.75
            percent_color = "#202020"
            percent_ha = "left"
        elif value >= 5.5:
            percent_x = value - 0.7
            percent_color = "white"
            percent_ha = "right"
        else:
            percent_x = value + 0.7
            percent_color = "#202020"
            percent_ha = "left"
        ax_b.text(
            percent_x,
            ypos,
            percent_label,
            va="center",
            ha=percent_ha,
            fontsize=17,
            color=percent_color,
            fontweight="bold",
        )
        if int(row.component_1based) == 11:
            ax_b.text(
                name_x,
                ypos,
                row.display_label,
                va="center",
                ha="left",
                fontsize=20,
                color="white",
                fontweight="bold",
            )
        else:
            ax_b.text(
                name_x,
                ypos,
                row.display_label,
                va="center",
                ha="left",
                fontsize=20,
                color="#202020",
            )

    ax_b.set_xlabel("Class-separation contribution (%)", fontsize=19)
    ax_b.set_xlim(0, 66)
    ax_b.set_xticks([0, 10, 20, 30, 40, 50, 60])
    ax_b.tick_params(axis="x", labelsize=15)
    ax_b.grid(axis="x", color=GRID_COLOR, linewidth=0.9)
    ax_b.set_axisbelow(True)
    fig.text(0.018, 0.905, "A", fontsize=23, fontweight="bold")
    fig.text(0.35, 0.905, "B", fontsize=23, fontweight="bold")

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=450)
    fig.savefig(OUT_PDF)
    plt.close(fig)


def main() -> None:
    ranked = pd.read_csv(RANKED_TSV, sep="\t")
    coef = pd.read_csv(COEF_TSV, sep="\t").sort_values("rank_abs_coefficient")
    summary = pd.read_csv(SUMMARY_TSV, sep="\t").iloc[0]

    disease_df, fold_enrichment, p_value = disease_percent_table(ranked)
    audit = make_enet_audit(coef, summary)
    audit.to_csv(OUT_AUDIT, sep="\t", index=False)
    plot_figure(disease_df, audit, summary, fold_enrichment, p_value)

    print(f"Wrote {OUT_PNG}")
    print(f"Wrote {OUT_PDF}")
    print(f"Wrote {OUT_AUDIT}")
    print("\nTop all-outlier surrogate components:")
    print(
        audit[
            [
                "rank_abs_coefficient",
                "component_1based",
                "coefficient",
                "coefficient_energy_percent",
                "coefficient_energy_cumulative_percent",
                "suggested_component_label",
            ]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
