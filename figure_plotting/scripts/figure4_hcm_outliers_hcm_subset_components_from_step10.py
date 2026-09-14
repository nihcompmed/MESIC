#!/usr/bin/env python3
"""Render Figure 4 from Step10 outputs using the notebook Figure 4 layout.

This script is the executable bridge between Step10 and
`figure_plotting/notebooks/figure4_hcm_outliers_hcm_subset_components.ipynb`.
The notebook renders Figure 4 from a prepared plotting TSV. This script derives
the same plotting table from generated Step10 outputs and then uses the same
two-panel plotting logic as the notebook.

Inputs
------
The script reads generated Step10 outputs:

- `results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_mahalanobis_ranked.tsv`
- `results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_selected_final_coefficients.tsv`
- `results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_selected_model_summary.tsv`

It does not read
`figure_plotting/data/figure4_hcm_outliers_hcm_subset_components.tsv` as input.

Outputs
-------
By default, the script writes:

- `figure/Figure_4.jpg`
- `figure/fig_hcm_outliers_hcm_subset_components.jpg`
- `figure_plotting/data/figure4_hcm_outliers_hcm_subset_components_from_step10.tsv`

The derived TSV has the same schema as the notebook's prepared input table. To
refresh the exact notebook input file from Step10 outputs, pass:

`--plotting-data-out figure_plotting/data/figure4_hcm_outliers_hcm_subset_components.tsv`
"""

from __future__ import annotations

import argparse
import os
import tempfile
from pathlib import Path

if "MPLCONFIGDIR" not in os.environ:
    matplotlib_cache = Path(tempfile.gettempdir()) / "mesic_matplotlib_cache"
    matplotlib_cache.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(matplotlib_cache)

import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd
from PIL import Image
from scipy.stats import fisher_exact


DISEASE_ORDER = ["HCM", "DCM", "NF"]
DISEASE_COLORS = {"HCM": "#cf3f3c", "DCM": "#5f8fbd", "NF": "#8e8e8b"}
COMPONENT_COLOR = "#4C78A8"
GRID_COLOR = "#F1F1F1"
EDGE_COLOR = "#303030"
PERCENT_COLOR = "#202020"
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
    42: "chromatin / ER-Golgi transport",
    44: "RNA catabolism",
    47: "segmentation TFs",
}

PLOTTING_COLUMNS = [
    "figure",
    "panel",
    "record_type",
    "group_order",
    "group_key",
    "group_label",
    "group_total",
    "disease_order",
    "disease",
    "disease_n",
    "percent",
    "bar_bottom_percent",
    "bar_top_percent",
    "color",
    "component_rank",
    "component_1based",
    "component",
    "component_label",
    "display_label",
    "coefficient_energy_fraction",
    "coefficient_energy_percent",
    "coefficient",
    "coefficient_sign",
    "name_x",
    "percent_label_outside",
    "fold_enrichment",
    "fisher_greater_p",
    "summary_label",
    "selected_C",
    "selected_l1_ratio",
    "cv_mean_auroc",
    "cv_mean_average_precision",
    "cv_mean_f1_at_prevalence",
    "final_top5_energy_fraction",
]


def find_repo_root() -> Path:
    """Find the MESIC repository root from the current working directory."""
    start = Path.cwd().resolve()
    for candidate in [start, *start.parents]:
        if (candidate / "figure_plotting").is_dir() and (candidate / "pipeline").is_dir():
            return candidate
    raise RuntimeError("Could not find repository root. Run this script from the repository or a subdirectory.")


ROOT = find_repo_root()
STEP10_DIR = ROOT / "results" / "step10_cardiomyocyte_outliers"
GLOBAL_DIR = STEP10_DIR / "global_ledoitwolf_mahalanobis_drop_zero_core"
ENET_DIR = STEP10_DIR / "outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core"


def repo_path(path: Path) -> Path:
    return path if path.is_absolute() else ROOT / path


def display_path(path: Path) -> Path:
    """Return a repo-relative path when possible, otherwise the absolute path."""
    try:
        return path.relative_to(ROOT)
    except ValueError:
        return path


def require_file(path: Path, label: str) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty {label}: {path}. Run Step10 first.")


def p_label(p_value: float) -> str:
    if p_value < 1e-3:
        return f"{p_value:.1e}"
    return f"{p_value:.3f}"


def component_label(component_1based: int, suggested_component_label: str) -> str:
    label = SHORT_LABELS.get(component_1based)
    if label is not None:
        return label
    if suggested_component_label:
        return str(suggested_component_label).split(" + ")[0]
    return "unresolved"


def save_rgb_jpeg(fig: plt.Figure, output_path: Path, dpi: int = 300, quality: int = 95) -> None:
    """Save a high-quality JPEG without an alpha channel for journal upload."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = output_path.with_name(f"{output_path.stem}_tmp.jpg")
    fig.savefig(tmp_path, dpi=dpi, facecolor="white", transparent=False, format="jpg", pil_kwargs={"quality": quality})
    with Image.open(tmp_path) as image:
        image.convert("RGB").save(output_path, dpi=(dpi, dpi), quality=quality, subsampling=0)
    tmp_path.unlink()


def build_panel_a_rows(ranked: pd.DataFrame) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    top = ranked.loc[ranked["global_top_0p01"].astype(bool)].copy()
    groups = [
        (1, "all_cm", "All cardiomyocytes", ranked),
        (2, "top_1pct_outliers", "Top 1% outliers", top),
    ]
    for group_order, group_key, group_label, frame in groups:
        total = len(frame)
        counts = frame["disease"].value_counts()
        bottom = 0.0
        for disease_order, disease in enumerate(DISEASE_ORDER, start=1):
            n = int(counts.get(disease, 0))
            percent = 100.0 * n / total
            top_percent = bottom + percent
            rows.append(
                {
                    "figure": "Figure 4",
                    "panel": "A",
                    "record_type": "disease_composition",
                    "group_order": group_order,
                    "group_key": group_key,
                    "group_label": group_label,
                    "group_total": total,
                    "disease_order": disease_order,
                    "disease": disease,
                    "disease_n": n,
                    "percent": percent,
                    "bar_bottom_percent": bottom,
                    "bar_top_percent": top_percent,
                    "color": DISEASE_COLORS[disease],
                }
            )
            bottom = top_percent

    all_hcm = int((ranked["disease"] == "HCM").sum())
    top_hcm = int((top["disease"] == "HCM").sum())
    all_nonhcm = len(ranked) - all_hcm
    top_nonhcm = len(top) - top_hcm
    _, p_value = fisher_exact(
        [[top_hcm, top_nonhcm], [all_hcm - top_hcm, all_nonhcm - top_nonhcm]],
        alternative="greater",
    )
    fold_enrichment = (top_hcm / len(top)) / (all_hcm / len(ranked))
    hcm_percent = 100.0 * top_hcm / len(top)
    rows.append(
        {
            "figure": "Figure 4",
            "panel": "A",
            "record_type": "panel_a_summary",
            "disease": "HCM",
            "disease_n": top_hcm,
            "percent": hcm_percent,
            "fold_enrichment": fold_enrichment,
            "fisher_greater_p": p_value,
            "summary_label": f"HCM: {fold_enrichment:.2f}-fold, p = {p_label(p_value)}",
        }
    )
    return rows


def build_panel_b_rows(coefficients: pd.DataFrame, summary: pd.Series) -> list[dict[str, object]]:
    coef = coefficients.sort_values("rank_abs_coefficient").head(TOP_N_COMPONENTS).copy()
    if "coefficient_energy_fraction" not in coef.columns:
        energy = coef["coefficient"].astype(float).pow(2)
        coef["coefficient_energy_fraction"] = energy / energy.sum()

    rows: list[dict[str, object]] = []
    for _, row in coef.iterrows():
        component_1based = int(row["component_1based"])
        label = component_label(component_1based, str(row.get("suggested_component_label", "")))
        fraction = float(row["coefficient_energy_fraction"])
        coefficient = float(row["coefficient"])
        rows.append(
            {
                "figure": "Figure 4",
                "panel": "B",
                "record_type": "component_contribution",
                "color": COMPONENT_COLOR,
                "component_rank": int(row["rank_abs_coefficient"]),
                "component_1based": component_1based,
                "component": f"C{component_1based:02d}",
                "component_label": label,
                "display_label": f"C{component_1based:02d}  {label}",
                "coefficient_energy_fraction": fraction,
                "coefficient_energy_percent": 100.0 * fraction,
                "coefficient": coefficient,
                "coefficient_sign": "positive" if coefficient > 0 else "negative",
                "name_x": 10.55 if component_1based == 11 else 14.2,
                "percent_label_outside": True,
                "selected_C": float(summary["C"]),
                "selected_l1_ratio": float(summary["l1_ratio"]),
                "cv_mean_auroc": float(summary["mean_val_roc_auc"]),
                "cv_mean_average_precision": float(summary["mean_val_average_precision"]),
                "cv_mean_f1_at_prevalence": float(summary["mean_val_f1_at_prevalence"]),
                "final_top5_energy_fraction": float(summary["final_top5_energy_fraction"]),
            }
        )
    return rows


def build_plotting_table(ranked: pd.DataFrame, coefficients: pd.DataFrame, summary: pd.Series) -> pd.DataFrame:
    rows = build_panel_a_rows(ranked) + build_panel_b_rows(coefficients, summary)
    complete_rows = []
    for row in rows:
        complete_row = {column: "" for column in PLOTTING_COLUMNS}
        complete_row.update(row)
        complete_rows.append(complete_row)
    return pd.DataFrame(complete_rows, columns=PLOTTING_COLUMNS)


def split_plotting_table(plot_data: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series, pd.DataFrame]:
    required_columns = {
        "panel",
        "record_type",
        "group_order",
        "group_label",
        "group_total",
        "disease_order",
        "disease",
        "disease_n",
        "percent",
        "bar_bottom_percent",
        "color",
        "summary_label",
        "component_rank",
        "component_1based",
        "component",
        "component_label",
        "display_label",
        "coefficient_energy_percent",
        "name_x",
    }
    missing = required_columns.difference(plot_data.columns)
    if missing:
        raise ValueError(f"Input table is missing required columns: {sorted(missing)}")

    panel_a = plot_data[plot_data["record_type"].eq("disease_composition")].copy()
    panel_a_summary = plot_data[plot_data["record_type"].eq("panel_a_summary")].iloc[0]
    panel_b = plot_data[plot_data["record_type"].eq("component_contribution")].copy()

    if len(panel_a) != 6:
        raise ValueError(f"Expected 6 disease-composition rows, found {len(panel_a)}")
    if len(panel_b) != 5:
        raise ValueError(f"Expected 5 squared-coefficient-fraction rows, found {len(panel_b)}")

    panel_a["group_order"] = panel_a["group_order"].astype(int)
    panel_a["disease_order"] = panel_a["disease_order"].astype(int)
    panel_a["group_total"] = panel_a["group_total"].astype(int)
    panel_a["percent"] = panel_a["percent"].astype(float)
    panel_a["bar_bottom_percent"] = panel_a["bar_bottom_percent"].astype(float)
    panel_b["component_rank"] = panel_b["component_rank"].astype(int)
    panel_b["component_1based"] = panel_b["component_1based"].astype(int)
    panel_b["coefficient_energy_percent"] = panel_b["coefficient_energy_percent"].astype(float)
    panel_b["name_x"] = panel_b["name_x"].astype(float)

    panel_a.sort_values(["group_order", "disease_order"], inplace=True)
    panel_b.sort_values("component_rank", inplace=True)
    return panel_a, panel_a_summary, panel_b


def plot_notebook_style_figure(panel_a: pd.DataFrame, panel_b: pd.DataFrame) -> plt.Figure:
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 2.0,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )

    fig = plt.figure(figsize=(7.08, 3.00), dpi=300)
    gs = fig.add_gridspec(
        1,
        2,
        width_ratios=[0.92, 2.48],
        left=0.07,
        right=0.99,
        bottom=0.23,
        top=0.84,
        wspace=0.30,
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])

    group_labels = panel_a[["group_order", "group_label", "group_total"]].drop_duplicates().sort_values("group_order")
    for xpos, (_, group_row) in enumerate(group_labels.iterrows()):
        group_df = panel_a[panel_a["group_order"].eq(group_row["group_order"])]
        for _, disease_row in group_df.iterrows():
            height = float(disease_row["percent"])
            bottom = float(disease_row["bar_bottom_percent"])
            ax_a.bar(
                xpos,
                height,
                bottom=bottom,
                width=0.58,
                color=str(disease_row["color"]),
                edgecolor="none",
                linewidth=0,
            )
            if height >= 6:
                label_linespacing = 0.74 if height < 15 else 0.92
                ax_a.text(
                    xpos,
                    bottom + height / 2,
                    f'{disease_row["disease"]}\n{height:.1f}%',
                    ha="center",
                    va="center",
                    color="white",
                    fontsize=8.0,
                    fontweight="bold",
                    linespacing=label_linespacing,
                )
        raw_group_label = str(group_row["group_label"])
        if raw_group_label == "All cardiomyocytes":
            group_title = "All\ncardiomyocytes"
        elif raw_group_label == "Top 1% outliers":
            group_title = "Top 1%\noutliers"
        else:
            group_title = raw_group_label
        ax_a.text(
            xpos,
            -4.0,
            f'{group_title}\n(n={int(group_row["group_total"]):,})',
            ha="center",
            va="top",
            fontsize=8.0,
        )

    ax_a.set_xlim(-0.37, 1.37)
    ax_a.set_ylim(0, 100)
    ax_a.set_xticks([])
    ax_a.set_yticks([0, 20, 40, 60, 80, 100])
    ax_a.tick_params(axis="y", labelsize=8.0, length=3, width=2.0)
    ax_a.set_ylabel("Disease composition (%)", fontsize=9.0)
    ax_a.grid(axis="y", color=GRID_COLOR, linewidth=2.0)
    ax_a.set_axisbelow(True)

    plot_b = panel_b.iloc[::-1].copy()
    y_positions = list(range(len(plot_b)))
    ax_b.barh(
        y_positions,
        plot_b["coefficient_energy_percent"],
        color=COMPONENT_COLOR,
        edgecolor=EDGE_COLOR,
        linewidth=2.0,
        height=0.70,
    )
    ax_b.set_yticks([])

    for ypos, row in zip(y_positions, plot_b.itertuples(index=False)):
        value = float(row.coefficient_energy_percent)
        ax_b.text(
            value + 0.75,
            ypos,
            f"{value:.1f}%",
            va="center",
            ha="left",
            fontsize=8.5,
            color=PERCENT_COLOR,
            fontweight="bold",
        )
        if int(row.component_1based) == 11:
            ax_b.text(
                float(row.name_x),
                ypos,
                row.display_label,
                va="center",
                ha="left",
                fontsize=9.0,
                color="white",
                fontweight="bold",
            )
        else:
            ax_b.text(
                float(row.name_x),
                ypos,
                row.display_label,
                va="center",
                ha="left",
                fontsize=9.2,
                color="#202020",
            )

    ax_b.set_xlabel("Squared-coefficient fraction (%)", fontsize=9.5)
    ax_b.set_xlim(0, 66)
    ax_b.set_xticks([0, 10, 20, 30, 40, 50, 60])
    ax_b.tick_params(axis="x", labelsize=8.0, length=3, width=2.0)
    ax_b.grid(axis="x", color=GRID_COLOR, linewidth=2.0)
    ax_b.set_axisbelow(True)
    for ax in [ax_a, ax_b]:
        for spine in ax.spines.values():
            spine.set_linewidth(2.0)
    fig.text(0.018, 0.885, "(A)", fontsize=12, fontweight="bold")
    fig.text(0.35, 0.885, "(B)", fontsize=12, fontweight="bold")
    return fig


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ranked-tsv",
        type=Path,
        default=GLOBAL_DIR / "global_mahalanobis_ranked.tsv",
        help="Step10 all-cell Mahalanobis ranked table.",
    )
    parser.add_argument(
        "--coefficients-tsv",
        type=Path,
        default=ENET_DIR / "enet_saga_selected_final_coefficients.tsv",
        help="Step10 selected final elastic-net coefficient table.",
    )
    parser.add_argument(
        "--model-summary-tsv",
        type=Path,
        default=ENET_DIR / "enet_saga_selected_model_summary.tsv",
        help="Step10 selected elastic-net model summary.",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=ROOT / "figure",
        help="Directory for Figure_4.jpg and fig_hcm_outliers_hcm_subset_components.jpg.",
    )
    parser.add_argument(
        "--plotting-data-out",
        type=Path,
        default=ROOT / "figure_plotting" / "data" / "figure4_hcm_outliers_hcm_subset_components_from_step10.tsv",
        help="Derived notebook-schema plotting TSV written from Step10 outputs.",
    )
    parser.add_argument("--dpi", type=int, default=300)
    parser.add_argument("--jpeg-quality", type=int, default=95)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    ranked_tsv = repo_path(args.ranked_tsv)
    coefficients_tsv = repo_path(args.coefficients_tsv)
    model_summary_tsv = repo_path(args.model_summary_tsv)
    outdir = repo_path(args.outdir)
    plotting_data_out = repo_path(args.plotting_data_out)

    require_file(ranked_tsv, "Step10 Mahalanobis ranked table")
    require_file(coefficients_tsv, "Step10 selected elastic-net coefficients")
    require_file(model_summary_tsv, "Step10 selected elastic-net model summary")

    ranked = pd.read_csv(ranked_tsv, sep="\t")
    coefficients = pd.read_csv(coefficients_tsv, sep="\t")
    summary = pd.read_csv(model_summary_tsv, sep="\t").iloc[0]

    plot_data = build_plotting_table(ranked, coefficients, summary)
    plotting_data_out.parent.mkdir(parents=True, exist_ok=True)
    plot_data.to_csv(plotting_data_out, sep="\t", index=False)

    panel_a, panel_a_summary, panel_b = split_plotting_table(plot_data)
    fig = plot_notebook_style_figure(panel_a, panel_b)

    outdir.mkdir(parents=True, exist_ok=True)
    output_jpeg = outdir / "Figure_4.jpg"
    legacy_output_jpeg = outdir / "fig_hcm_outliers_hcm_subset_components.jpg"
    save_rgb_jpeg(fig, output_jpeg, dpi=args.dpi, quality=args.jpeg_quality)
    save_rgb_jpeg(fig, legacy_output_jpeg, dpi=args.dpi, quality=args.jpeg_quality)
    plt.close(fig)

    print(f"Derived plotting table: {display_path(plotting_data_out)}")
    print(f"Saved {display_path(output_jpeg)}")
    print(f"Saved {display_path(legacy_output_jpeg)}")
    print(str(panel_a[["group_label", "disease", "disease_n", "percent"]].to_string(index=False)))
    print(str(panel_b[["component", "component_label", "coefficient_energy_percent", "name_x"]].to_string(index=False)))
    print(str(panel_a_summary["summary_label"]))


if __name__ == "__main__":
    main()
