#!/usr/bin/env python3
"""Render a legacy Step13/Step15 HLCA elastic-net support panel.

Inputs:
    This display helper reads Step13 multinomial elastic-net coefficients plus
    Step15 figure-support tables for HLCA level-2 count summaries and component
    short labels. It does not fit the Step13 model or choose hyperparameters.

Outputs:
    PNG and PDF panels under ``results/step13_hlca_multiclass_enet/figures``.
    These rendered figures are ignored local products.

Role:
    Plotting helper only. The reviewer-facing Step13 analysis contract is the
    model script and compact model tables. The current Figure 6 notebook input
    under ``figure_plotting/data`` is numerically validated from Step13 primary
    coefficients by ``export_figure6_hlca_enet_weights.py``.
"""

from __future__ import annotations

import os
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/mesic_mpl_cache")
import matplotlib.pyplot as plt
from matplotlib import gridspec


def repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "pyproject.toml").exists() and (parent / "pipeline").is_dir():
            return parent
    return here.parents[3]


ROOT = repo_root()
RESULT_DIR = ROOT / "results/step13_hlca_multiclass_enet"
FIGURE_SUPPORT_DIR = ROOT / "results/step15_manuscript_figures/figure_support"
FIG_DIR = RESULT_DIR / "figures"

SELECTION = "within_0p5pp_sparse"

COUNTS_TSV = FIGURE_SUPPORT_DIR / "nn40_r0p275_consensus95_by_ann_level_2_counts_top9.tsv"
FULL_COUNTS_TSV = FIGURE_SUPPORT_DIR / "nn40_r0p275_consensus95_by_ann_level_2_counts_full.tsv"
COEFFICIENTS_LONG_TSV = RESULT_DIR / f"multiclass_enet_{SELECTION}_component_coefficients_long.tsv"
SHORT_LABELS_TSV = FIGURE_SUPPORT_DIR / "component_short_labels_for_manuscript_figures.tsv"

OUT_STEM = "panelAB_hlca_level2_count_heatmap_and_enet_multinomial_support_shortnames"
OUT_PNG = FIG_DIR / f"{OUT_STEM}.png"
OUT_PDF = FIG_DIR / f"{OUT_STEM}.pdf"
MANUSCRIPT_PNG = FIG_DIR / "fig_hlca_level2_count_heatmap_enet_multinomial_panelAB_shortnames.png"
MANUSCRIPT_PDF = FIG_DIR / "fig_hlca_level2_count_heatmap_enet_multinomial_panelAB_shortnames.pdf"

PANEL_A_NOTITLE_PNG = FIG_DIR / "panelA_hlca_level2_count_heatmap_notitle.png"
PANEL_A_NOTITLE_PDF = FIG_DIR / "panelA_hlca_level2_count_heatmap_notitle.pdf"
PANEL_B_NOTITLE_PNG = FIG_DIR / "panelB_hlca_enet_multinomial_support_shortnames_notitle.png"
PANEL_B_NOTITLE_PDF = FIG_DIR / "panelB_hlca_enet_multinomial_support_shortnames_notitle.pdf"
MANUSCRIPT_PANEL_A_NOTITLE_PNG = FIG_DIR / "fig_hlca_level2_count_heatmap_panelA_notitle.png"
MANUSCRIPT_PANEL_A_NOTITLE_PDF = FIG_DIR / "fig_hlca_level2_count_heatmap_panelA_notitle.pdf"
MANUSCRIPT_PANEL_B_NOTITLE_PNG = FIG_DIR / "fig_hlca_enet_multinomial_beta2_contribution_panelB_shortnames_notitle.png"
MANUSCRIPT_PANEL_B_NOTITLE_PDF = FIG_DIR / "fig_hlca_enet_multinomial_beta2_contribution_panelB_shortnames_notitle.pdf"

CLUSTER_TITLES = {
    "L1": "L1 (Myeloid)",
    "L2": "L2 (Mixed)",
    "L3": "L3 (Epithelial)",
    "L4": "L4 (Lymphoid)",
    "L5": "L5 (Airway epithelium)",
    "L6": "L6 (Myeloid)",
}
STANDALONE_CLUSTER_TITLES = {f"L{i}": f"L{i}" for i in range(1, 7)}

COMPONENT_COLOR = "#4C78A8"


def require_file(path: Path) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit(f"Missing or empty file: {path}")


def cluster_sort_key(label: str) -> tuple[int, int | str]:
    text = str(label)
    if len(text) >= 2 and text[0] in {"C", "L"} and text[1:].isdigit():
        return (0, int(text[1:]))
    return (1, text)


def component_int_from_code(code: object) -> int | None:
    text = str(code).strip()
    if text.startswith("C") and text[1:].isdigit():
        return int(text[1:])
    return None


def load_short_component_labels() -> dict[int, str]:
    require_file(SHORT_LABELS_TSV)
    labels = pd.read_csv(SHORT_LABELS_TSV, sep="\t")
    required = {"component_1based", "short_label"}
    missing = required.difference(labels.columns)
    if missing:
        raise SystemExit(f"Short-label table missing columns {sorted(missing)}: {SHORT_LABELS_TSV}")
    return {
        int(row.component_1based): str(row.short_label).strip()
        for row in labels.itertuples(index=False)
        if str(row.short_label).strip()
    }


def clean_component_label(label: object) -> str:
    text = "" if pd.isna(label) else str(label)
    text = text if text else "unlabeled"
    if text.lower().startswith("unresolved by selected gene-set libraries"):
        return "unresolved"
    return text


def compact_component_label(code: str, label: object, short_labels: dict[int, str], width: int = 30) -> str:
    component = component_int_from_code(code)
    if component in short_labels:
        text = short_labels[component]
    else:
        text = clean_component_label(label)
    return f"{code}\n{textwrap.shorten(text, width=width, placeholder='...')}"


def compute_panel_b_weights() -> pd.DataFrame:
    coeff = pd.read_csv(COEFFICIENTS_LONG_TSV, sep="\t")
    data = coeff[coeff["selection"].eq(SELECTION)].copy()

    data["positive_specific_margin"] = data[
        "positive_margin_vs_nearest_competitor"
    ].clip(lower=0.0)
    data["negative_specific_margin"] = data[
        "negative_margin_vs_nearest_competitor"
    ].clip(lower=0.0)
    data["coefficient_contrast_margin"] = data[
        ["positive_specific_margin", "negative_specific_margin"]
    ].max(axis=1)
    data = data[data["coefficient_contrast_margin"] > 0].copy()
    data["coefficient_contrast_energy"] = data["coefficient_contrast_margin"] ** 2
    data["relative_enet_lr_weight_percent"] = data.groupby("cluster_L")[
        "coefficient_contrast_energy"
    ].transform(lambda x: 100.0 * x / x.sum())
    data = data.sort_values(
        ["cluster_L", "relative_enet_lr_weight_percent"],
        ascending=[True, False],
    )
    data["rank_relative_enet_lr_weight"] = (
        data.groupby("cluster_L").cumcount() + 1
    )
    return data


def format_count(value: int) -> str:
    if value >= 1000:
        return f"{value / 1000:.1f}k"
    return str(value)


def format_weight_percent(value: float) -> str:
    if value >= 1.0:
        return f"{value:.1f}%"
    if value >= 0.01:
        return f"{value:.2f}%"
    return "<0.01%"


def format_column_label(label: str, total: int) -> str:
    wrapped = "\n".join(textwrap.wrap(label, width=13, break_long_words=False))
    return f"{wrapped}\n({total:,})"


def display_leiden_label(label: str) -> str:
    text = str(label)
    if text.startswith("C") and text[1:].isdigit():
        return f"L{text[1:]}"
    return text


def draw_panel_a(ax: plt.Axes, cax: plt.Axes, show_title: bool = True) -> None:
    counts = pd.read_csv(COUNTS_TSV, sep="\t").set_index("leiden_final_label")
    full_counts = pd.read_csv(FULL_COUNTS_TSV, sep="\t").set_index("leiden_final_label")

    counts = counts.loc[[f"C{i}" for i in range(1, 7)]]
    full_counts = full_counts.loc[counts.index]

    values = counts.to_numpy(dtype=float)
    log_values = np.log10(values + 1.0)
    vmax = float(np.max(log_values))

    im = ax.imshow(log_values, cmap="YlGnBu", vmin=0, vmax=vmax, aspect="auto")
    cbar = plt.colorbar(im, cax=cax)
    cbar.set_label(r"$\log_{10}(\mathrm{count} + 1)$", fontsize=28, labelpad=15)
    cbar.ax.tick_params(labelsize=24)

    row_totals = full_counts.sum(axis=1)
    col_totals = full_counts[counts.columns].sum(axis=0)

    ax.set_xticks(np.arange(counts.shape[1]))
    ax.set_xticklabels(
        [format_column_label(col, int(col_totals[col])) for col in counts.columns],
        rotation=45,
        ha="right",
        rotation_mode="anchor",
        fontsize=24,
    )
    ax.set_yticks(np.arange(counts.shape[0]))
    ax.set_yticklabels(
        [f"{display_leiden_label(idx)} ({int(row_totals[idx]):,})" for idx in counts.index],
        fontsize=26,
    )

    ax.set_xlabel("HLCA level-2 label", fontsize=31, labelpad=30)
    ax.set_ylabel("Leiden consensus cluster", fontsize=31, labelpad=18)
    if show_title:
        ax.set_title(
            "MESIC core-filtered Leiden consensus vs HLCA level-2 labels",
            fontsize=34,
            weight="bold",
            pad=18,
        )

    ax.set_xticks(np.arange(-0.5, counts.shape[1], 1), minor=True)
    ax.set_yticks(np.arange(-0.5, counts.shape[0], 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=2.2)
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
                fontsize=25,
                color=color,
                weight=weight,
            )


def draw_panel_b(
    subspec: gridspec.SubplotSpec,
    fig: plt.Figure,
    show_title: bool = True,
    show_panel_label: bool = True,
    top_n: int = 6,
    cluster_titles: dict[str, str] | None = None,
) -> list[plt.Axes]:
    data = compute_panel_b_weights()
    clusters = sorted(data["cluster_L"].unique().tolist(), key=cluster_sort_key)
    short_labels = load_short_component_labels()
    titles = CLUSTER_TITLES if cluster_titles is None else cluster_titles

    header_height = 0.04 if not show_title else 0.20
    row_hspace = 0.44 if not show_title else 0.56
    inner = gridspec.GridSpecFromSubplotSpec(
        3,
        3,
        subplot_spec=subspec,
        height_ratios=[header_height, 1.35, 1.35],
        wspace=0.98,
        hspace=row_hspace,
    )

    header_ax = fig.add_subplot(inner[0, :])
    header_ax.axis("off")
    if show_panel_label:
        header_ax.text(
            -0.13,
            0.95,
            "B",
            transform=header_ax.transAxes,
            ha="left",
            va="top",
            fontsize=42,
            fontweight="bold",
            clip_on=False,
        )
    if show_title:
        header_ax.text(
            0.36,
            0.62,
            "Enet-multinomial LR component weights",
            transform=header_ax.transAxes,
            ha="center",
            va="center",
            fontsize=34,
            fontweight="bold",
        )
    axes: list[plt.Axes] = []
    for idx, cluster in enumerate(clusters):
        ax = fig.add_subplot(inner[1 + idx // 3, idx % 3])
        axes.append(ax)
        sub = data[data["cluster_L"].eq(cluster)].head(top_n).sort_values(
            "relative_enet_lr_weight_percent"
        )
        labels = [
            compact_component_label(code, label, short_labels)
            for code, label in zip(sub["component_code"], sub["suggested_component_label"])
        ]
        colors = [COMPONENT_COLOR for _ in range(len(sub))]
        values = sub["relative_enet_lr_weight_percent"].to_numpy(dtype=float)
        ax.barh(labels, values, color=colors)
        max_value = float(values.max()) if len(values) else 1.0
        x_pad = max(0.45, max_value * 0.025)
        ax.set_xlim(0, max_value * 1.18 + x_pad)
        for ypos, value in enumerate(values):
            ax.text(
                value + x_pad,
                ypos,
                format_weight_percent(float(value)),
                va="center",
                ha="left",
                fontsize=18,
                color="#202020",
            )
        ax.set_title(titles.get(cluster, cluster), fontweight="bold", fontsize=25, pad=8)
        ax.tick_params(axis="both", labelsize=23)
        ax.grid(axis="x", alpha=0.22)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
    return axes


def save_separate_notitle_panels() -> None:
    fig_a = plt.figure(figsize=(24.0, 8.8))
    grid_a = gridspec.GridSpec(
        1,
        2,
        figure=fig_a,
        width_ratios=[43.0, 1.15],
        wspace=0.045,
    )
    ax_a = fig_a.add_subplot(grid_a[0, 0])
    cax = fig_a.add_subplot(grid_a[0, 1])
    draw_panel_a(ax_a, cax, show_title=False)
    fig_a.text(0.012, 0.988, "A", ha="left", va="top", fontsize=42, fontweight="bold")
    for out in [PANEL_A_NOTITLE_PNG, MANUSCRIPT_PANEL_A_NOTITLE_PNG]:
        fig_a.savefig(out, dpi=300, bbox_inches="tight")
    for out in [PANEL_A_NOTITLE_PDF, MANUSCRIPT_PANEL_A_NOTITLE_PDF]:
        fig_a.savefig(out, bbox_inches="tight")
    plt.close(fig_a)

    fig_b = plt.figure(figsize=(24.0, 13.4))
    grid_b = gridspec.GridSpec(
        1,
        1,
        figure=fig_b,
        left=0.10,
        right=0.985,
        top=0.965,
        bottom=0.13,
    )
    draw_panel_b(
        grid_b[0, 0],
        fig_b,
        show_title=False,
        show_panel_label=False,
        top_n=5,
        cluster_titles=STANDALONE_CLUSTER_TITLES,
    )
    fig_b.supxlabel("Class-separation contribution (%)", fontsize=27, y=0.035)
    for out in [PANEL_B_NOTITLE_PNG, MANUSCRIPT_PANEL_B_NOTITLE_PNG]:
        fig_b.savefig(out, dpi=300, bbox_inches="tight")
    for out in [PANEL_B_NOTITLE_PDF, MANUSCRIPT_PANEL_B_NOTITLE_PDF]:
        fig_b.savefig(out, bbox_inches="tight")
    plt.close(fig_b)


def main() -> None:
    for path in [COUNTS_TSV, FULL_COUNTS_TSV, COEFFICIENTS_LONG_TSV, SHORT_LABELS_TSV]:
        require_file(path)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    fig = plt.figure(figsize=(25.2, 36.0))
    outer = gridspec.GridSpec(
        2,
        2,
        figure=fig,
        width_ratios=[43.0, 1.15],
        height_ratios=[0.95, 3.40],
        wspace=0.045,
        hspace=0.34,
    )

    ax_a = fig.add_subplot(outer[0, 0])
    cax = fig.add_subplot(outer[0, 1])
    draw_panel_a(ax_a, cax)
    fig.text(0.012, 0.988, "A", ha="left", va="top", fontsize=42, fontweight="bold")

    draw_panel_b(outer[1, :], fig)
    fig.supxlabel("Class-separation contribution (%)", fontsize=27, y=0.023)

    for out in [OUT_PNG, MANUSCRIPT_PNG]:
        fig.savefig(out, dpi=300, bbox_inches="tight")
    for out in [OUT_PDF, MANUSCRIPT_PDF]:
        fig.savefig(out, bbox_inches="tight")
    plt.close(fig)

    save_separate_notitle_panels()

    print(f"wrote {OUT_PNG}")
    print(f"wrote {OUT_PDF}")
    print(f"wrote {MANUSCRIPT_PNG}")
    print(f"wrote {MANUSCRIPT_PDF}")
    print(f"wrote {PANEL_A_NOTITLE_PNG}")
    print(f"wrote {PANEL_A_NOTITLE_PDF}")
    print(f"wrote {PANEL_B_NOTITLE_PNG}")
    print(f"wrote {PANEL_B_NOTITLE_PDF}")
    print(f"wrote {MANUSCRIPT_PANEL_A_NOTITLE_PNG}")
    print(f"wrote {MANUSCRIPT_PANEL_A_NOTITLE_PDF}")
    print(f"wrote {MANUSCRIPT_PANEL_B_NOTITLE_PNG}")
    print(f"wrote {MANUSCRIPT_PANEL_B_NOTITLE_PDF}")


if __name__ == "__main__":
    main()
