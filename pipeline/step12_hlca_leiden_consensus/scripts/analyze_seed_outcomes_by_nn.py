#!/usr/bin/env python3
"""Summarize Step12a Leiden seed outcomes across graph sizes.

Inputs:
    ``LEIDEN_CATALOG_TSV`` from Step12b, with one row per completed Leiden
    partition metadata JSON.

Outputs:
    Tracked compact tables under ``SEED_OUTCOME_TABLE_DIR`` plus optional
    diagnostic figures under ``SEED_OUTCOME_FIGURE_DIR``. The run summary JSON
    records the catalog dimensions and generated paths.

Role:
    This is a generating/collection script. It does not rerun Leiden; it
    reduces the Step12a sweep catalog into seed-stability summaries.
"""

from __future__ import annotations

import json
import os
import platform
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path.cwd() / ".mplconfig"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch


COUNT_COLORS = {
    1: "#D9D9D9",
    2: "#BDBDBD",
    3: "#9E9E9E",
    4: "#7F7F7F",
    5: "#3B6FA8",
    6: "#D96C21",
    7: "#8DA0CB",
    8: "#66C2A5",
    9: "#A6D854",
    10: "#FFD92F",
    11: "#E78AC3",
    12: "#A6761D",
    13: "#E6AB02",
    14: "#666666",
    15: "#80CDC1",
    16: "#DFC27D",
    17: "#A6611A",
    18: "#018571",
    19: "#9970AB",
    20: "#5E3C99",
}


def fmt_res(value: float) -> str:
    return f"{value:g}"


def require_columns(df: pd.DataFrame, cols: set[str], path: Path) -> None:
    missing = cols.difference(df.columns)
    if missing:
        raise SystemExit(f"{path} missing required columns: {sorted(missing)}")


def load_catalog(path: Path) -> pd.DataFrame:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit(f"Missing/empty Leiden catalog: {path}")
    df = pd.read_csv(path, sep="\t")
    require_columns(
        df,
        {"run_id", "n_neighbors", "resolution", "seed", "n_clusters", "max_cluster_fraction", "fit_seconds"},
        path,
    )
    return df


def summarize(catalog: pd.DataFrame, table_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    table_dir.mkdir(parents=True, exist_ok=True)
    dist = (
        catalog.groupby(["n_neighbors", "resolution", "n_clusters"], as_index=False)
        .agg(n_seeds=("seed", "count"))
        .sort_values(["n_neighbors", "resolution", "n_clusters"])
    )
    per_setting = (
        catalog.groupby(["n_neighbors", "resolution"], as_index=False)
        .agg(
            n_runs=("run_id", "count"),
            n_clusters_min=("n_clusters", "min"),
            n_clusters_median=("n_clusters", "median"),
            n_clusters_max=("n_clusters", "max"),
            n_unique_n_clusters=("n_clusters", "nunique"),
            max_cluster_fraction_median=("max_cluster_fraction", "median"),
            max_cluster_fraction_max=("max_cluster_fraction", "max"),
            fit_seconds_median=("fit_seconds", "median"),
        )
    )
    dist = dist.merge(
        per_setting[["n_neighbors", "resolution", "n_runs"]],
        on=["n_neighbors", "resolution"],
        how="left",
    )
    dist["seed_fraction"] = dist["n_seeds"] / dist["n_runs"]
    dist.to_csv(table_dir / "leiden_cluster_count_distribution_by_nn_resolution.tsv", sep="\t", index=False)

    mode_sort = dist.sort_values(
        ["n_neighbors", "resolution", "n_seeds", "n_clusters"],
        ascending=[True, True, False, True],
    )
    modal = mode_sort.groupby(["n_neighbors", "resolution"], as_index=False).head(1).copy()
    modal = modal.rename(
        columns={
            "n_clusters": "modal_n_clusters",
            "n_seeds": "modal_n_seeds",
            "seed_fraction": "modal_seed_fraction",
        }
    )
    modal = modal.merge(per_setting.drop(columns=["n_runs"]), on=["n_neighbors", "resolution"], how="left")
    modal["collapsed_by_modal_k_le_2"] = modal["modal_n_clusters"] <= 2
    modal["dominant_cluster_fraction_ge_0p90"] = modal["max_cluster_fraction_median"] >= 0.90
    modal["noncollapsed_candidate"] = ~(
        modal["collapsed_by_modal_k_le_2"] | modal["dominant_cluster_fraction_ge_0p90"]
    )
    modal.to_csv(table_dir / "leiden_modal_cluster_count_by_nn_resolution.tsv", sep="\t", index=False)

    candidates = (
        modal.groupby(["n_neighbors", "modal_n_clusters"], as_index=False)
        .agg(
            best_modal_n_seeds=("modal_n_seeds", "max"),
            best_modal_seed_fraction=("modal_seed_fraction", "max"),
            n_resolutions_where_modal=("resolution", "count"),
            min_resolution_where_modal=("resolution", "min"),
            max_resolution_where_modal=("resolution", "max"),
            any_noncollapsed_candidate=("noncollapsed_candidate", "any"),
            median_max_cluster_fraction=("max_cluster_fraction_median", "median"),
        )
        .rename(columns={"modal_n_clusters": "n_clusters"})
    )
    best_resolutions = []
    for row in candidates.itertuples(index=False):
        sub = modal[
            (modal["n_neighbors"] == row.n_neighbors)
            & (modal["modal_n_clusters"] == row.n_clusters)
            & (modal["modal_n_seeds"] == row.best_modal_n_seeds)
        ]
        best_resolutions.append(",".join(fmt_res(float(x)) for x in sub["resolution"].tolist()))
    candidates["best_resolution_for_modal_support"] = best_resolutions
    candidates = candidates.sort_values(
        [
            "n_neighbors",
            "any_noncollapsed_candidate",
            "best_modal_seed_fraction",
            "n_resolutions_where_modal",
            "n_clusters",
        ],
        ascending=[True, False, False, False, True],
    )
    candidates["rank_within_nn"] = candidates.groupby("n_neighbors").cumcount() + 1
    candidates.to_csv(table_dir / "leiden_cluster_count_stability_candidates_by_nn.tsv", sep="\t", index=False)

    recurrent = modal[
        (modal["noncollapsed_candidate"])
        & (modal["modal_n_seeds"] > 900)
    ].copy()
    recurrent = recurrent.sort_values(["n_neighbors", "resolution"]).reset_index(drop=True)
    recurrent["setting_id"] = recurrent.apply(
        lambda row: (
            f"nn{int(row['n_neighbors'])}_k{int(row['modal_n_clusters'])}_"
            f"r{fmt_res(float(row['resolution'])).replace('.', 'p')}_all"
        ),
        axis=1,
    )
    recurrent = recurrent[
        [
            "setting_id",
            "n_neighbors",
            "resolution",
            "modal_n_clusters",
            "modal_n_seeds",
            "modal_seed_fraction",
            "n_clusters_min",
            "n_clusters_max",
            "max_cluster_fraction_median",
            "noncollapsed_candidate",
        ]
    ]
    recurrent.to_csv(table_dir / "leiden_recurrent_candidate_settings.tsv", sep="\t", index=False)
    return dist, modal, candidates, recurrent


def plot_panel_a(dist: pd.DataFrame, modal: pd.DataFrame, fig_dir: Path) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    nns = sorted(dist["n_neighbors"].unique())
    resolutions = sorted(dist["resolution"].unique())
    all_k = sorted(dist["n_clusters"].unique())
    x = np.arange(len(resolutions))

    fig, axes = plt.subplots(2, 3, figsize=(17.5, 8.8), dpi=220, sharey=True)
    axes_flat = axes.ravel()
    for ax, nn in zip(axes_flat, nns):
        sub = dist[dist["n_neighbors"] == nn]
        pivot = (
            sub.pivot_table(
                index="resolution",
                columns="n_clusters",
                values="n_seeds",
                aggfunc="sum",
                fill_value=0,
            )
            .reindex(resolutions)
            .fillna(0)
        )
        bottoms = np.zeros(len(resolutions), dtype=float)
        for k in all_k:
            values = pivot[k].to_numpy(dtype=float) if k in pivot.columns else np.zeros(len(resolutions), dtype=float)
            if values.max() == 0:
                continue
            ax.bar(
                x,
                values,
                bottom=bottoms,
                width=0.82,
                color=COUNT_COLORS.get(int(k), "#CCCCCC"),
                edgecolor="white",
                linewidth=0.25,
            )
            bottoms += values

        candidates = modal[(modal["n_neighbors"] == nn) & (modal["noncollapsed_candidate"])].copy()
        if not candidates.empty:
            best = candidates.sort_values(
                ["modal_seed_fraction", "modal_n_seeds", "resolution"],
                ascending=[False, False, True],
            ).iloc[0]
            best_resolution = float(best["resolution"])
            if best_resolution in resolutions:
                idx = resolutions.index(best_resolution)
                ax.axvline(idx, color="#111827", linewidth=0.8, linestyle=(0, (2, 2)), alpha=0.75)
                ax.text(
                    idx,
                    1015,
                    f"k={int(best['modal_n_clusters'])}\n{int(best['modal_n_seeds'])}",
                    ha="center",
                    va="bottom",
                    fontsize=8.5,
                    color="#111827",
                    linespacing=0.9,
                )

        ax.set_title(f"nn={int(nn)}", loc="left", fontsize=12, fontweight="bold", pad=6)
        ax.set_xlim(-0.7, len(resolutions) - 0.3)
        ax.set_ylim(0, 1120)
        ax.set_xticks(x)
        ax.set_xticklabels([fmt_res(float(r)) for r in resolutions], rotation=90, fontsize=7.5)
        ax.set_yticks([0, 500, 1000])
        ax.grid(axis="y", color="#E5E7EB", linewidth=0.6)
        ax.grid(axis="x", visible=False)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("#9CA3AF")
        ax.spines["bottom"].set_color("#9CA3AF")
        ax.tick_params(color="#9CA3AF", labelcolor="#111827", width=0.8)

    for ax in axes[:, 0]:
        ax.set_ylabel("Seeds")
    for ax in axes[-1, :]:
        ax.set_xlabel("Leiden resolution")
    for ax in axes_flat[len(nns) :]:
        ax.axis("off")

    handles = [Patch(facecolor=COUNT_COLORS.get(int(k), "#CCCCCC"), edgecolor="none", label=str(int(k))) for k in all_k]
    fig.legend(
        handles=handles,
        title="# clusters",
        loc="center left",
        bbox_to_anchor=(0.995, 0.5),
        frameon=False,
        fontsize=8,
        title_fontsize=9,
    )
    fig.suptitle("Leiden seed outcomes by graph n_neighbors", x=0.06, ha="left", fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 0.965, 0.965])
    fig.savefig(fig_dir / "leiden_seed_outcomes_by_nn_panelA.png", bbox_inches="tight", pad_inches=0.08)
    fig.savefig(fig_dir / "leiden_seed_outcomes_by_nn_panelA.pdf", bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)


def main() -> None:
    catalog_path = Path(os.environ["LEIDEN_CATALOG_TSV"])
    table_dir = Path(os.environ["TABLE_DIR"])
    fig_dir = Path(os.environ["FIGURE_DIR"])
    outdir = Path(os.environ["OUTDIR"])
    outdir.mkdir(parents=True, exist_ok=True)

    catalog = load_catalog(catalog_path)
    dist, modal, candidates, recurrent = summarize(catalog, table_dir)
    plot_panel_a(dist, modal, fig_dir)

    top = candidates[candidates["any_noncollapsed_candidate"]].copy()
    top = top.sort_values(["n_neighbors", "rank_within_nn"])
    summary = {
        "input_catalog": str(catalog_path),
        "n_runs": int(len(catalog)),
        "n_neighbors_values": [int(x) for x in sorted(catalog["n_neighbors"].unique())],
        "resolution_values": [float(x) for x in sorted(catalog["resolution"].unique())],
        "outputs": {
            "tables": str(table_dir),
            "figures": str(fig_dir),
            "panelA_png": str(fig_dir / "leiden_seed_outcomes_by_nn_panelA.png"),
            "recurrent_candidate_settings": str(table_dir / "leiden_recurrent_candidate_settings.tsv"),
        },
        "hostname": platform.node(),
    }
    (outdir / "run_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    print(f"wrote {outdir}")
    print()
    print("Top non-collapsed modal cluster-count candidates by nn:")
    print(
        top.groupby("n_neighbors", as_index=False)
        .head(4)[
            [
                "n_neighbors",
                "rank_within_nn",
                "n_clusters",
                "best_modal_n_seeds",
                "best_modal_seed_fraction",
                "n_resolutions_where_modal",
                "best_resolution_for_modal_support",
            ]
        ]
        .to_string(index=False)
    )
    print()
    print("Recurrent non-collapsed settings with modal support >900 seeds:")
    print(
        recurrent[
            [
                "setting_id",
                "n_neighbors",
                "resolution",
                "modal_n_clusters",
                "modal_n_seeds",
            ]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
