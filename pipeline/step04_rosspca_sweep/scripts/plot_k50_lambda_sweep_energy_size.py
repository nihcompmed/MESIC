#!/usr/bin/env python3
"""Plot the Step04 k=50 sparse-projection model-selection figure as Figure S1.

The script is intentionally plotting-only. It reads the Step04 summary table
produced by `collect_ross_sweep.py` and does not recompute any Step04 fits.
Its only required input is
`results/step04_rosspca_sweep/summary/combined_model_selection_points.tsv`;
its outputs are `Figure_S1.png`, `Figure_S1.jpg`, `Figure_S1.tif`, and
`Figure_S1.pdf` under the selected output directory.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import os
import tempfile
from pathlib import Path


if "MPLCONFIGDIR" not in os.environ:
    mpl_config_dir = Path(tempfile.gettempdir()) / "mesic_mplconfig"
    mpl_config_dir.mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(mpl_config_dir)

import matplotlib as mpl

mpl.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from PIL import Image


MM_TO_INCH = 1.0 / 25.4

LAMBDA_VALUES = [0.01, 0.1, 0.5, 1.0]
LAMBDA_COLORS = {
    0.01: "#332288",
    0.1: "#117733",
    0.5: "#DDCC77",
    1.0: "#CC6677",
}

# These are the historical model-selection window limits documented for Step04.
SELECTION_X_MIN = 14.5
SELECTION_X_MAX = 27.5
SELECTION_Y_MIN = 0.013
SELECTION_Y_MAX = 0.056

# Display limits are slightly tighter than the selection window to avoid the
# avoidable empty margin in the old canvas export.
DISPLAY_X_MIN = 14.55
DISPLAY_X_MAX = 27.05
DISPLAY_Y_MIN = 0.0135
DISPLAY_Y_MAX = 0.0560


def repository_root() -> Path:
    return Path(__file__).resolve().parents[3]


def parse_args() -> argparse.Namespace:
    root = repository_root()
    default_input = (
        root
        / "results"
        / "step04_rosspca_sweep"
        / "summary"
        / "combined_model_selection_points.tsv"
    )
    default_output_dir = (
        root / "results" / "step04_rosspca_sweep" / "figures"
    )

    parser = argparse.ArgumentParser(
        description=(
            "Plot median fixed-point PR core size versus median retained "
            "squared-coordinate fraction for the Step04 k=50 sweep."
        )
    )
    parser.add_argument(
        "--selection-points",
        type=Path,
        default=default_input,
        help="Step04 combined_model_selection_points.tsv file.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=default_output_dir,
        help="Directory where figure files will be written.",
    )
    parser.add_argument(
        "--basename",
        default="Figure_S1",
        help="Output filename stem.",
    )
    parser.add_argument(
        "--formats",
        default="png,jpg,tif,pdf",
        help="Comma-separated output formats: png,jpg,tif,pdf.",
    )
    parser.add_argument(
        "--selected-fit-tag",
        default="auto_upper_left",
        help=(
            "Selected fit tag to ring in red. Use auto_upper_left to apply the "
            "documented Step04 rule, or none to suppress the selected marker."
        ),
    )
    return parser.parse_args()


def load_k50_points(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Missing Step04 model-selection table: {path}")

    df = pd.read_csv(path, sep="\t")
    required = {
        "fit_tag",
        "model_type",
        "k",
        "lambda_score",
        "init",
        "seed",
        "median_core_size",
        "median_energy_retained",
    }
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"{path} is missing required columns: {sorted(missing)}")

    df = df.copy()
    df["k"] = pd.to_numeric(df["k"], errors="raise")
    df = df.loc[df["k"] == 50].copy()
    df["lambda_score_num"] = pd.to_numeric(df["lambda_score"], errors="coerce")
    df["seed_num"] = pd.to_numeric(df["seed"], errors="coerce")
    df["median_core_size"] = pd.to_numeric(
        df["median_core_size"], errors="raise"
    )
    df["median_energy_retained"] = pd.to_numeric(
        df["median_energy_retained"], errors="raise"
    )
    if df.empty:
        raise ValueError(f"{path} contains no k=50 model-selection points")
    return df


def select_point(df: pd.DataFrame, selected_fit_tag: str) -> pd.Series | None:
    selected_fit_tag = selected_fit_tag.strip()
    if selected_fit_tag.lower() == "none":
        return None

    if selected_fit_tag == "auto_upper_left":
        eligible = df.loc[
            (df["model_type"] == "rosspca")
            & (df["init"] == "random_normalized")
        ].copy()
        if eligible.empty:
            raise ValueError("No random-initialized Step04 points are available")

        x_norm = (
            (eligible["median_core_size"] - SELECTION_X_MIN)
            / (SELECTION_X_MAX - SELECTION_X_MIN)
        )
        y_gap_norm = (
            (SELECTION_Y_MAX - eligible["median_energy_retained"])
            / (SELECTION_Y_MAX - SELECTION_Y_MIN)
        )
        eligible["upper_left_distance"] = np.sqrt(x_norm**2 + y_gap_norm**2)
        return eligible.sort_values(
            ["upper_left_distance", "fit_tag"], kind="mergesort"
        ).iloc[0]

    matches = df.loc[df["fit_tag"] == selected_fit_tag]
    if matches.empty:
        raise ValueError(f"Selected fit tag was not found: {selected_fit_tag}")
    if len(matches) > 1:
        raise ValueError(f"Selected fit tag is not unique: {selected_fit_tag}")
    return matches.iloc[0]


def configure_matplotlib() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.linewidth": 2.0,
            "xtick.major.width": 2.0,
            "ytick.major.width": 2.0,
            "xtick.major.size": 5.0,
            "ytick.major.size": 5.0,
            "xtick.direction": "out",
            "ytick.direction": "out",
        }
    )


def jittered_x(values: pd.Series, lambda_score: float) -> np.ndarray:
    seed = int(round(lambda_score * 1000.0)) + 1701
    rng = np.random.default_rng(seed)
    return values.to_numpy(dtype=float) + rng.normal(0.0, 0.055, size=len(values))


def draw_plot(df: pd.DataFrame, selected: pd.Series | None) -> plt.Figure:
    configure_matplotlib()

    fig = plt.figure(figsize=(180 * MM_TO_INCH, 116 * MM_TO_INCH), dpi=300)
    grid = fig.add_gridspec(
        nrows=1,
        ncols=2,
        width_ratios=[4.7, 1.15],
        left=0.125,
        right=0.985,
        bottom=0.17,
        top=0.965,
        wspace=0.08,
    )
    ax = fig.add_subplot(grid[0, 0])
    legend_ax = fig.add_subplot(grid[0, 1])
    legend_ax.axis("off")

    ax.set_axisbelow(True)
    ax.grid(True, color="#f1f1f1", linewidth=2.0)

    random_rows = df.loc[
        (df["model_type"] == "rosspca") & (df["init"] == "random_normalized")
    ]
    for lambda_score in LAMBDA_VALUES:
        subset = random_rows.loc[
            np.isclose(random_rows["lambda_score_num"], lambda_score)
        ]
        if subset.empty:
            continue
        ax.scatter(
            jittered_x(subset["median_core_size"], lambda_score),
            subset["median_energy_retained"],
            s=34,
            c=LAMBDA_COLORS[lambda_score],
            alpha=0.36,
            edgecolors="none",
            zorder=2,
        )

    pca_init_rows = df.loc[
        (df["model_type"] == "rosspca") & (df["init"] == "pca")
    ]
    for _, row in pca_init_rows.iterrows():
        color = LAMBDA_COLORS[float(row["lambda_score_num"])]
        ax.scatter(
            row["median_core_size"],
            row["median_energy_retained"],
            marker="s",
            s=110,
            facecolors="white",
            edgecolors=color,
            linewidths=2.2,
            zorder=4,
        )

    dense_pca_rows = df.loc[df["model_type"] == "ordinary_pca"]
    if not dense_pca_rows.empty:
        ax.scatter(
            dense_pca_rows["median_core_size"],
            dense_pca_rows["median_energy_retained"],
            marker="D",
            s=105,
            facecolors="white",
            edgecolors="#111111",
            linewidths=2.2,
            zorder=4,
        )

    if selected is not None:
        ax.scatter(
            selected["median_core_size"],
            selected["median_energy_retained"],
            marker="o",
            s=310,
            facecolors="none",
            edgecolors="#D62728",
            linewidths=2.4,
            zorder=5,
        )

    ax.set_xlim(DISPLAY_X_MIN, DISPLAY_X_MAX)
    ax.set_ylim(DISPLAY_Y_MIN, DISPLAY_Y_MAX)
    ax.set_xticks([15, 17, 19, 21, 23, 25, 27])
    ax.set_yticks(np.arange(0.015, 0.056, 0.005))
    ax.tick_params(axis="both", labelsize=10.5, pad=4)
    ax.set_xlabel("Median fixed-point PR core size (genes)", fontsize=12, labelpad=7)
    ax.set_ylabel(
        "Median retained squared-coordinate fraction", fontsize=12, labelpad=8
    )

    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_linewidth(2.0)
    ax.spines["bottom"].set_linewidth(2.0)

    lambda_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="None",
            markerfacecolor=LAMBDA_COLORS[value],
            markeredgecolor=LAMBDA_COLORS[value],
            markersize=7.5,
            label=f"{value:g}",
        )
        for value in LAMBDA_VALUES
    ]
    lambda_legend = legend_ax.legend(
        handles=lambda_handles,
        title=r"$\lambda_{\mathrm{score}}$",
        loc="upper left",
        bbox_to_anchor=(0.0, 0.96),
        frameon=False,
        fontsize=10.2,
        title_fontsize=11.0,
        borderaxespad=0.0,
        handlelength=1.0,
        handletextpad=0.55,
        labelspacing=0.55,
    )
    legend_ax.add_artist(lambda_legend)

    type_handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="None",
            markerfacecolor="#bdbdbd",
            markeredgecolor="#bdbdbd",
            markersize=7.5,
            label="random init",
        ),
        Line2D(
            [0],
            [0],
            marker="s",
            linestyle="None",
            markerfacecolor="white",
            markeredgecolor="#666666",
            markeredgewidth=2.0,
            markersize=8.0,
            label="PCA init",
        ),
        Line2D(
            [0],
            [0],
            marker="D",
            linestyle="None",
            markerfacecolor="white",
            markeredgecolor="#111111",
            markeredgewidth=2.0,
            markersize=7.8,
            label="dense PCA",
        ),
        Line2D(
            [0],
            [0],
            marker="o",
            linestyle="None",
            markerfacecolor="white",
            markeredgecolor="#D62728",
            markeredgewidth=2.0,
            markersize=8.2,
            label="selected",
        ),
    ]
    legend_ax.legend(
        handles=type_handles,
        title="Point type",
        loc="upper left",
        bbox_to_anchor=(0.0, 0.47),
        frameon=False,
        fontsize=10.2,
        title_fontsize=11.0,
        borderaxespad=0.0,
        handlelength=1.0,
        handletextpad=0.55,
        labelspacing=0.65,
    )

    return fig


def save_rgb_rasters(
    fig: plt.Figure, output_dir: Path, basename: str, formats: list[str]
) -> list[Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    raster_formats = [fmt for fmt in formats if fmt in {"png", "jpg", "jpeg", "tif", "tiff"}]
    if not raster_formats:
        return written

    tmp_png = output_dir / f"{basename}.__tmp_render.png"
    fig.savefig(tmp_png, dpi=300, facecolor="white")
    image = Image.open(tmp_png).convert("RGB")
    for fmt in raster_formats:
        suffix = ".jpg" if fmt == "jpeg" else f".{fmt}"
        out_path = output_dir / f"{basename}{suffix}"
        if fmt in {"jpg", "jpeg"}:
            image.save(out_path, dpi=(300, 300), quality=95, optimize=True)
        elif fmt in {"tif", "tiff"}:
            image.save(out_path, dpi=(300, 300), compression="tiff_lzw")
        elif fmt == "png":
            image.save(out_path, dpi=(300, 300), optimize=True)
        written.append(out_path)
    tmp_png.unlink()
    return written


def save_outputs(
    fig: plt.Figure, output_dir: Path, basename: str, formats: list[str]
) -> list[Path]:
    written: list[Path] = []
    if "pdf" in formats:
        output_dir.mkdir(parents=True, exist_ok=True)
        pdf_path = output_dir / f"{basename}.pdf"
        fig.savefig(
            pdf_path,
            facecolor="white",
            metadata={
                "Title": "Step04 k=50 sparse-projection model-selection figure",
                "Author": "MESIC",
                "Subject": "Step04 sparse-projection model-selection figure",
                "Keywords": "MESIC Step04 sparse projection model selection",
                "Creator": "plot_k50_lambda_sweep_energy_size.py",
                "CreationDate": datetime(2026, 8, 30, tzinfo=timezone.utc),
                "ModDate": datetime(2026, 8, 30, tzinfo=timezone.utc),
            },
        )
        written.append(pdf_path)
    written.extend(save_rgb_rasters(fig, output_dir, basename, formats))
    return written


def main() -> None:
    args = parse_args()
    formats = [
        fmt.strip().lower().lstrip(".")
        for fmt in args.formats.split(",")
        if fmt.strip()
    ]
    allowed_formats = {"png", "jpg", "jpeg", "tif", "tiff", "pdf"}
    unknown_formats = sorted(set(formats) - allowed_formats)
    if unknown_formats:
        raise ValueError(f"Unsupported output formats: {unknown_formats}")

    df = load_k50_points(args.selection_points)
    selected = select_point(df, args.selected_fit_tag)
    fig = draw_plot(df, selected)
    written = save_outputs(fig, args.output_dir, args.basename, formats)
    plt.close(fig)

    print(f"Read {len(df)} k=50 model-selection points from {args.selection_points}")
    random_count = int(
        (
            (df["model_type"] == "rosspca")
            & (df["init"] == "random_normalized")
        ).sum()
    )
    pca_init_count = int(
        ((df["model_type"] == "rosspca") & (df["init"] == "pca")).sum()
    )
    dense_count = int((df["model_type"] == "ordinary_pca").sum())
    print(f"Random-init points: {random_count}")
    print(f"PCA-init points: {pca_init_count}")
    print(f"Dense PCA points: {dense_count}")
    if selected is not None:
        print(
            "Selected marker: "
            f"{selected['fit_tag']} "
            f"x={selected['median_core_size']:.3f} "
            f"y={selected['median_energy_retained']:.6f}"
        )
    else:
        print("Selected marker: none")
    for path in written:
        print(f"Wrote {path}")


if __name__ == "__main__":
    main()
