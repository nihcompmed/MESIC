#!/usr/bin/env python3
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont


def find_repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in [here.parent, *here.parents]:
        if (parent / "pipeline").is_dir() and (parent / "results").is_dir():
            return parent
    raise RuntimeError(f"Could not find repository root from {here}")


ROOT = find_repo_root()
RESULT_DIR = ROOT / "results" / "step07_gene_class_prediction"
PREDICTIONS = RESULT_DIR / "predictions.tsv.gz"
METADATA = RESULT_DIR / "metadata.json"
LABEL_COUNTS = RESULT_DIR / "label_counts.tsv"

FIG_DIR = ROOT / "results" / "step15_manuscript_figures" / "figures"
OUT_TSV = FIG_DIR / "fig_gene_type_xgb_confusion_matrices_m_vs_p_row_percent.tsv"
OUT_PNG = FIG_DIR / "fig_gene_type_xgb_confusion_matrices_semantic_vs_sparse_gene_embeddings.png"
OUT_TIFF = FIG_DIR / "fig_gene_type_xgb_confusion_matrices_semantic_vs_sparse_gene_embeddings.tiff"

DPI = 300
WIDTH_IN = 7.08
HEIGHT_IN = 4.35
W = int(round(WIDTH_IN * DPI))
H = int(round(HEIGHT_IN * DPI))

PLOT_NAMES = {
    "protein_coding": "Protein coding",
    "miRNA": "miRNA",
    "snoRNA": "snoRNA",
    "lncRNA": "lncRNA",
    "unprocessed_pseudogene": "Unproc. ps.",
    "transcribed_unprocessed_pseudogene": "Tr. unproc. ps.",
    "IG_V_gene": "IG V gene",
    "TR_J_gene": "TR J gene",
    "TR_V_gene": "TR V gene",
    "snRNA": "snRNA",
    "processed_pseudogene": "Proc. ps.",
    "rRNA": "rRNA",
    "unitary_pseudogene": "Unitary ps.",
}


def font(size_pt: float, bold: bool = False) -> ImageFont.FreeTypeFont:
    size_px = int(round(size_pt * DPI / 72.0))
    paths: list[str] = []
    if bold:
        paths.extend(
            [
                "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
                "/Library/Fonts/Arial Bold.ttf",
                "/System/Library/Fonts/Supplemental/Helvetica Bold.ttf",
            ]
        )
    paths.extend(
        [
            "/System/Library/Fonts/Supplemental/Arial.ttf",
            "/Library/Fonts/Arial.ttf",
            "/System/Library/Fonts/Helvetica.ttc",
        ]
    )
    for path in paths:
        if Path(path).exists():
            return ImageFont.truetype(path, size=size_px)
    return ImageFont.load_default()


FONT_PANEL = font(10, bold=True)
FONT_AXIS = font(8.5)
FONT_TICK = font(8)
FONT_CELL = font(8)
FONT_CBAR = font(8)


def text_bbox(draw: ImageDraw.ImageDraw, text: str, fnt: ImageFont.ImageFont) -> tuple[int, int, int, int]:
    return draw.multiline_textbbox((0, 0), text, font=fnt, spacing=3)


def text_size(draw: ImageDraw.ImageDraw, text: str, fnt: ImageFont.ImageFont) -> tuple[int, int]:
    b = text_bbox(draw, text, fnt)
    return b[2] - b[0], b[3] - b[1]


def centered(
    draw: ImageDraw.ImageDraw,
    x: float,
    y: float,
    text: str,
    fnt: ImageFont.ImageFont,
    fill: str | tuple[int, int, int] = "black",
) -> None:
    tw, th = text_size(draw, text, fnt)
    draw.multiline_text((x - tw / 2, y - th / 2), text, font=fnt, fill=fill, spacing=3, align="center")


def rotated_text(img: Image.Image, x: int, y: int, text: str, fnt: ImageFont.ImageFont, angle: int) -> None:
    scratch = Image.new("RGBA", (360, 110), (255, 255, 255, 0))
    d = ImageDraw.Draw(scratch)
    d.multiline_text((4, 4), text, font=fnt, fill=(0, 0, 0, 255), spacing=3, align="center")
    bbox = scratch.getbbox()
    if bbox is None:
        return
    scratch = scratch.crop(bbox)
    rot = scratch.rotate(angle, expand=True, resample=Image.Resampling.BICUBIC)
    img.alpha_composite(rot, (x - rot.width // 2, y))


def blue(value: float) -> tuple[int, int, int]:
    stops = [
        (0.0, (247, 251, 255)),
        (15.0, (222, 235, 247)),
        (35.0, (158, 202, 225)),
        (55.0, (66, 146, 198)),
        (75.0, (8, 81, 156)),
        (100.0, (8, 48, 107)),
    ]
    value = max(0.0, min(100.0, float(value)))
    for (x0, c0), (x1, c1) in zip(stops[:-1], stops[1:]):
        if x0 <= value <= x1:
            t = (value - x0) / (x1 - x0)
            return tuple(int(round(c0[k] + t * (c1[k] - c0[k]))) for k in range(3))
    return stops[-1][1]


def load_inputs() -> tuple[pd.DataFrame, list[str], dict[str, int]]:
    for path in [PREDICTIONS, METADATA, LABEL_COUNTS]:
        if not path.exists():
            raise SystemExit(f"Missing required input: {path}")

    with METADATA.open() as f:
        metadata = json.load(f)
    counts = pd.read_csv(LABEL_COUNTS, sep="\t")
    counts = counts[counts["gene_type"].isin(metadata["classes"])].copy()
    order = counts["gene_type"].tolist()
    order.extend(label for label in metadata["classes"] if label not in set(order))

    missing_names = [label for label in order if label not in PLOT_NAMES]
    if missing_names:
        raise SystemExit(f"Missing plot labels for classes: {missing_names}")

    label_counts = dict(zip(counts["gene_type"], counts["n_genes"].astype(int)))
    preds = pd.read_csv(PREDICTIONS, sep="\t")
    preds = preds[preds["classifier"].eq("XGB")].copy()
    if preds.empty:
        raise SystemExit(f"No XGB predictions found in {PREDICTIONS}")
    return preds, order, label_counts


def confusion_row_percent(frame: pd.DataFrame, labels: list[str]) -> np.ndarray:
    idx = {label: i for i, label in enumerate(labels)}
    mat = np.zeros((len(labels), len(labels)), dtype=float)
    for true_label, pred_label in zip(frame["true_label"], frame["pred_label"]):
        if true_label in idx and pred_label in idx:
            mat[idx[true_label], idx[pred_label]] += 1
    row_sums = mat.sum(axis=1, keepdims=True)
    return np.divide(mat, row_sums, out=np.zeros_like(mat), where=row_sums != 0) * 100.0


def write_row_percent_tsv(matrices: dict[str, np.ndarray], labels: list[str]) -> None:
    rows = []
    for feature, mat in matrices.items():
        for i, true_label in enumerate(labels):
            for j, pred_label in enumerate(labels):
                rows.append(
                    {
                        "feature": feature,
                        "true_label": true_label,
                        "pred_label": pred_label,
                        "row_percent": mat[i, j],
                    }
                )
    pd.DataFrame(rows).to_csv(OUT_TSV, sep="\t", index=False)


def draw_matrix(
    img: Image.Image,
    draw: ImageDraw.ImageDraw,
    mat: np.ndarray,
    labels: list[str],
    label_counts: dict[str, int],
    x0: int,
    y0: int,
    cell: int,
    panel: str,
    show_y: bool,
) -> None:
    n = len(labels)
    mw = n * cell
    mh = n * cell
    draw.text((x0 - 44, y0 - 45), panel, font=FONT_PANEL, fill="black")

    for i in range(n):
        for j in range(n):
            v = mat[i, j]
            x = x0 + j * cell
            y = y0 + i * cell
            draw.rectangle([x, y, x + cell, y + cell], fill=blue(v), outline=(255, 255, 255), width=1)
            label = "0" if v < 0.5 else f"{int(round(v))}"
            fill = "white" if v >= 55 else "black"
            centered(draw, x + cell / 2, y + cell / 2, label, FONT_CELL, fill=fill)

    draw.rectangle([x0, y0, x0 + mw, y0 + mh], outline=(210, 220, 230), width=1)

    for j, label in enumerate(labels):
        rotated_text(img, x0 + j * cell + cell // 2, y0 + mh + 5, PLOT_NAMES[label], FONT_TICK, 90)

    if show_y:
        max_w = 0
        for i, label in enumerate(labels):
            yc = y0 + i * cell + cell // 2
            name = f"{PLOT_NAMES[label]} (n={label_counts[label]:,})"
            tw, th = text_size(draw, name, FONT_TICK)
            max_w = max(max_w, tw)
            draw.text((x0 - 10 - tw, yc - th / 2), name, font=FONT_TICK, fill="black")

        scratch = Image.new("RGBA", (260, 70), (255, 255, 255, 0))
        d = ImageDraw.Draw(scratch)
        centered(d, 130, 35, "True gene type", FONT_AXIS)
        rot = scratch.rotate(90, expand=True, resample=Image.Resampling.BICUBIC)
        img.alpha_composite(rot, (x0 - max_w - 82, y0 + mh // 2 - rot.height // 2))

    centered(draw, x0 + mw / 2, y0 + mh + 295, "Predicted gene type", FONT_AXIS)


def draw_colorbar(draw: ImageDraw.ImageDraw, x0: int, y0: int, height: int) -> None:
    width = 22
    for k in range(height):
        value = 100.0 * (1.0 - k / max(1, height - 1))
        draw.line([(x0, y0 + k), (x0 + width, y0 + k)], fill=blue(value), width=1)
    draw.rectangle([x0, y0, x0 + width, y0 + height], outline=(80, 80, 80), width=1)
    for value in [0, 25, 50, 75, 100]:
        y = y0 + height - int(height * value / 100.0)
        draw.line([(x0 + width, y), (x0 + width + 5, y)], fill="black", width=1)
        draw.text((x0 + width + 8, y - 11), str(value), font=FONT_CBAR, fill="black")
    centered(draw, x0 + width / 2 + 18, y0 - 55, "Percent\nof true class", FONT_CBAR)


def main() -> None:
    preds, labels, label_counts = load_inputs()
    matrices = {
        feature: confusion_row_percent(preds[preds["feature"].eq(feature)], labels)
        for feature in ["M", "P"]
    }
    write_row_percent_tsv(matrices, labels)

    img = Image.new("RGBA", (W, H), "white")
    draw = ImageDraw.Draw(img)

    cell = 50
    y0 = 125
    x0_a = 430
    x0_b = 1135

    draw_matrix(
        img,
        draw,
        matrices["M"],
        labels,
        label_counts,
        x0_a,
        y0,
        cell,
        "A",
        show_y=True,
    )
    draw_matrix(
        img,
        draw,
        matrices["P"],
        labels,
        label_counts,
        x0_b,
        y0,
        cell,
        "B",
        show_y=False,
    )
    draw_colorbar(draw, 1930, y0, len(labels) * cell)

    rgb = img.convert("RGB")
    rgb.save(OUT_PNG, dpi=(DPI, DPI))
    rgb.save(OUT_TIFF, dpi=(DPI, DPI), compression="tiff_lzw")
    print(OUT_TSV)
    print(OUT_PNG)
    print(OUT_TIFF)


if __name__ == "__main__":
    main()
