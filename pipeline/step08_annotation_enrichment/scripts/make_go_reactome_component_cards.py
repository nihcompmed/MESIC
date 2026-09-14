#!/usr/bin/env python3
"""Render optional Step08 component annotation cards from generated TSV tables.

Inputs are Step08 tabular outputs in `results/step08_annotation_enrichment/` by
default: `component_label_summary.tsv`, `component_theme_summary.tsv`, and
`unresolved_component_diagnostics.tsv`. The script writes publication-style card
figures under `results/step08_annotation_enrichment/figures/`.

This is a display helper only. It does not change enrichment statistics,
component labels, or gene-theme assignments.
"""

from __future__ import annotations

import csv
import os
import re
from collections import defaultdict
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[3]
INPUT_DIR = Path(os.environ.get("COMPONENT_THEME_INPUT_DIR", ROOT / "results" / "step08_annotation_enrichment"))
FIGDIR = Path(os.environ.get("COMPONENT_CARD_FIGDIR", INPUT_DIR / "figures"))
FIGDIR.mkdir(parents=True, exist_ok=True)
CARD_TITLE = os.environ.get("COMPONENT_CARD_TITLE", "GO/Reactome themes for fixed-point PR component cores")
CARD_SUBTITLE = os.environ.get(
    "COMPONENT_CARD_SUBTITLE",
    "Green headers indicate retained enriched themes; red headers indicate unresolved components.",
)
CARD_FILE_PREFIX = os.environ.get("COMPONENT_CARD_FILE_PREFIX", "fig_go_reactome_component_theme_cards")
CARD_LAYOUT = os.environ.get("COMPONENT_CARD_LAYOUT", "two_page")
NO_ELLIPSIS = os.environ.get("COMPONENT_CARD_NO_ELLIPSIS", "0") == "1"
SHOW_PAGE_TITLE = os.environ.get("COMPONENT_CARD_SHOW_PAGE_TITLE", "1") != "0"
TITLE_START_SIZE = int(os.environ.get("COMPONENT_CARD_TITLE_START_SIZE", "50"))
TITLE_MIN_SIZE = int(os.environ.get("COMPONENT_CARD_TITLE_MIN_SIZE", "30"))
CODE_PREFIX = os.environ.get("COMPONENT_CARD_CODE_PREFIX", "C")
SHORT_LABELS_TSV = os.environ.get("COMPONENT_CARD_SHORT_LABELS_TSV", "")
WRITE_CARD_TABLE = os.environ.get("COMPONENT_CARD_WRITE_TABLE", "1") != "0"

LABEL_SUMMARY = INPUT_DIR / "component_label_summary.tsv"
THEME_SUMMARY = INPUT_DIR / "component_theme_summary.tsv"
UNRESOLVED_DIAGNOSTICS = INPUT_DIR / "unresolved_component_diagnostics.tsv"

FONT_DIR = os.environ.get("COMPONENT_CARD_FONT_DIR", "")


def find_font_path(bold: bool) -> Path | None:
    env_name = "COMPONENT_CARD_BOLD_FONT" if bold else "COMPONENT_CARD_REGULAR_FONT"
    env_path = os.environ.get(env_name)
    if env_path and Path(env_path).exists():
        return Path(env_path)

    file_names = (
        ["LiberationSans-Bold.ttf", "Arial Bold.ttf", "DejaVuSans-Bold.ttf"]
        if bold
        else ["LiberationSans-Regular.ttf", "Arial.ttf", "DejaVuSans.ttf"]
    )
    search_dirs = [
        Path(FONT_DIR) if FONT_DIR else None,
        Path("/Library/Fonts"),
        Path("/System/Library/Fonts/Supplemental"),
        Path("/usr/share/fonts/truetype/liberation2"),
        Path("/usr/share/fonts/truetype/liberation"),
        Path("/usr/share/fonts/truetype/dejavu"),
    ]
    for directory in [x for x in search_dirs if x is not None]:
        for name in file_names:
            path = directory / name
            if path.exists():
                return path
    return None


FONT_REGULAR = find_font_path(bold=False)
FONT_BOLD = find_font_path(bold=True)

W = int(os.environ.get("COMPONENT_CARD_WIDTH", "3520"))
H = int(os.environ.get("COMPONENT_CARD_HEIGHT", "2420"))
MARGIN_X = 72
TITLE_Y = 42
GRID_TOP = int(os.environ.get("COMPONENT_CARD_GRID_TOP", "166"))
GRID_BOTTOM = 96
GAP_X = 24
GAP_Y = 28
COLS = int(os.environ.get("COMPONENT_CARD_COLS", "5"))
ROWS = int(os.environ.get("COMPONENT_CARD_ROWS", "5"))
CARD_W = (W - 2 * MARGIN_X - (COLS - 1) * GAP_X) // COLS
CARD_H = (H - GRID_TOP - GRID_BOTTOM - (ROWS - 1) * GAP_Y) // ROWS
HEADER_H = int(os.environ.get("COMPONENT_CARD_HEADER_HEIGHT", "116"))
TITLE_BLOCK_MAX_HEIGHT = int(os.environ.get("COMPONENT_CARD_TITLE_BLOCK_MAX_HEIGHT", str(max(70, HEADER_H - 18))))

STATUS_SUPPORTED = "GO/Reactome/RNAcentral-supported"
STATUS_UNRESOLVED = "Unresolved"

SOURCE_COLORS = {
    "GO_BP": "#2F6FAD",
    "GO_MF": "#7A4FA3",
    "GO_CC": "#24836B",
    "Reactome": "#B05A28",
    "MSigDB_Hallmark": "#7868B7",
    "MSigDB_C2_CP": "#5C7F30",
    "AuxSymbolFamily": "#8A4D24",
    "RNAcentral": "#8A4D24",
}
SOURCE_SHORT = {
    "GO_BP": "GB",
    "GO_MF": "GM",
    "GO_CC": "GC",
    "Reactome": "R",
    "MSigDB_Hallmark": "MH",
    "MSigDB_C2_CP": "M2",
    "AuxSymbolFamily": "AF",
    "RNAcentral": "RC",
}

WHITE = "#FFFFFF"
TEXT = "#1E2933"
MUTED = "#5F6B76"
SUPPORTED_HEADER = "#2E7D52"
UNRESOLVED_HEADER = "#B84A43"
CARD_EDGE = "#D2D7DD"
LIGHT_BLUE = "#EAF3FA"
LIGHT_GRAY = "#F3F5F7"
UNRESOLVED_FILL = "#F1F2F4"


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont:
    path = FONT_BOLD if bold else FONT_REGULAR
    if path is None:
        raise RuntimeError(
            "No TrueType font found. Set COMPONENT_CARD_FONT_DIR or "
            "COMPONENT_CARD_REGULAR_FONT/COMPONENT_CARD_BOLD_FONT."
        )
    return ImageFont.truetype(str(path), size)


FONTS = {
    "title": font(40, True),
    "subtitle": font(40),
    "page": font(40),
    "comp": font(50, True),
    "header_title": font(50, True),
    "header_small": font(50),
    "metric": font(40),
    "unresolved": font(45),
    "badge": font(40, True),
    "theme": font(40, True),
    "theme_small": font(40, True),
    "note": font(40),
    "note_small": font(40),
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        raise FileNotFoundError(path)
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def text_width(draw: ImageDraw.ImageDraw, text: str, fnt: ImageFont.FreeTypeFont) -> int:
    bbox = draw.textbbox((0, 0), text, font=fnt)
    return bbox[2] - bbox[0]


def component_code(comp: int) -> str:
    return f"{CODE_PREFIX}{comp:02d}"


def wrap_by_width(
    draw: ImageDraw.ImageDraw,
    text: str,
    fnt: ImageFont.FreeTypeFont,
    max_width: int,
    max_lines: int,
) -> list[str]:
    text = re.sub(r"\s+", " ", text).strip()
    if not text:
        return []
    words: list[str] = []
    for raw_word in text.split():
        if re.search(r"\w/\w", raw_word):
            parts = raw_word.split("/")
            words.extend([f"{part}/" for part in parts[:-1] if part])
            if parts[-1]:
                words.append(parts[-1])
        else:
            words.append(raw_word)
    lines: list[str] = []
    current = ""
    for word in words:
        sep = "" if current.endswith(("-", "/")) else " "
        trial = word if not current else f"{current}{sep}{word}"
        if text_width(draw, trial, fnt) <= max_width:
            current = trial
            continue
        if current:
            lines.append(current)
        current = word
    if current:
        lines.append(current)
    if len(lines) <= max_lines:
        return lines
    kept = lines[:max_lines]
    if NO_ELLIPSIS:
        return kept
    suffix = "..."
    last = kept[-1]
    while last and text_width(draw, last + suffix, fnt) > max_width:
        last = last[:-1].rstrip()
    kept[-1] = (last or kept[-1][: max(1, len(kept[-1]) // 2)]).rstrip(" .,;:") + suffix
    return kept


def draw_text_lines(
    draw: ImageDraw.ImageDraw,
    xy: tuple[int, int],
    lines: list[str],
    fnt: ImageFont.FreeTypeFont,
    fill: str,
    spacing: int = 2,
) -> int:
    x, y = xy
    line_h = fnt.size + spacing
    for line in lines:
        draw.text((x, y), line, font=fnt, fill=fill)
        y += line_h
    return y


def fit_title_lines(
    draw: ImageDraw.ImageDraw,
    text: str,
    max_width: int,
    max_lines: int = 2,
    start_size: int = 50,
    min_size: int = 34,
) -> tuple[ImageFont.FreeTypeFont, list[str]]:
    max_block_height = TITLE_BLOCK_MAX_HEIGHT
    for size in range(start_size, min_size - 1, -1):
        fnt = font(size, True)
        lines = wrap_by_width(draw, text, fnt, max_width, 999 if NO_ELLIPSIS else max_lines)
        block_height = len(lines) * size + max(0, len(lines) - 1) * -2
        if (
            len(lines) <= max_lines
            and block_height <= max_block_height
            and not any("..." in line for line in lines)
            and all(text_width(draw, line, fnt) <= max_width for line in lines)
        ):
            return fnt, lines
    if NO_ELLIPSIS:
        for size in range(min_size - 1, 17, -1):
            fnt = font(size, True)
            lines = wrap_by_width(draw, text, fnt, max_width, 999)
            block_height = len(lines) * size + max(0, len(lines) - 1) * -2
            if (
                len(lines) <= max_lines
                and block_height <= max_block_height
                and all(text_width(draw, line, fnt) <= max_width for line in lines)
            ):
                return fnt, lines
    fnt = font(min_size, True)
    return fnt, wrap_by_width(draw, text, fnt, max_width, max_lines)


def format_q(value: str) -> str:
    if not value:
        return ""
    x = float(value)
    if x == 0.0:
        return "<1e-300"
    if x < 1e-3:
        return f"{x:.1e}"
    return f"{x:.3f}".rstrip("0").rstrip(".")


def format_fraction(value: str) -> str:
    if not value:
        return "0%"
    pct = 100 * float(value)
    if 0 < pct < 1:
        return "<1%"
    return f"{pct:.0f}%"


def compact_title(label: str) -> str:
    label = label.split(" + ")[0]
    label = label.replace("RNA_FAMILY_SNORA_SNORD_SCARNA", "snoRNA and scaRNA family")
    label = label.replace("RNA_FAMILY_SNORA", "SNORA snoRNA family")
    label = label.replace("RNA_FAMILY_SNORD", "SNORD snoRNA family")
    label = label.replace("RNA_FAMILY_SCARNA", "SCARNA scaRNA family")
    label = label.replace("RNA_FAMILY_MIR_MIRLET", "microRNA family")
    label = label.replace("RNA_FAMILY_RNU_RNVU", "U snRNA family")
    label = label.replace("RNAcentral/HGNC pre miRNA genes", "RNAcentral pre-miRNA genes")
    label = label.replace("miRBase/MirGeneDB pre-miRNA genes", "miRBase/MirGeneDB pre-miRNA genes")
    label = label.replace("snoRNA and scaRNA genes from snoDB/snOPY", "snoRNA and scaRNA genes")
    label = label.replace("GENE_FAMILY_TR_TCR", "T-cell receptor genes")
    label = label.replace("GENE_FAMILY_IG_IMMUNOGLOBULIN", "immunoglobulin genes")
    label = label.replace("GENE_FAMILY_SLC", "solute-carrier genes")
    label = label.replace("GENE_FAMILY_HIST", "histone genes")
    label = label.replace("GENE_FAMILY_ZNF", "zinc-finger genes")
    label = label.replace("GENE_FAMILY_KRT", "keratin genes")
    label = label.replace("GENE_FAMILY_OR", "olfactory receptor genes")
    label = label.replace("GENE_FAMILY_PCDH", "protocadherin genes")
    label = re.sub(r"^(HALLMARK|REACTOME|WP|KEGG|BIOCARTA)_", "", label)
    label = label.replace("_", " ").title() if label.isupper() and "_" in label else label.replace("_", " ")
    replacements = [
        ("DNA-binding transcription repressor activity, RNA polymerase II-specific", "RNAP II transcription repressor"),
        ("DNA-binding transcription activator activity, RNA polymerase II-specific", "RNAP II transcription activator"),
        ("RNA polymerase II transcribes snRNA genes", "snRNA transcription"),
        ("monoatomic cation channel activity", "cation channel activity"),
        ("mitotic cell cycle process", "mitotic cell cycle"),
        ("structural constituent of skin epidermis", "skin epidermis structure"),
        ("structural constituent of chromatin", "chromatin structure"),
        ("Mitochondrial ribosome-associated quality control", "mitochondrial ribosome QC"),
        ("Respiratory electron transport", "respiratory electron transport"),
        ("Regulation of endogenous retroelements by KRAB-ZFP proteins", "KRAB-ZFP retroelement regulation"),
        ("PELO:HBS1L and ABCE1 dissociate a ribosome on a non-stop mRNA", "non-stop mRNA ribosome rescue"),
        ("protein O-linked glycosylation via xylose", "O-linked glycosylation"),
        ("endoplasmic reticulum to Golgi vesicle-mediated transport", "ER-to-Golgi transport"),
        ("negative regulation of double-strand break repair", "DNA break repair regulation"),
        ("phosphate-containing compound metabolic process", "phosphate metabolism"),
        ("detection of chemical stimulus", "chemical stimulus detection"),
        ("carboxylic acid transport", "carboxylic acid transport"),
        ("Peptide ligand-binding receptors", "peptide ligand receptors"),
        ("cullin-RING ubiquitin ligase complex", "cullin-RING ligase complex"),
        ("response to endoplasmic reticulum stress", "ER stress response"),
        ("negative regulation of type I interferon-mediated signaling pathway", "type I IFN signaling regulation"),
        ("phosphatidylinositol-3,4-bisphosphate binding", "PI(3,4)P2 binding"),
        ("1-acylglycerophosphoserine O-acyltransferase activity", "acyltransferase"),
        ("regulation of smooth muscle contraction", "smooth muscle contraction regulation"),
        ("regulation of feeding behavior", "feeding behavior regulation"),
        ("GTPase activator activity", "GTPase activator"),
        ("molecular sensor activity", "molecular sensor"),
        ("ubiquitin protein ligase activity", "ubiquitin ligase"),
        ("hexosyltransferase activity", "hexosyltransferase"),
        ("methyltransferase activity", "methyltransferase"),
        ("peptide catabolic process", "peptide catabolism"),
        ("fatty acid metabolic process", "fatty acid metabolism"),
        ("steroid metabolic process", "steroid metabolism"),
        ("fructose metabolic process", "fructose metabolism"),
        ("macromolecule methylation", "macromolecule methylation"),
        ("intracellular protein transport", "intracellular protein transport"),
        ("mitochondrial protein import pathway", "mitochondrial protein import"),
        ("choline transmembrane transporter activity", "choline transporter"),
        ("structural constituent of skin epidermis", "skin epidermis structure"),
        ("DNA recombination", "DNA recombination"),
        ("regulation of PD-L1(CD274) translation", "PD-L1 translation regulation"),
        ("Regulation of PD-L1(CD274) translation", "PD-L1 translation regulation"),
        ("Regulation of PTEN mRNA translation", "PTEN mRNA translation regulation"),
        ("mitochondrial outer membrane", "mitochondrial outer membrane"),
    ]
    for old, new in replacements:
        label = label.replace(old, new)
    label = label.replace(" activity", "")
    label = label.replace(" process", "")
    label = re.sub(r"\s+", " ", label).strip()
    return label or "Unresolved"


def compact_component_title(label: str) -> str:
    title = compact_title(label)
    title = title.replace("hexosyltransferase", "hexosyl-transferase")
    title = title.replace("methyltransferase", "methyl-transferase")
    title = title.replace("Epigenetic regulation of gene expression", "epigenetic gene regulation")
    title = title.replace("epigenetic regulation of gene expression", "epigenetic gene regulation")
    return title


def load_short_labels() -> dict[int, str]:
    if not SHORT_LABELS_TSV:
        return {}
    labels: dict[int, str] = {}
    for row in read_tsv(Path(SHORT_LABELS_TSV)):
        raw_axis = row.get("axis_1based") or row.get("component_1based") or row.get("axis") or ""
        short_label = (row.get("short_label") or row.get("label") or "").strip()
        if not raw_axis or not short_label:
            continue
        raw_axis = re.sub(r"^[ACac]", "", raw_axis.strip())
        labels[int(raw_axis)] = short_label
    return labels


def load_inputs() -> tuple[dict[int, dict[str, str]], dict[int, list[dict[str, str]]], dict[int, dict[str, str]]]:
    labels = {int(row["component_1based"]): row for row in read_tsv(LABEL_SUMMARY)}
    for comp, short_label in load_short_labels().items():
        if comp in labels:
            labels[comp]["display_short_label"] = short_label
    themes: dict[int, list[dict[str, str]]] = defaultdict(list)
    for row in read_tsv(THEME_SUMMARY):
        themes[int(row["component_1based"])].append(row)
    for comp_rows in themes.values():
        comp_rows.sort(key=lambda row: int(row["theme_rank"]))
    diagnostics = {int(row["component_1based"]): row for row in read_tsv(UNRESOLVED_DIAGNOSTICS)}
    return labels, themes, diagnostics


def rounded(draw: ImageDraw.ImageDraw, box: tuple[int, int, int, int], radius: int, fill: str, outline: str | None = None, width: int = 1) -> None:
    draw.rounded_rectangle(box, radius=radius, fill=fill, outline=outline, width=width)


def badge(draw: ImageDraw.ImageDraw, x: int, y: int, source: str) -> int:
    label = SOURCE_SHORT.get(source, source)
    color = SOURCE_COLORS.get(source, MUTED)
    bfont = FONTS["badge"]
    bw = max(58, text_width(draw, label, bfont) + 22)
    bh = 46
    rounded(draw, (x, y, x + bw, y + bh), 8, color)
    draw.text((x + bw // 2, y + bh // 2), label, font=bfont, fill=WHITE, anchor="mm")
    return bw


def draw_theme(draw: ImageDraw.ImageDraw, x: int, y: int, row: dict[str, str], card_w: int, compact: bool) -> int:
    source = row["theme_source"]
    badge_w = badge(draw, x, y, source)
    theme_font = FONTS["theme_small"] if compact else FONTS["theme"]
    theme_text = f"{compact_title(row['theme_label'])} ({row['theme_gene_count']}g)"
    lines = wrap_by_width(draw, theme_text, theme_font, card_w - badge_w - 58, 2)
    after = draw_text_lines(draw, (x + badge_w + 14, y), lines, theme_font, TEXT, spacing=2)
    return after + 16


def draw_supported_card(draw: ImageDraw.ImageDraw, box: tuple[int, int, int, int], label: dict[str, str], rows: list[dict[str, str]]) -> None:
    x0, y0, x1, y1 = box
    comp = int(label["component_1based"])
    core = int(label["core_gene_count"])
    unresolved = int(label["unresolved_gene_count"])
    title = label.get("display_short_label") or compact_component_title(label["suggested_component_label"])
    if comp == 2 and not label.get("display_short_label"):
        title = "RNAP II transcription"

    draw.rectangle((x0, y0, x1, y0 + HEADER_H), fill=SUPPORTED_HEADER)
    comp_text = component_code(comp)
    core_text = f"{core}"
    header_mid = y0 + HEADER_H // 2 - 1
    draw.text((x0 + 20, header_mid), comp_text, font=FONTS["comp"], fill=WHITE, anchor="lm")
    draw.text((x1 - 20, header_mid), core_text, font=FONTS["header_small"], fill="#E8F3ED", anchor="rm")
    title_x = x0 + 20 + text_width(draw, comp_text, FONTS["comp"]) + 34
    title_right = x1 - 20 - text_width(draw, core_text, FONTS["header_small"]) - 34
    title_max_width = max(140, title_right - title_x)
    if NO_ELLIPSIS:
        title_font, title_lines = fit_title_lines(
            draw,
            title,
            title_max_width,
            max_lines=3,
            start_size=TITLE_START_SIZE,
            min_size=TITLE_MIN_SIZE,
        )
    else:
        title_font, title_lines = fit_title_lines(draw, title, title_max_width)
    line_h = title_font.size
    title_block_h = len(title_lines) * line_h + max(0, len(title_lines) - 1) * -2
    title_y = y0 + max(7, (HEADER_H - title_block_h) // 2 - 2)
    draw_text_lines(draw, (title_x, title_y), title_lines, title_font, WHITE, spacing=-2)

    compact = len(rows) >= 4
    y = y0 + HEADER_H + 28
    max_show = 2
    for row in rows[:max_show]:
        if y > y1 - 118:
            break
        y = draw_theme(draw, x0 + 24, y, row, x1 - x0, compact)
    draw.rectangle((x0 + 18, y1 - 50, x1 - 18, y1 - 12), fill=LIGHT_BLUE)
    draw.text(
        (x0 + 30, y1 - 31),
        f"U {unresolved}",
        font=FONTS["unresolved"],
        fill=MUTED,
        anchor="lm",
    )


def draw_unresolved_card(draw: ImageDraw.ImageDraw, box: tuple[int, int, int, int], label: dict[str, str], diagnostic: dict[str, str]) -> None:
    x0, y0, x1, y1 = box
    comp = int(label["component_1based"])
    core = int(label["core_gene_count"])

    draw.rectangle((x0, y0, x1, y0 + HEADER_H), fill=UNRESOLVED_HEADER)
    header_mid = y0 + HEADER_H // 2 - 1
    draw.text((x0 + 20, header_mid), component_code(comp), font=FONTS["comp"], fill=WHITE, anchor="lm")
    draw.text((x1 - 20, header_mid), f"{core}", font=FONTS["header_small"], fill="#F8EDEC", anchor="rm")
    draw.text((x0 + 142, header_mid), "Unresolved", font=FONTS["header_title"], fill=WHITE, anchor="lm")

    y = y0 + HEADER_H + 32
    n_terms = int(diagnostic["n_terms_with_min_overlap"])
    if n_terms:
        source = diagnostic["best_nominal_source"]
        badge_w = badge(draw, x0 + 30, y, source)
        guess = f"{compact_title(diagnostic['best_nominal_term_name'])} ({diagnostic['best_nominal_overlap_count']}g)"
        lines = wrap_by_width(draw, guess, FONTS["theme"], x1 - x0 - badge_w - 74, 5)
        draw_text_lines(draw, (x0 + 44 + badge_w, y), lines, FONTS["theme"], TEXT, spacing=2)
    else:
        lines = wrap_by_width(draw, "No theme guess", FONTS["theme"], x1 - x0 - 58, 2)
        draw_text_lines(draw, (x0 + 30, y), lines, FONTS["theme"], TEXT, spacing=2)


def draw_card(draw: ImageDraw.ImageDraw, box: tuple[int, int, int, int], label: dict[str, str], rows: list[dict[str, str]], diagnostic: dict[str, str] | None) -> None:
    rounded(draw, box, 16, WHITE, CARD_EDGE, width=2)
    if rows:
        draw_supported_card(draw, box, label, rows)
    else:
        draw_unresolved_card(draw, box, label, diagnostic or {})


def draw_summary_card(
    draw: ImageDraw.ImageDraw,
    box: tuple[int, int, int, int],
    unresolved_components: list[int],
) -> None:
    x0, y0, x1, y1 = box
    rounded(draw, box, 16, WHITE, CARD_EDGE, width=2)
    draw.rectangle((x0, y0, x1, y0 + HEADER_H), fill=LIGHT_GRAY)
    header_mid = y0 + HEADER_H // 2 - 1
    draw.text((x0 + 24, header_mid), "Unresolved", font=FONTS["header_title"], fill=TEXT, anchor="lm")
    draw.text((x1 - 24, header_mid), f"{len(unresolved_components)}", font=FONTS["header_small"], fill=MUTED, anchor="rm")

    codes = [component_code(comp) for comp in unresolved_components]
    lines = wrap_by_width(
        draw,
        " ".join(codes),
        FONTS["theme"],
        x1 - x0 - 48,
        5,
    )
    y = draw_text_lines(draw, (x0 + 24, y0 + HEADER_H + 32), lines, FONTS["theme"], TEXT, spacing=8)
    note = "No retained GO, Reactome, or RNAcentral theme"
    note_lines = wrap_by_width(draw, note, FONTS["note"], x1 - x0 - 48, 3)
    draw_text_lines(draw, (x0 + 24, max(y + 24, y1 - 116)), note_lines, FONTS["note"], MUTED, spacing=4)


def write_card_table(labels: dict[int, dict[str, str]], themes: dict[int, list[dict[str, str]]], diagnostics: dict[int, dict[str, str]]) -> None:
    path = INPUT_DIR / "component_card_display_table.tsv"
    fields = [
        "component_1based",
        "status",
        "core_gene_count",
        "n_supported_themes",
        "suggested_component_label",
        "unresolved_fraction_of_core_genes",
        "displayed_theme_labels",
        "displayed_theme_sources",
        "displayed_theme_q_component_bh",
        "displayed_theme_gene_counts",
        "unresolved_diagnostic_note",
        "best_nominal_term_name",
        "best_nominal_q_component_bh",
    ]
    rows = []
    for comp in range(1, 51):
        label = labels[comp]
        comp_themes = themes.get(comp, [])
        diagnostic = diagnostics.get(comp, {})
        rows.append(
            {
                "component_1based": comp,
                "status": STATUS_SUPPORTED if comp_themes else STATUS_UNRESOLVED,
                "core_gene_count": label["core_gene_count"],
                "n_supported_themes": label["n_supported_themes"],
                "suggested_component_label": label["suggested_component_label"],
                "unresolved_fraction_of_core_genes": label["unresolved_fraction_of_core_genes"],
                "displayed_theme_labels": " | ".join(row["theme_label"] for row in comp_themes[:2]),
                "displayed_theme_sources": " | ".join(row["theme_source"] for row in comp_themes[:2]),
                "displayed_theme_q_component_bh": " | ".join(row["seed_term_q_component_bh"] for row in comp_themes[:2]),
                "displayed_theme_gene_counts": " | ".join(row["theme_gene_count"] for row in comp_themes[:2]),
                "unresolved_diagnostic_note": diagnostic.get("diagnostic_note", ""),
                "best_nominal_term_name": diagnostic.get("best_nominal_term_name", ""),
                "best_nominal_q_component_bh": diagnostic.get("best_nominal_q_component_bh", ""),
            }
        )
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(path)


def make_page(page: int, components: list[int], labels: dict[int, dict[str, str]], themes: dict[int, list[dict[str, str]]], diagnostics: dict[int, dict[str, str]]) -> None:
    image = Image.new("RGB", (W, H), WHITE)
    draw = ImageDraw.Draw(image)
    if SHOW_PAGE_TITLE:
        draw.text((MARGIN_X, TITLE_Y), CARD_TITLE, font=FONTS["title"], fill=TEXT)
        draw.text((MARGIN_X, TITLE_Y + 48), CARD_SUBTITLE, font=FONTS["subtitle"], fill=MUTED)
        draw.text((W - MARGIN_X, TITLE_Y + 4), f"Part {page} of 2", font=FONTS["page"], fill=MUTED, anchor="ra")

    for i, comp in enumerate(components):
        row = i // COLS
        col = i % COLS
        x0 = MARGIN_X + col * (CARD_W + GAP_X)
        y0 = GRID_TOP + row * (CARD_H + GAP_Y)
        box = (x0, y0, x0 + CARD_W, y0 + CARD_H)
        draw_card(draw, box, labels[comp], themes.get(comp, []), diagnostics.get(comp))

    png = FIGDIR / f"{CARD_FILE_PREFIX}_part{page}.png"
    pdf = FIGDIR / f"{CARD_FILE_PREFIX}_part{page}.pdf"
    image.save(png)
    image.save(pdf, "PDF", resolution=220)
    print(png)
    print(pdf)


def make_supported_onepage(labels: dict[int, dict[str, str]], themes: dict[int, list[dict[str, str]]], diagnostics: dict[int, dict[str, str]]) -> None:
    supported = [comp for comp in range(1, 51) if themes.get(comp)]
    unresolved = [comp for comp in range(1, 51) if not themes.get(comp)]
    capacity = ROWS * COLS
    if len(supported) + 1 > capacity:
        raise ValueError(f"Supported components plus summary tile require {len(supported) + 1} slots, but layout has {capacity}")

    image = Image.new("RGB", (W, H), WHITE)
    draw = ImageDraw.Draw(image)
    if SHOW_PAGE_TITLE:
        draw.text((MARGIN_X, TITLE_Y), CARD_TITLE, font=FONTS["title"], fill=TEXT)
        draw.text((MARGIN_X, TITLE_Y + 48), CARD_SUBTITLE, font=FONTS["subtitle"], fill=MUTED)

    slots: list[int | str] = [*supported, "summary"]
    for i, item in enumerate(slots):
        row = i // COLS
        col = i % COLS
        x0 = MARGIN_X + col * (CARD_W + GAP_X)
        y0 = GRID_TOP + row * (CARD_H + GAP_Y)
        box = (x0, y0, x0 + CARD_W, y0 + CARD_H)
        if item == "summary":
            draw_summary_card(draw, box, unresolved)
        else:
            comp = int(item)
            draw_card(draw, box, labels[comp], themes.get(comp, []), diagnostics.get(comp))

    png = FIGDIR / f"{CARD_FILE_PREFIX}.png"
    pdf = FIGDIR / f"{CARD_FILE_PREFIX}.pdf"
    image.save(png)
    image.save(pdf, "PDF", resolution=220)
    print(png)
    print(pdf)


def main() -> None:
    labels, themes, diagnostics = load_inputs()
    missing = sorted(set(range(1, 51)) - set(labels))
    if missing:
        raise ValueError(f"Missing component labels: {missing}")
    if WRITE_CARD_TABLE:
        write_card_table(labels, themes, diagnostics)
    if CARD_LAYOUT == "supported_onepage":
        make_supported_onepage(labels, themes, diagnostics)
    else:
        make_page(1, list(range(1, 26)), labels, themes, diagnostics)
        make_page(2, list(range(26, 51)), labels, themes, diagnostics)


if __name__ == "__main__":
    main()
