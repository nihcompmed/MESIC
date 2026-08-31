#!/usr/bin/env python3
"""Render the resolved new-P component enrichment card figure.

The plot intentionally omits the in-panel legend. Badge and residual-code
definitions are written to a caption helper file so the manuscript caption
can carry the legend text.
"""

from __future__ import annotations

import json
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd
from PIL import Image, ImageDraw, ImageFont


def find_repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in [here.parent, *here.parents]:
        if (parent / "pipeline").is_dir() and (parent / "results").is_dir():
            return parent
    raise RuntimeError(f"Could not find repository root from {here}")


def repo_path(value: str | Path) -> Path:
    path = Path(value)
    return path if path.is_absolute() else PROJECT_ROOT / path


PROJECT_ROOT = find_repo_root()
ANNOTATION_DIR = PROJECT_ROOT / "results" / "step08_annotation_enrichment"
FIGURE_DIR = PROJECT_ROOT / "results" / "step15_manuscript_figures" / "figures"
FIGURE_SUPPORT_DIR = PROJECT_ROOT / "results" / "step15_manuscript_figures" / "figure_support"

CARD_TABLE = ANNOTATION_DIR / "component_card_display_table.tsv"
THEME_TABLE = ANNOTATION_DIR / "component_theme_summary.tsv"
LEDGER_TABLE = ANNOTATION_DIR / "component_gene_theme_ledger.tsv"
METADATA_JSON = ANNOTATION_DIR / "run_metadata.json"

OUT_PNG = FIGURE_DIR / "fig_go_reactome_rnacentral_newP_resolved_component_cards_7x6.png"
OUT_PDF = FIGURE_DIR / "fig_go_reactome_rnacentral_newP_resolved_component_cards_7x6.pdf"
OUT_AUDIT = FIGURE_DIR / "fig_go_reactome_rnacentral_newP_resolved_component_cards_7x6_card_audit.tsv"
OUT_CAPTION = (
    FIGURE_DIR
    / "fig_go_reactome_rnacentral_newP_resolved_component_cards_7x6_caption_legend.txt"
)
OUT_SHORT_LABELS = (
    FIGURE_SUPPORT_DIR / "component_short_labels_for_manuscript_figures.tsv"
)


N_COLS = 6
N_ROWS = 7
EXPECTED_RESOLVED = 42
EXPORT_DPI = 260
FONT_SIZE_BUMP = 12

CANVAS_W = 4900
CANVAS_H = 4800
MARGIN_X = 70
MARGIN_Y = 46
GAP_X = 22
GAP_Y = 22
CARD_W = (CANVAS_W - 2 * MARGIN_X - (N_COLS - 1) * GAP_X) // N_COLS
CARD_H = (CANVAS_H - 2 * MARGIN_Y - (N_ROWS - 1) * GAP_Y) // N_ROWS
HEADER_H = 210
CARD_RADIUS = 12
PAD_X = 24

MIN_OVERLAP = 2
MIN_TERM_SIZE = 5
MAX_TERM_SIZE = 500
SOURCE_MAX_TERM_SIZE = {"RNAcentral": 2500}

BG = "#F6F8FA"
CARD_BORDER = "#D6DDE2"
HEADER = "#1F8A54"
HEADER_DARK = "#15633E"
TEXT = "#17212B"
MUTED = "#5E6973"
CHIP_FILL = "#E8EDF1"
CHIP_TEXT = "#394650"

SOURCE_STYLE = {
    "GO_BP": ("GB", "#2F78B7"),
    "GO_MF": ("GM", "#7A55A2"),
    "GO_CC": ("GC", "#2D927B"),
    "Reactome": ("R", "#C05F2F"),
    "RNAcentral": ("RC", "#9A5A35"),
}

COMPONENT_SHORT_LABELS = {
    2: "retinal binding",
    3: "innate defense",
    4: "serine protease",
    5: "GTPase activator",
    6: "solute/ion transport",
    7: "snRNA genes",
    8: "fatty acid metabolism",
    9: "hexosyltransferase",
    11: "calcium entry/cation channel",
    13: "lens/antigen",
    14: "centriolar satellite",
    15: "postsynaptic receptor",
    18: "steroid metabolism",
    19: "DNA repair",
    20: "sperm flagellum",
    21: "Ig/TCR",
    22: "kinase/phosphate",
    23: "feeding behavior",
    24: "ubiquitin ligase",
    25: "pre-miRNA",
    26: "snoRNA",
    27: "chemical sensing",
    28: "inositol phosphatase",
    29: "mRNA stress",
    30: "respiratory chain",
    31: "chromatin control",
    34: "transport/translation",
    35: "centriole dynamics",
    36: "methyltransferase",
    37: "PI/pTyr binding",
    38: "choline transporter",
    40: "mitoribosome QC",
    41: "GTPase regulator",
    42: "chromatin/trafficking",
    43: "keratin/GTPase",
    44: "RNA catabolism",
    45: "mitosis/nucleolus",
    46: "RNAP II TFs",
    47: "segmentation TFs",
    48: "O-glycan/tRNA",
    49: "CRL complex",
    50: "epidermis/cilium",
}

FONT_CANDIDATES = [
    (
        Path.home()
        / ".cache"
        / "codex-runtimes"
        / "codex-primary-runtime"
        / "dependencies"
        / "native"
        / "libreoffice-headless"
        / "libreoffice"
        / "LibreOfficeDev.app"
        / "Contents"
        / "Resources"
        / "fonts"
        / "truetype"
        / "LiberationSans-Regular.ttf"
    ),
    Path("/Library/Fonts/Arial.ttf"),
    Path("/System/Library/Fonts/Supplemental/Arial.ttf"),
    Path("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"),
]
FONT_BOLD_CANDIDATES = [
    (
        Path.home()
        / ".cache"
        / "codex-runtimes"
        / "codex-primary-runtime"
        / "dependencies"
        / "native"
        / "libreoffice-headless"
        / "libreoffice"
        / "LibreOfficeDev.app"
        / "Contents"
        / "Resources"
        / "fonts"
        / "truetype"
        / "LiberationSans-Bold.ttf"
    ),
    Path("/Library/Fonts/Arial Bold.ttf"),
    Path("/System/Library/Fonts/Supplemental/Arial Bold.ttf"),
    Path("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"),
]


COMPACT_LABELS = {
    "all-trans retinal binding": "retinal binding",
    "regulation of innate immune response": "innate immune",
    "defense response to Gram-negative bacterium": "Gram-neg defense",
    "serine-type endopeptidase activity": "serine protease",
    "serine-type endopeptidase inhibitor activity": "protease inhibitor",
    "GTPase activator activity": "GTPase activator",
    "carboxylic acid transport": "carboxylate transport",
    "metal ion transmembrane transporter activity": "metal transporter",
    "snRNA genes": "snRNA genes",
    "3'-5' exonuclease activity": "3-5 exonuclease",
    "fatty acid metabolic process": "fatty acid metab.",
    "hexosyltransferase activity": "hexosyltransferase",
    "store-operated calcium entry": "store-op. Ca entry",
    "monoatomic cation channel activity": "cation channel",
    "structural constituent of eye lens": "eye lens structure",
    "peptide antigen binding": "peptide antigen",
    "centriolar satellite": "centriolar satellite",
    "postsynaptic specialization": "postsynaptic spec.",
    "regulation of postsynaptic membrane neurotransmitter receptor levels": "receptor control",
    "steroid metabolic process": "steroid metab.",
    "DNA recombination": "DNA recombination",
    "regulation of double-strand break repair via nonhomologous end joining": "NHEJ repair control",
    "sperm flagellum": "sperm flagellum",
    "immunoglobulin complex": "Ig complex",
    "protein serine/threonine kinase activity": "Ser/Thr kinase",
    "phosphate-containing compound metabolic process": "phosphate metab.",
    "regulation of feeding behavior": "feeding behavior",
    "ubiquitin protein ligase activity": "ubiquitin ligase",
    "pre-miRNA genes": "pre-miRNA genes",
    "snoRNA genes": "snoRNA genes",
    "detection of chemical stimulus": "chemical sensing",
    "inositol phosphate phosphatase activity": "inositol phosphatase",
    "nuclear-transcribed mRNA catabolic process": "mRNA catabolism",
    "response to heat": "heat response",
    "Respiratory electron transport": "respiratory chain",
    "Chromatin organization": "chromatin org.",
    "Epigenetic regulation of gene expression": "epigenetic gene control",
    "intracellular protein transport": "protein transport",
    "translation factor activity, RNA binding": "RNA translation factor",
    "microtubule polymerization or depolymerization": "microtubule dynamics",
    "methyltransferase activity": "methyltransferase",
    "phosphatidylinositol binding": "PI binding",
    "phosphotyrosine residue binding": "pTyr binding",
    "choline transmembrane transporter activity": "choline transporter",
    "Mitochondrial ribosome-associated quality control": "mitoribosome QC",
    "androgen biosynthetic process": "androgen biosynthesis",
    "GTPase regulator activity": "GTPase regulator",
    "structural constituent of chromatin": "chromatin structure",
    "endoplasmic reticulum to Golgi vesicle-mediated transport": "ER-Golgi transport",
    "keratin filament": "keratin filament",
    "RNA catabolic process": "RNA catabolism",
    "mitotic cell cycle process": "mitotic cycle",
    "fibrillar center": "fibrillar center",
    "DNA-binding transcription repressor activity, RNA polymerase II-specific": "RNAP II repressor",
    "DNA-binding transcription activator activity, RNA polymerase II-specific": "RNAP II activator",
    "segmentation": "segmentation",
    "protein O-linked glycosylation via xylose": "O-glycosylation",
    "catalytic activity, acting on a tRNA": "tRNA catalysis",
    "cullin-RING ubiquitin ligase complex": "CRL complex",
    "structural constituent of skin epidermis": "skin epidermis",
    "Anchoring of the basal body to the plasma membrane": "basal body anchoring",
}


def clean_gene(value: object) -> str | None:
    if value is None or pd.isna(value):
        return None
    gene = str(value).strip()
    if not gene:
        return None
    if "|" in gene:
        gene = gene.split("|", 1)[0].strip()
    return gene or None


def find_existing_font(candidates: list[Path]) -> Path | None:
    for path in candidates:
        if path.exists():
            return path
    return None


FONT_REGULAR_PATH = find_existing_font(FONT_CANDIDATES)
FONT_BOLD_PATH = find_existing_font(FONT_BOLD_CANDIDATES) or FONT_REGULAR_PATH


def font(size: int, bold: bool = False) -> ImageFont.ImageFont:
    path = FONT_BOLD_PATH if bold else FONT_REGULAR_PATH
    if path is None:
        return ImageFont.load_default()
    return ImageFont.truetype(str(path), size=size + FONT_SIZE_BUMP)


def text_bbox(draw: ImageDraw.ImageDraw, text: str, fnt: ImageFont.ImageFont) -> tuple[int, int]:
    if not text:
        return 0, 0
    left, top, right, bottom = draw.textbbox((0, 0), text, font=fnt)
    return right - left, bottom - top


def text_width(draw: ImageDraw.ImageDraw, text: str, fnt: ImageFont.ImageFont) -> int:
    return text_bbox(draw, text, fnt)[0]


def normalize_label(label: object) -> str:
    return re.sub(r"\s+", " ", str(label).strip())


def compact_label(label: object) -> str:
    text = normalize_label(label)
    return COMPACT_LABELS.get(text, text)


def split_pipe(value: object) -> list[str]:
    if value is None or pd.isna(value):
        return []
    return [part.strip() for part in str(value).split("|") if part.strip()]


def split_int_pipe(value: object) -> list[int]:
    values = []
    for part in split_pipe(value):
        try:
            values.append(int(float(part)))
        except ValueError:
            values.append(0)
    return values


def wrap_text(
    draw: ImageDraw.ImageDraw,
    text: str,
    fnt: ImageFont.ImageFont,
    max_width: int,
    max_lines: int,
) -> list[str]:
    if max_lines <= 0:
        return []
    words = text.split()
    lines: list[str] = []
    current = ""
    for word_index, word in enumerate(words):
        candidate = word if not current else f"{current} {word}"
        if text_width(draw, candidate, fnt) <= max_width:
            current = candidate
            continue
        if current:
            lines.append(current)
            current = word
        else:
            lines.append(ellipsize(draw, word, fnt, max_width))
            current = ""
        if len(lines) == max_lines:
            if current or word_index < len(words) - 1:
                lines[-1] = ellipsize(draw, lines[-1] + " ...", fnt, max_width)
            return lines
    if current:
        if len(lines) < max_lines:
            lines.append(current)
        else:
            lines[-1] = ellipsize(draw, lines[-1] + " ...", fnt, max_width)
    if not lines:
        lines = [""]
    return lines[:max_lines]


def wrap_text_untruncated(
    draw: ImageDraw.ImageDraw,
    text: str,
    fnt: ImageFont.ImageFont,
    max_width: int,
    max_lines: int,
) -> list[str] | None:
    if max_lines <= 0:
        return None
    words = text.split()
    lines: list[str] = []
    current = ""
    for word in words:
        if text_width(draw, word, fnt) > max_width:
            return None
        candidate = word if not current else f"{current} {word}"
        if text_width(draw, candidate, fnt) <= max_width:
            current = candidate
            continue
        if current:
            lines.append(current)
            if len(lines) == max_lines:
                return None
        current = word
    if current:
        if len(lines) == max_lines:
            return None
        lines.append(current)
    return lines or [""]


def wrap_manual_untruncated(
    draw: ImageDraw.ImageDraw,
    text: str,
    fnt: ImageFont.ImageFont,
    max_width: int,
    max_lines: int,
) -> list[str] | None:
    lines: list[str] = []
    for manual_line in text.split("\n"):
        wrapped = wrap_text_untruncated(
            draw,
            manual_line,
            fnt,
            max_width,
            max_lines - len(lines),
        )
        if wrapped is None:
            return None
        lines.extend(wrapped)
        if len(lines) > max_lines:
            return None
    return lines


def line_height_for_font(fnt: ImageFont.ImageFont, scale: float, minimum: int) -> int:
    if hasattr(fnt, "size"):
        return max(minimum, int(fnt.size * scale))
    return minimum


def fit_multiline_box(
    draw: ImageDraw.ImageDraw,
    text: str,
    max_width: int,
    max_lines: int,
    max_height: int,
    start_size: int,
    min_size: int,
    bold: bool = False,
    line_scale: float = 1.02,
    min_line_height: int = 28,
) -> tuple[ImageFont.ImageFont, list[str], int]:
    for size in range(start_size, min_size - 1, -1):
        fnt = font(size, bold=bold)
        lines = wrap_manual_untruncated(draw, text, fnt, max_width, max_lines)
        if lines is None:
            continue
        line_h = line_height_for_font(fnt, line_scale, min_line_height)
        if len(lines) * line_h <= max_height:
            return fnt, lines, line_h

    fnt = font(min_size, bold=bold)
    lines = []
    for manual_line in text.split("\n"):
        lines.extend(wrap_text(draw, manual_line, fnt, max_width, max_lines - len(lines)))
        if len(lines) >= max_lines:
            break
    line_h = line_height_for_font(fnt, line_scale, min_line_height)
    return fnt, lines[:max_lines], line_h


def fit_multiline(
    draw: ImageDraw.ImageDraw,
    text: str,
    max_width: int,
    max_lines: int,
    start_size: int,
    min_size: int,
    bold: bool = False,
) -> tuple[ImageFont.ImageFont, list[str]]:
    for size in range(start_size, min_size - 1, -2):
        fnt = font(size, bold=bold)
        lines = []
        for manual_line in text.split("\n"):
            lines.extend(wrap_text(draw, manual_line, fnt, max_width, max_lines - len(lines)))
            if len(lines) >= max_lines:
                break
        if len(lines) <= max_lines and all(text_width(draw, line, fnt) <= max_width for line in lines):
            return fnt, lines
    fnt = font(min_size, bold=bold)
    lines = []
    for manual_line in text.split("\n"):
        lines.extend(wrap_text(draw, manual_line, fnt, max_width, max_lines - len(lines)))
        if len(lines) >= max_lines:
            break
    return fnt, lines[:max_lines]


def ellipsize(
    draw: ImageDraw.ImageDraw,
    text: str,
    fnt: ImageFont.ImageFont,
    max_width: int,
) -> str:
    if text_width(draw, text, fnt) <= max_width:
        return text
    ellipsis = "..."
    available = max_width - text_width(draw, ellipsis, fnt)
    if available <= 0:
        return ellipsis
    out = ""
    for char in text:
        if text_width(draw, out + char, fnt) > available:
            break
        out += char
    return out + ellipsis


def fit_one_line(
    draw: ImageDraw.ImageDraw,
    text: str,
    max_width: int,
    start_size: int,
    min_size: int,
    bold: bool = False,
) -> ImageFont.ImageFont:
    for size in range(start_size, min_size - 1, -2):
        fnt = font(size, bold=bold)
        if text_width(draw, text, fnt) <= max_width:
            return fnt
    return font(min_size, bold=bold)


def load_background(path: Path) -> set[str]:
    genes: set[str] = set()
    with path.open() as handle:
        for line in handle:
            gene = clean_gene(line)
            if gene is not None:
                genes.add(gene)
    return genes


def load_gmt(path: Path) -> list[tuple[str, set[str]]]:
    terms = []
    with path.open() as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            term_name = parts[0].strip()
            genes = {gene for gene in (clean_gene(part) for part in parts[2:]) if gene}
            terms.append((term_name, genes))
    return terms


def load_annotation_sets(metadata: dict) -> tuple[set[str], set[str], list[tuple[str, str, set[str]]]]:
    background = load_background(repo_path(metadata["background"]))
    input_gene_set_genes: set[str] = set()
    tested_sets: list[tuple[str, str, set[str]]] = []

    for gmt_spec in metadata["gmt"]:
        source, raw_path = str(gmt_spec).split("=", 1)
        source_max = SOURCE_MAX_TERM_SIZE.get(source, MAX_TERM_SIZE)
        for term_name, genes in load_gmt(repo_path(raw_path)):
            genes_in_background = genes & background
            input_gene_set_genes.update(genes_in_background)
            if MIN_TERM_SIZE <= len(genes_in_background) <= source_max:
                tested_sets.append((source, term_name, genes_in_background))

    tested_gene_set_genes = set().union(*(genes for _, _, genes in tested_sets)) if tested_sets else set()
    return input_gene_set_genes, tested_gene_set_genes, tested_sets


def core_genes_by_component(ledger: pd.DataFrame) -> dict[int, list[str]]:
    gene_column = "gene_symbol" if "gene_symbol" in ledger.columns else "gene"
    core = {}
    for component, sub in ledger.sort_values(["component_1based", "rank"]).groupby("component_1based"):
        genes = []
        seen = set()
        for gene in sub[gene_column]:
            cleaned = clean_gene(gene)
            if cleaned and cleaned not in seen:
                seen.add(cleaned)
                genes.append(cleaned)
        core[int(component)] = genes
    return core


def retained_genes_by_component(ledger: pd.DataFrame) -> dict[int, set[str]]:
    gene_column = "gene_symbol" if "gene_symbol" in ledger.columns else "gene"
    retained = defaultdict(set)
    supported = ledger[ledger["assignment_type"].astype(str).eq("supported")]
    for component, sub in supported.groupby("component_1based"):
        retained[int(component)] = {
            gene
            for gene in (clean_gene(value) for value in sub[gene_column])
            if gene is not None
        }
    return retained


def min_overlap_genes_by_component(
    core_by_component: dict[int, list[str]],
    tested_sets: list[tuple[str, str, set[str]]],
) -> dict[int, set[str]]:
    covered = {}
    for component, genes in core_by_component.items():
        core_set = set(genes)
        component_covered: set[str] = set()
        for _, _, term_genes in tested_sets:
            overlap = core_set & term_genes
            if len(overlap) >= MIN_OVERLAP:
                component_covered.update(overlap)
        covered[component] = component_covered
    return covered


def residual_buckets(
    component: int,
    core_genes: list[str],
    retained_genes: set[str],
    input_gene_set_genes: set[str],
    tested_gene_set_genes: set[str],
    min_overlap_genes: set[str],
) -> dict[str, int]:
    buckets = {"NA": 0, "SZ": 0, "1G": 0, "NS": 0}
    del component
    for gene in core_genes:
        if gene in retained_genes:
            continue
        if gene not in input_gene_set_genes:
            buckets["NA"] += 1
        elif gene not in tested_gene_set_genes:
            buckets["SZ"] += 1
        elif gene not in min_overlap_genes:
            buckets["1G"] += 1
        else:
            buckets["NS"] += 1
    return buckets


def title_for_card(component: int, suggested_label: object) -> str:
    if component in COMPONENT_SHORT_LABELS:
        return COMPONENT_SHORT_LABELS[component].replace("/", "/\n")
    pieces = [compact_label(piece) for piece in normalize_label(suggested_label).split(" + ")]
    pieces = [piece for piece in pieces if piece]
    if len(pieces) >= 2:
        return f"{pieces[0]}/\n{pieces[1]}"
    if pieces:
        return pieces[0]
    return "unlabeled"


def draw_badge(
    draw: ImageDraw.ImageDraw,
    x: int,
    y: int,
    text: str,
    color: str,
    badge_w: int = 59,
    badge_h: int = 42,
) -> int:
    draw.rounded_rectangle((x, y, x + badge_w, y + badge_h), radius=5, fill=color)
    fnt = fit_one_line(draw, text, badge_w - 9, 30, 22, bold=True)
    draw.text(
        (x + badge_w / 2, y + badge_h / 2 + 1),
        text,
        font=fnt,
        fill="white",
        anchor="mm",
    )
    return badge_w


def draw_theme_row(
    draw: ImageDraw.ImageDraw,
    x: int,
    y: int,
    max_width: int,
    max_height: int,
    source: str,
    label: str,
    count: int,
) -> int:
    badge_text, badge_color = SOURCE_STYLE[source]
    badge_w = draw_badge(draw, x, y + 4, badge_text, badge_color)
    label_x = x + badge_w + 14
    label_text = f"{normalize_label(label)} ({count}g)"
    fnt, lines, line_h = fit_multiline_box(
        draw,
        label_text,
        max_width - badge_w - 14,
        max_lines=5,
        max_height=max_height,
        start_size=54,
        min_size=12,
        line_scale=0.99,
        min_line_height=23,
    )
    if any("..." in line for line in lines):
        raise ValueError(f"Theme label did not fit without truncation: {label_text}")
    for i, line in enumerate(lines):
        draw.text((label_x, y + i * line_h), line, font=fnt, fill=TEXT)
    return max(52, len(lines) * line_h)


def fit_more_themes(
    draw: ImageDraw.ImageDraw,
    label: str,
    max_width: int,
    max_height: int = 82,
) -> tuple[ImageFont.ImageFont, list[str], int, int]:
    fnt, lines, line_h = fit_multiline_box(
        draw,
        label,
        max_width,
        max_lines=1,
        max_height=max_height,
        start_size=52,
        min_size=26,
        bold=True,
        line_scale=1.00,
        min_line_height=35,
    )
    if any("..." in line for line in lines):
        raise ValueError(f"More-themes label did not fit without truncation: {label}")
    return fnt, lines, line_h, len(lines) * line_h


def draw_more_themes(draw: ImageDraw.ImageDraw, x: int, y: int, max_width: int, n_more: int) -> int:
    label = f"+{n_more} more retained themes"
    fnt, lines, line_h, height = fit_more_themes(draw, label, max_width)
    for i, line in enumerate(lines):
        draw.text((x, y + i * line_h), line, font=fnt, fill=MUTED)
    return height


def residual_chip_layout(
    draw: ImageDraw.ImageDraw,
    max_width: int,
    buckets: dict[str, int],
    max_lines: int = 2,
) -> tuple[ImageFont.ImageFont, list[tuple[int, int, int, str]], int, int]:
    chips = [f"{name}{count}g" for name, count in buckets.items() if count > 0]
    if not chips:
        return font(1, bold=True), [], 0, 0

    for size in range(54, 24, -1):
        fnt = font(size, bold=True)
        text_heights = [text_bbox(draw, chip, fnt)[1] for chip in chips]
        chip_h = max(52, max(text_heights) + 18)
        chip_gap = max(9, int(chip_h * 0.18))
        line_gap = max(9, int(chip_h * 0.16))
        positions: list[tuple[int, int, int, str]] = []
        cursor_x = 0
        cursor_y = 0
        line_count = 1
        for chip in chips:
            chip_w = text_width(draw, chip, fnt) + 22
            if cursor_x > 0 and cursor_x + chip_w > max_width:
                cursor_x = 0
                cursor_y += chip_h + line_gap
                line_count += 1
            positions.append((cursor_x, cursor_y, chip_w, chip))
            cursor_x += chip_w + chip_gap
        if line_count <= max_lines:
            return fnt, positions, chip_h, cursor_y + chip_h

    fnt = font(24, bold=True)
    chip_h = 50
    positions = []
    cursor_x = 0
    cursor_y = 0
    for chip in chips:
        chip_w = text_width(draw, chip, fnt) + 20
        if cursor_x > 0 and cursor_x + chip_w > max_width:
            cursor_x = 0
            cursor_y += chip_h + 8
        positions.append((cursor_x, cursor_y, chip_w, chip))
        cursor_x += chip_w + 8
    return fnt, positions, chip_h, cursor_y + chip_h


def residual_chip_height(
    draw: ImageDraw.ImageDraw,
    max_width: int,
    buckets: dict[str, int],
) -> int:
    _, _, _, height = residual_chip_layout(draw, max_width, buckets)
    return height


def draw_residual_chips(
    draw: ImageDraw.ImageDraw,
    x: int,
    y: int,
    max_width: int,
    buckets: dict[str, int],
) -> int:
    fnt, positions, chip_h, used_height = residual_chip_layout(draw, max_width, buckets)
    for rel_x, rel_y, chip_w, chip in positions:
        x0 = x + rel_x
        y0 = y + rel_y
        draw.rounded_rectangle(
            (x0, y0, x0 + chip_w, y0 + chip_h),
            radius=6,
            fill=CHIP_FILL,
            outline="#CBD3DA",
            width=1,
        )
        draw.text(
            (x0 + chip_w / 2, y0 + chip_h / 2 + 1),
            chip,
            font=fnt,
            fill=CHIP_TEXT,
            anchor="mm",
        )
    return used_height


def residual_chip_layout_for_font(
    draw: ImageDraw.ImageDraw,
    max_width: int,
    buckets: dict[str, int],
    fnt: ImageFont.ImageFont,
    max_lines: int = 2,
) -> tuple[list[tuple[int, int, int, str]], int, int] | None:
    chips = [f"{name}{count}g" for name, count in buckets.items() if count > 0]
    if not chips:
        return [], 0, 0

    text_heights = [text_bbox(draw, chip, fnt)[1] for chip in chips]
    chip_h = max(42, max(text_heights) + 14)
    chip_gap = max(8, int(chip_h * 0.16))
    line_gap = max(8, int(chip_h * 0.14))
    positions: list[tuple[int, int, int, str]] = []
    cursor_x = 0
    cursor_y = 0
    line_count = 1
    for chip in chips:
        chip_w = text_width(draw, chip, fnt) + 20
        if cursor_x > 0 and cursor_x + chip_w > max_width:
            cursor_x = 0
            cursor_y += chip_h + line_gap
            line_count += 1
        if chip_w > max_width or line_count > max_lines:
            return None
        positions.append((cursor_x, cursor_y, chip_w, chip))
        cursor_x += chip_w + chip_gap
    return positions, chip_h, cursor_y + chip_h


def draw_residual_chips_prepared(
    draw: ImageDraw.ImageDraw,
    x: int,
    y: int,
    layout: list[tuple[int, int, int, str]],
    chip_h: int,
    fnt: ImageFont.ImageFont,
) -> None:
    for rel_x, rel_y, chip_w, chip in layout:
        x0 = x + rel_x
        y0 = y + rel_y
        draw.rounded_rectangle(
            (x0, y0, x0 + chip_w, y0 + chip_h),
            radius=6,
            fill=CHIP_FILL,
            outline="#CBD3DA",
            width=1,
        )
        draw.text(
            (x0 + chip_w / 2, y0 + chip_h / 2 + 1),
            chip,
            font=fnt,
            fill=CHIP_TEXT,
            anchor="mm",
        )


def draw_theme_row_prepared(
    draw: ImageDraw.ImageDraw,
    x: int,
    y: int,
    source: str,
    lines: list[str],
    fnt: ImageFont.ImageFont,
    line_h: int,
) -> int:
    badge_text, badge_color = SOURCE_STYLE[source]
    badge_w = draw_badge(draw, x, y + 4, badge_text, badge_color)
    label_x = x + badge_w + 14
    for i, line in enumerate(lines):
        draw.text((label_x, y + i * line_h), line, font=fnt, fill=TEXT)
    return max(52, len(lines) * line_h)


def fit_card_body_layout(
    draw: ImageDraw.ImageDraw,
    displayed_themes: list[tuple[str, str, int]],
    n_more: int,
    buckets: dict[str, int],
    body_w: int,
    body_height: int,
    theme_gap: int,
) -> dict[str, object]:
    label_w = body_w - 59 - 14
    more_label = f"+{n_more} more retained themes" if n_more else ""

    for size in range(54, 11, -1):
        theme_font = font(size)
        aux_font = font(size, bold=True)
        theme_line_h = line_height_for_font(theme_font, 0.99, 23)
        aux_line_h = line_height_for_font(aux_font, 0.99, 23)

        theme_rows = []
        total_height = 0
        failed = False
        for source, label, count in displayed_themes:
            label_text = f"{normalize_label(label)} ({count}g)"
            lines = wrap_text_untruncated(draw, label_text, theme_font, label_w, 5)
            if lines is None:
                failed = True
                break
            row_h = max(52, len(lines) * theme_line_h)
            theme_rows.append(
                {
                    "source": source,
                    "lines": lines,
                    "height": row_h,
                }
            )
            total_height += row_h + theme_gap
        if failed:
            continue

        if n_more:
            if text_width(draw, more_label, aux_font) > body_w - 6:
                continue
            total_height += aux_line_h + 20

        chip_layout = []
        chip_h = 0
        chip_total_h = 0
        if sum(buckets.values()):
            chip_result = residual_chip_layout_for_font(draw, body_w, buckets, aux_font)
            if chip_result is None:
                continue
            chip_layout, chip_h, chip_total_h = chip_result
            total_height += chip_total_h + 20

        if total_height <= body_height:
            return {
                "theme_font": theme_font,
                "aux_font": aux_font,
                "theme_line_h": theme_line_h,
                "aux_line_h": aux_line_h,
                "theme_rows": theme_rows,
                "more_label": more_label,
                "chip_layout": chip_layout,
                "chip_h": chip_h,
                "chip_total_h": chip_total_h,
            }

    raise ValueError("Could not fit card body text without truncation")


def draw_card(
    draw: ImageDraw.ImageDraw,
    x: int,
    y: int,
    row: pd.Series,
    buckets: dict[str, int],
) -> None:
    component = int(row["component_1based"])
    component_label = f"C{component:02d}"
    core_count = int(row["core_gene_count"])

    draw.rounded_rectangle((x, y, x + CARD_W, y + CARD_H), radius=CARD_RADIUS, fill="white")
    draw.rounded_rectangle(
        (x, y, x + CARD_W, y + HEADER_H + CARD_RADIUS),
        radius=CARD_RADIUS,
        fill=HEADER,
    )
    draw.rectangle((x, y + HEADER_H, x + CARD_W, y + CARD_H), fill="white")
    draw.rounded_rectangle(
        (x, y, x + CARD_W, y + CARD_H),
        radius=CARD_RADIUS,
        outline=CARD_BORDER,
        width=3,
    )

    left_w = 148
    draw.rectangle((x + left_w, y + 22, x + left_w + 3, y + HEADER_H - 22), fill=HEADER_DARK)

    c_font = font(60, bold=True)
    g_font = font(40, bold=True)
    draw.text((x + 20, y + 50), component_label, font=c_font, fill="white")
    draw.text((x + 24, y + 128), f"{core_count}g", font=g_font, fill="#DDF4E6")

    title = title_for_card(component, row["suggested_component_label"])
    title_x = x + left_w + 22
    title_max_w = CARD_W - left_w - 46
    title_font, title_lines, line_h = fit_multiline_box(
        draw,
        title,
        title_max_w,
        max_lines=3,
        max_height=HEADER_H - 34,
        start_size=82,
        min_size=30,
        bold=True,
        line_scale=0.98,
        min_line_height=34,
    )
    if any("..." in line for line in title_lines):
        raise ValueError(f"Component short label did not fit without truncation: {title}")
    block_h = line_h * len(title_lines)
    title_y = y + (HEADER_H - block_h) / 2 - 1
    for i, line in enumerate(title_lines):
        draw.text((title_x, title_y + i * line_h), line, font=title_font, fill="white")

    body_x = x + PAD_X
    body_y = y + HEADER_H + 30
    body_w = CARD_W - 2 * PAD_X

    labels = split_pipe(row["displayed_theme_labels"])
    sources = split_pipe(row["displayed_theme_sources"])
    counts = split_int_pipe(row["displayed_theme_gene_counts"])
    displayed_themes = list(zip(sources[:2], labels[:2], counts[:2]))
    n_displayed = len(displayed_themes)
    n_supported = int(row["n_supported_themes"])
    n_more = max(0, n_supported - min(len(labels), 2))
    total_residual = sum(buckets.values())

    body_bottom = y + CARD_H - 14
    theme_gap = 14
    layout = fit_card_body_layout(
        draw,
        displayed_themes,
        n_more,
        buckets,
        body_w,
        body_bottom - body_y,
        theme_gap,
    )

    row_y = body_y
    for theme_row in layout["theme_rows"]:
        row_h = draw_theme_row_prepared(
            draw,
            body_x,
            row_y,
            str(theme_row["source"]),
            list(theme_row["lines"]),
            layout["theme_font"],
            int(layout["theme_line_h"]),
        )
        row_y += row_h + theme_gap

    if n_more:
        draw.text(
            (body_x + 3, row_y + 3),
            str(layout["more_label"]),
            font=layout["aux_font"],
            fill=CHIP_TEXT,
        )
        row_y += int(layout["aux_line_h"]) + 17

    if total_residual:
        chip_total_h = int(layout["chip_total_h"])
        chip_y = max(row_y + 10, y + CARD_H - 24 - chip_total_h)
        if chip_y + chip_total_h > y + CARD_H - 14:
            raise ValueError(f"Residual chips did not fit for C{component:02d}")
        draw_residual_chips_prepared(
            draw,
            body_x,
            int(chip_y),
            list(layout["chip_layout"]),
            int(layout["chip_h"]),
            layout["aux_font"],
        )


def build_caption_text(unresolved_components: list[int]) -> str:
    unresolved = ", ".join(f"C{component:02d}" for component in unresolved_components)
    return (
        "Functional enrichment summaries for the 42 resolved components from the new-P basis. "
        "Each card gives the component index, the number of core genes, and a compact label "
        "derived from retained enrichment themes. Colored badges denote the enrichment source: "
        "GB, Gene Ontology biological process; GM, Gene Ontology molecular function; "
        "GC, Gene Ontology cellular component; R, Reactome; RC, RNAcentral. "
        "Numbers in parentheses after each displayed theme are the numbers of component core "
        "genes assigned to that retained theme; '+N more retained themes' indicates additional "
        "retained themes not shown on the card. Grey chips summarize core genes not assigned "
        "to any retained theme: NA, no annotation in the selected GO, Reactome, or RNAcentral "
        "libraries; SZ, annotations present only in terms removed by the term-size filters; "
        "1G, annotations present only in singleton or otherwise low-overlap terms for that "
        "component; NS, tested overlap present but not retained after component-level "
        "significance and theme filtering. Unresolved components were excluded from the "
        f"7-by-6 card panel (7 rows by 6 columns): {unresolved}."
    )


def main() -> None:
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_SUPPORT_DIR.mkdir(parents=True, exist_ok=True)

    with METADATA_JSON.open() as handle:
        metadata = json.load(handle)

    cards = pd.read_csv(CARD_TABLE, sep="\t")
    themes = pd.read_csv(THEME_TABLE, sep="\t")
    ledger = pd.read_csv(LEDGER_TABLE, sep="\t")

    unresolved_components = [
        int(value)
        for value in cards.loc[cards["status"].eq("Unresolved"), "component_1based"].tolist()
    ]
    resolved = cards.loc[~cards["status"].eq("Unresolved")].copy()
    resolved = resolved.sort_values("component_1based").reset_index(drop=True)

    if metadata["n_components"] != 50:
        raise ValueError(f"Expected metadata n_components=50, found {metadata['n_components']}")
    if metadata["n_unresolved_components"] != len(unresolved_components):
        raise ValueError("Metadata unresolved count disagrees with card table")
    if len(resolved) != EXPECTED_RESOLVED:
        raise ValueError(f"Expected {EXPECTED_RESOLVED} resolved cards, found {len(resolved)}")
    if N_COLS * N_ROWS != EXPECTED_RESOLVED:
        raise ValueError("Grid dimensions do not match the expected resolved-card count")
    if sorted(resolved["component_1based"].astype(int).tolist()) != sorted(
        themes["component_1based"].astype(int).unique().tolist()
    ):
        raise ValueError("Resolved card table and retained-theme table cover different components")
    missing_short_labels = [
        int(component)
        for component in resolved["component_1based"].astype(int)
        if int(component) not in COMPONENT_SHORT_LABELS
    ]
    if missing_short_labels:
        raise ValueError(
            "Missing component short labels for "
            + ", ".join(f"C{component:02d}" for component in missing_short_labels)
        )

    input_gene_set_genes, tested_gene_set_genes, tested_sets = load_annotation_sets(metadata)
    core_by_component = core_genes_by_component(ledger)
    retained_by_component = retained_genes_by_component(ledger)
    min_overlap_by_component = min_overlap_genes_by_component(core_by_component, tested_sets)

    all_buckets = {}
    audit_rows = []
    short_label_rows = []
    for _, row in resolved.iterrows():
        component = int(row["component_1based"])
        short_label = COMPONENT_SHORT_LABELS[component]
        buckets = residual_buckets(
            component,
            core_by_component[component],
            retained_by_component[component],
            input_gene_set_genes,
            tested_gene_set_genes,
            min_overlap_by_component[component],
        )
        all_buckets[component] = buckets
        retained_count = len(retained_by_component[component])
        residual_count = sum(buckets.values())
        if retained_count + residual_count != int(row["core_gene_count"]):
            raise ValueError(f"Residual accounting failed for C{component:02d}")
        audit_rows.append(
            {
                "component_1based": component,
                "component": f"C{component:02d}",
                "short_label": short_label,
                "core_gene_count": int(row["core_gene_count"]),
                "retained_gene_count": retained_count,
                "residual_gene_count": residual_count,
                "residual_NA": buckets["NA"],
                "residual_SZ": buckets["SZ"],
                "residual_1G": buckets["1G"],
                "residual_NS": buckets["NS"],
                "suggested_component_label": row["suggested_component_label"],
                "displayed_theme_labels": row["displayed_theme_labels"],
                "displayed_theme_sources": row["displayed_theme_sources"],
                "displayed_theme_gene_counts": row["displayed_theme_gene_counts"],
                "n_supported_themes": int(row["n_supported_themes"]),
            }
        )
        short_label_rows.append(
            {
                "component_1based": component,
                "component": f"C{component:02d}",
                "short_label": short_label,
                "suggested_component_label": row["suggested_component_label"],
                "displayed_theme_labels": row["displayed_theme_labels"],
                "displayed_theme_sources": row["displayed_theme_sources"],
            }
        )

    image = Image.new("RGB", (CANVAS_W, CANVAS_H), BG)
    draw = ImageDraw.Draw(image)

    for idx, row in resolved.iterrows():
        grid_row = idx // N_COLS
        grid_col = idx % N_COLS
        x = MARGIN_X + grid_col * (CARD_W + GAP_X)
        y = MARGIN_Y + grid_row * (CARD_H + GAP_Y)
        component = int(row["component_1based"])
        draw_card(draw, x, y, row, all_buckets[component])

    image.save(OUT_PNG, dpi=(EXPORT_DPI, EXPORT_DPI))
    image.save(OUT_PDF, "PDF", resolution=EXPORT_DPI)
    pd.DataFrame(audit_rows).to_csv(OUT_AUDIT, sep="\t", index=False)
    pd.DataFrame(short_label_rows).to_csv(OUT_SHORT_LABELS, sep="\t", index=False)
    OUT_CAPTION.write_text(build_caption_text(unresolved_components) + "\n")

    print(f"Wrote {OUT_PNG}")
    print(f"Wrote {OUT_PDF}")
    print(f"Wrote {OUT_AUDIT}")
    print(f"Wrote {OUT_SHORT_LABELS}")
    print(f"Wrote {OUT_CAPTION}")
    print(
        "Resolved components: "
        + ", ".join(f"C{component:02d}" for component in resolved["component_1based"].astype(int))
    )


if __name__ == "__main__":
    main()
