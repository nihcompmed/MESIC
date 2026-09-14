#!/usr/bin/env python3
"""Export the Step08-to-Figure-3 plotting table.

This script is the explicit bridge between the Step08 annotation results and
the Figure 3 plotting notebook. It reads the scientific Step08 component-card
display table, applies the final manuscript display labels/layout, and writes
the small plot-ready TSV used by:

  figure_plotting/notebooks/figure3_component_annotation_cards_9x5.ipynb

The output is intentionally presentation-specific. It should not be treated as
a new analysis result; it is a deterministic rendering interface for the
main-text 9-by-5 component-card figure.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]

DEFAULT_STEP08_DIR = Path("results/step08_annotation_enrichment")
DEFAULT_OUTPUT = Path(
    "figure_plotting/data/figure3_component_annotation_cards_9x5.tsv"
)
DEFAULT_METADATA = Path(
    "figure_plotting/data/figure3_component_annotation_cards_9x5_metadata.json"
)

FIGURE_NAME = "Figure 3"
N_ROWS = 9
N_COLUMNS = 5

OUTPUT_COLUMNS = [
    "figure",
    "slot_index",
    "grid_row",
    "grid_col",
    "col_span",
    "row_span",
    "slot_type",
    "component_1based",
    "component",
    "component_display",
    "component_title",
    "core_gene_count",
    "n_supported_themes",
    "more_retained_themes",
    "theme_order",
    "theme_source",
    "source_tag",
    "source_tag_color",
    "source_label",
    "theme_label_original",
    "theme_label_display",
    "theme_gene_count",
    "unresolved_components",
    "legend_group",
    "legend_label",
]

SOURCE_INFO = {
    "GO_BP": {
        "tag": "P",
        "color": "#2F78B7",
        "label": "GO biological process",
        "legend_group": "GO",
    },
    "GO_MF": {
        "tag": "F",
        "color": "#7A55A2",
        "label": "GO molecular function",
        "legend_group": "GO",
    },
    "GO_CC": {
        "tag": "C",
        "color": "#2D927B",
        "label": "GO cellular component",
        "legend_group": "GO",
    },
    "Reactome": {
        "tag": "R",
        "color": "#C05F2F",
        "label": "Reactome pathway",
        "legend_group": "Other",
    },
    "RNAcentral": {
        "tag": "N",
        "color": "#9A5A35",
        "label": "RNAcentral RNA class",
        "legend_group": "Other",
    },
}

# These are final manuscript display titles, not enrichment term names.
COMPONENT_TITLES = {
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

# Figure-specific abbreviations for the first one or two displayed themes per
# resolved component. Every displayed theme must be represented here.
THEME_DISPLAY_LABELS = {
    "all-trans retinal binding": "retinal binding",
    "regulation of innate immune response": "innate immune control",
    "defense response to Gram-negative bacterium": "Gram-negative defense",
    "serine-type endopeptidase activity": "serine protease",
    "serine-type endopeptidase inhibitor activity": "protease inhibitor",
    "GTPase activator activity": "GTPase activation",
    "carboxylic acid transport": "carboxylate transport",
    "metal ion transmembrane transporter activity": "metal-ion transporter",
    "snRNA genes": "snRNA genes",
    "3'-5' exonuclease activity": "3-5 exonuclease",
    "fatty acid metabolic process": "fatty acid metabolism",
    "hexosyltransferase activity": "hexosyltransferase",
    "store-operated calcium entry": "store-operated Ca entry",
    "monoatomic cation channel activity": "cation channel activity",
    "structural constituent of eye lens": "eye lens structure",
    "peptide antigen binding": "peptide antigen binding",
    "centriolar satellite": "centriolar satellite",
    "postsynaptic specialization": "postsynaptic site",
    "regulation of postsynaptic membrane neurotransmitter receptor levels": "receptor control",
    "steroid metabolic process": "steroid metabolism",
    "DNA recombination": "DNA recombination",
    "regulation of double-strand break repair via nonhomologous end joining": "NHEJ repair control",
    "sperm flagellum": "sperm flagellum",
    "immunoglobulin complex": "immunoglobulin complex",
    "protein serine/threonine kinase activity": "Ser/Thr kinase activity",
    "phosphate-containing compound metabolic process": "phosphate metabolism",
    "regulation of feeding behavior": "feeding behavior control",
    "ubiquitin protein ligase activity": "ubiquitin ligase activity",
    "pre-miRNA genes": "pre-miRNA genes",
    "snoRNA genes": "snoRNA genes",
    "detection of chemical stimulus": "chemical-stimulus detection",
    "inositol phosphate phosphatase activity": "inositol phosphatase",
    "nuclear-transcribed mRNA catabolic process": "mRNA catabolism",
    "response to heat": "heat response",
    "Respiratory electron transport": "respiratory electron transport",
    "Chromatin organization": "chromatin organization",
    "Epigenetic regulation of gene expression": "epigenetic gene regulation",
    "intracellular protein transport": "protein transport",
    "translation factor activity, RNA binding": "RNA-binding trans-lation factor",
    "microtubule polymerization or depolymerization": "microtubule dynamics",
    "methyltransferase activity": "methyltransferase activity",
    "phosphatidylinositol binding": "phosphatidylinositol binding",
    "phosphotyrosine residue binding": "phosphotyrosine binding",
    "choline transmembrane transporter activity": "choline transporter",
    "Mitochondrial ribosome-associated quality control": "mitoribosome quality control",
    "androgen biosynthetic process": "androgen biosynthesis",
    "GTPase regulator activity": "GTPase regulation",
    "structural constituent of chromatin": "chromatin structure",
    "endoplasmic reticulum to Golgi vesicle-mediated transport": "ER-to-Golgi transport",
    "keratin filament": "keratin filament",
    "RNA catabolic process": "RNA catabolism",
    "mitotic cell cycle process": "mitotic cell cycle",
    "fibrillar center": "fibrillar center",
    "DNA-binding transcription repressor activity, RNA polymerase II-specific": "RNAP II repressor",
    "DNA-binding transcription activator activity, RNA polymerase II-specific": "RNAP II activator",
    "segmentation": "segmentation",
    "protein O-linked glycosylation via xylose": "O-linked glycosylation",
    "catalytic activity, acting on a tRNA": "tRNA catalytic activity",
    "cullin-RING ubiquitin ligase complex": "CRL ubiquitin-ligase complex",
    "structural constituent of skin epidermis": "skin epidermis structure",
    "Anchoring of the basal body to the plasma membrane": "basal-body anchoring",
}


def resolve_repo_path(path: Path) -> Path:
    return path if path.is_absolute() else ROOT / path


def repo_relative(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT.resolve()))
    except ValueError:
        return str(path)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=OUTPUT_COLUMNS,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def require_columns(rows: list[dict[str, str]], path: Path, columns: set[str]) -> None:
    observed = set(rows[0]) if rows else set()
    missing = sorted(columns - observed)
    if missing:
        raise ValueError(f"{repo_relative(path)} missing required columns: {missing}")


def parse_pipe_list(value: str) -> list[str]:
    value = value.strip()
    if not value:
        return []
    return [part.strip() for part in value.split("|")]


def intish(value: str, *, column: str, component: int) -> int:
    try:
        return int(float(value))
    except ValueError as exc:
        raise ValueError(
            f"Component C{component:02d} has non-integer {column}: {value!r}"
        ) from exc


def float_style(value: int) -> str:
    """Match the existing plot TSV's numeric formatting for sparse columns."""
    return f"{value}.0"


def blank_row() -> dict[str, str]:
    return {column: "" for column in OUTPUT_COLUMNS}


def validate_grid(rows: list[dict[str, str]]) -> None:
    occupied: set[tuple[int, int]] = set()
    for slot_index in sorted({int(row["slot_index"]) for row in rows}):
        slot_rows = [row for row in rows if int(row["slot_index"]) == slot_index]
        first = slot_rows[0]
        grid_row = int(first["grid_row"])
        grid_col = int(first["grid_col"])
        row_span = int(first["row_span"])
        col_span = int(first["col_span"])
        for rr in range(grid_row, grid_row + row_span):
            for cc in range(grid_col, grid_col + col_span):
                if rr < 1 or rr > N_ROWS or cc < 1 or cc > N_COLUMNS:
                    raise ValueError(f"Slot {slot_index} extends outside the grid.")
                cell = (rr, cc)
                if cell in occupied:
                    raise ValueError(f"Grid cell {cell} is occupied more than once.")
                occupied.add(cell)
    expected_cells = N_ROWS * N_COLUMNS
    if len(occupied) != expected_cells:
        raise ValueError(
            f"Expected {expected_cells} occupied grid cells, found {len(occupied)}."
        )


def build_component_rows(card_rows: list[dict[str, str]]) -> tuple[list[dict[str, str]], list[str], list[str]]:
    required = {
        "component_1based",
        "status",
        "core_gene_count",
        "n_supported_themes",
        "displayed_theme_labels",
        "displayed_theme_sources",
        "displayed_theme_gene_counts",
    }
    require_columns(card_rows, Path("component_card_display_table.tsv"), required)

    output_rows: list[dict[str, str]] = []
    resolved_components: list[str] = []
    unresolved_components: list[str] = []

    for card in sorted(card_rows, key=lambda row: int(row["component_1based"])):
        component_1based = int(card["component_1based"])
        component = f"C{component_1based:02d}"
        n_supported = intish(
            card["n_supported_themes"],
            column="n_supported_themes",
            component=component_1based,
        )

        if n_supported == 0:
            unresolved_components.append(component)
            continue

        if component_1based not in COMPONENT_TITLES:
            raise ValueError(f"Missing Figure 3 component title for {component}.")

        theme_labels = parse_pipe_list(card["displayed_theme_labels"])
        theme_sources = parse_pipe_list(card["displayed_theme_sources"])
        theme_gene_counts = parse_pipe_list(card["displayed_theme_gene_counts"])
        if not theme_labels:
            raise ValueError(f"{component} is resolved but has no displayed themes.")
        if not (len(theme_labels) == len(theme_sources) == len(theme_gene_counts)):
            raise ValueError(
                f"{component} has mismatched displayed theme fields: "
                f"{len(theme_labels)} labels, {len(theme_sources)} sources, "
                f"{len(theme_gene_counts)} counts."
            )

        slot_index = len(resolved_components) + 1
        grid_row = (slot_index - 1) // N_COLUMNS + 1
        grid_col = (slot_index - 1) % N_COLUMNS + 1
        resolved_components.append(component)
        core_gene_count = intish(
            card["core_gene_count"],
            column="core_gene_count",
            component=component_1based,
        )
        more_retained_themes = n_supported - len(theme_labels)
        if more_retained_themes < 0:
            raise ValueError(
                f"{component} has more displayed themes than supported themes."
            )

        for theme_order, (theme_label, theme_source, theme_gene_count) in enumerate(
            zip(theme_labels, theme_sources, theme_gene_counts),
            start=1,
        ):
            if theme_source not in SOURCE_INFO:
                raise ValueError(f"{component} uses unknown theme source {theme_source!r}.")
            if theme_label not in THEME_DISPLAY_LABELS:
                raise ValueError(
                    f"Missing Figure 3 display label for theme {theme_label!r} "
                    f"in {component}."
                )

            source = SOURCE_INFO[theme_source]
            row = blank_row()
            row.update(
                {
                    "figure": FIGURE_NAME,
                    "slot_index": str(slot_index),
                    "grid_row": str(grid_row),
                    "grid_col": str(grid_col),
                    "col_span": "1",
                    "row_span": "1",
                    "slot_type": "component",
                    "component_1based": float_style(component_1based),
                    "component": component,
                    "component_display": f"{component_1based:02d}",
                    "component_title": COMPONENT_TITLES[component_1based],
                    "core_gene_count": float_style(core_gene_count),
                    "n_supported_themes": float_style(n_supported),
                    "more_retained_themes": float_style(more_retained_themes),
                    "theme_order": float_style(theme_order),
                    "theme_source": theme_source,
                    "source_tag": source["tag"],
                    "source_tag_color": source["color"],
                    "source_label": source["label"],
                    "theme_label_original": theme_label,
                    "theme_label_display": THEME_DISPLAY_LABELS[theme_label],
                    "theme_gene_count": float_style(
                        intish(
                            theme_gene_count,
                            column="displayed_theme_gene_counts",
                            component=component_1based,
                        )
                    ),
                }
            )
            output_rows.append(row)

    if len(resolved_components) != 42:
        raise ValueError(
            f"Expected 42 resolved Figure 3 components, found {len(resolved_components)}."
        )
    if len(unresolved_components) != 8:
        raise ValueError(
            f"Expected 8 unresolved Figure 3 components, found {len(unresolved_components)}."
        )

    expected_title_components = {int(component[1:]) for component in resolved_components}
    extra_titles = sorted(set(COMPONENT_TITLES) - expected_title_components)
    missing_titles = sorted(expected_title_components - set(COMPONENT_TITLES))
    if extra_titles or missing_titles:
        raise ValueError(
            "Figure 3 component title mapping does not match resolved Step08 "
            f"components. Extra={extra_titles}; missing={missing_titles}"
        )

    return output_rows, resolved_components, unresolved_components


def append_unresolved_and_legend_rows(
    rows: list[dict[str, str]],
    unresolved_components: list[str],
) -> None:
    unresolved = blank_row()
    unresolved.update(
        {
            "figure": FIGURE_NAME,
            "slot_index": "43",
            "grid_row": "9",
            "grid_col": "3",
            "col_span": "1",
            "row_span": "1",
            "slot_type": "unresolved_summary",
            "component_title": "Unresolved components",
            "unresolved_components": ", ".join(
                component[1:] for component in unresolved_components
            ),
            "legend_label": "No supported GO, Reactome, or RNAcentral theme",
        }
    )
    rows.append(unresolved)

    for theme_order, theme_source in enumerate(
        ["GO_BP", "GO_MF", "GO_CC", "Reactome", "RNAcentral"],
        start=1,
    ):
        source = SOURCE_INFO[theme_source]
        row = blank_row()
        row.update(
            {
                "figure": FIGURE_NAME,
                "slot_index": "44",
                "grid_row": "9",
                "grid_col": "4",
                "col_span": "2",
                "row_span": "1",
                "slot_type": "legend",
                "component_title": "Legend",
                "theme_order": float_style(theme_order),
                "theme_source": theme_source,
                "source_tag": source["tag"],
                "source_tag_color": source["color"],
                "source_label": source["label"],
                "legend_group": source["legend_group"],
                "legend_label": source["label"],
            }
        )
        rows.append(row)


def write_metadata(
    path: Path,
    output: Path,
    step08_dir: Path,
    resolved_components: list[str],
    unresolved_components: list[str],
) -> None:
    digest = hashlib.sha256(output.read_bytes()).hexdigest()
    metadata = {
        "figure": FIGURE_NAME,
        "description": "Prepared plotting data for 9-row by 5-column component annotation card figure.",
        "generated_by": repo_relative(Path(__file__).resolve()),
        "plotting_data": repo_relative(output),
        "source_files_within_repository": [
            repo_relative(step08_dir / "component_card_display_table.tsv"),
        ],
        "layout": {
            "n_rows": N_ROWS,
            "n_columns": N_COLUMNS,
            "physical_slots": N_ROWS * N_COLUMNS,
            "logical_cards": 44,
        },
        "resolved_components": resolved_components,
        "unresolved_components": unresolved_components,
        "design_notes": [
            "Display resolved components in component order.",
            "Use the first two display themes per card and summarize additional themes as +N more themes.",
            "Do not draw grey residual diagnostic chips in this main-text figure version.",
            "Use one-letter source tags: P/F/C for the three Gene Ontology aspects, R for Reactome, and N for RNAcentral.",
            "Draw source tags as square marks.",
            "Display component IDs as compact two-digit numbers on cards; retain C-prefixed IDs in the component column and metadata.",
            "Use one unresolved-component card and one wide legend card spanning the final two physical slots.",
        ],
        "sha256": digest,
        "source_tag_scheme": {
            source["tag"]: source["label"] for source in SOURCE_INFO.values()
        },
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(metadata, indent=2, sort_keys=False) + "\n")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--step08-dir",
        type=Path,
        default=DEFAULT_STEP08_DIR,
        help="Directory containing Step08 result tables.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT,
        help="Plot-ready TSV consumed by the Figure 3 notebook.",
    )
    parser.add_argument(
        "--metadata",
        type=Path,
        default=DEFAULT_METADATA,
        help="JSON metadata written next to the plot-ready TSV.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    step08_dir = resolve_repo_path(args.step08_dir)
    output = resolve_repo_path(args.output)
    metadata = resolve_repo_path(args.metadata)

    card_table = step08_dir / "component_card_display_table.tsv"
    if not card_table.exists():
        raise FileNotFoundError(f"Missing Step08 card table: {repo_relative(card_table)}")

    card_rows = read_tsv(card_table)
    rows, resolved_components, unresolved_components = build_component_rows(card_rows)
    append_unresolved_and_legend_rows(rows, unresolved_components)
    validate_grid(rows)

    write_tsv(output, rows)
    write_metadata(metadata, output, step08_dir, resolved_components, unresolved_components)

    print(f"Wrote {repo_relative(output)}")
    print(f"Wrote {repo_relative(metadata)}")


if __name__ == "__main__":
    main()
