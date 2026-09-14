#!/usr/bin/env python3
"""Export Step08 component-card theme assignments with cleaned NCBI summaries.

Inputs:
  * `component_card_display_table.tsv` from Step08a
  * `component_gene_theme_ledger.tsv` from Step08a
  * the Step01 21,788-gene cleaned NCBI summary table

The output is a long-form TSV with one row per component-theme-gene assignment.
It is useful for reviewer inspection of which source summaries support each
component card. The Step01 input currently retains the historical column name
`geneSPAR_collected_2026_summary_text`; in this script that column means the
cleaned current NCBI summary text selected by Step01.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]

DEFAULT_CARD_DISPLAY = Path(
    "results/step08_annotation_enrichment/component_card_display_table.tsv"
)
DEFAULT_GENE_THEME_LEDGER = Path(
    "results/step08_annotation_enrichment/component_gene_theme_ledger.tsv"
)
DEFAULT_SUMMARY_COMPARISON = Path(
    "results/step01_ncbi_summary_pubmedbert_input/"
    "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv"
)
DEFAULT_OUTPUT = Path(
    "results/step08_annotation_enrichment/"
    "component_card_theme_gene_summary_texts_long.tsv"
)

DOWNLOAD_PATTERNS = (
    "your package will include",
    "download datasets",
    "file name download summary",
    "tsv and jsonl",
    "gene sequences (fasta)",
)
TITLE_RE = re.compile(
    r"\s+\[\s*Homo sapiens \(human\)\s*\]\s+Gene ID:.*$",
    flags=re.IGNORECASE,
)

OUTPUT_COLUMNS = [
    "component_index",
    "component_name",
    "theme_index",
    "theme_name",
    "gene_symbols",
    "gene_summary_texts",
]


def resolve_repo_path(path: Path) -> Path:
    return path if path.is_absolute() else ROOT / path


def repo_relative(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT.resolve()))
    except ValueError:
        return str(path)


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", newline="")
    return path.open(newline="")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader)


def require_columns(rows: list[dict[str, str]], path: Path, columns: set[str]) -> None:
    observed = set(rows[0]) if rows else set()
    missing = sorted(columns - observed)
    if missing:
        raise ValueError(f"{repo_relative(path)} missing required columns: {missing}")


def contains_download_text(text: str) -> bool:
    lowered = text.lower()
    return any(pattern in lowered for pattern in DOWNLOAD_PATTERNS)


def title_only(text: str) -> str:
    cleaned = TITLE_RE.sub("", text).strip()
    if cleaned == text.strip():
        raise ValueError(
            "Could not extract title before Homo sapiens/Gene ID marker: "
            f"{text[:160]}"
        )
    return cleaned


def build_summary_map(summary_rows: list[dict[str, str]]) -> dict[str, str]:
    summary_map: dict[str, str] = {}
    duplicate_keys: set[str] = set()

    for row in summary_rows:
        gene = row["gene_name"].strip()
        key = gene.upper()
        summary = row["geneSPAR_collected_2026_summary_text"].strip()
        if not gene or not summary:
            continue
        if contains_download_text(summary):
            summary = title_only(summary)
        if key in summary_map:
            duplicate_keys.add(key)
        summary_map[key] = summary

    if duplicate_keys:
        raise ValueError(
            "Summary comparison table has duplicate gene names after "
            f"case-insensitive matching: {sorted(duplicate_keys)[:20]}"
        )
    return summary_map


def sort_ledger_row(row: dict[str, str]) -> tuple[int, int, int]:
    component = int(row["component_1based"])
    gene_rank = int(row["rank"])
    theme_rank_text = row["theme_rank"].strip()
    theme_rank = int(theme_rank_text) if theme_rank_text else 9999
    return component, gene_rank, theme_rank


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--card-display", type=Path, default=DEFAULT_CARD_DISPLAY)
    parser.add_argument(
        "--gene-theme-ledger", type=Path, default=DEFAULT_GENE_THEME_LEDGER
    )
    parser.add_argument(
        "--summary-comparison", type=Path, default=DEFAULT_SUMMARY_COMPARISON
    )
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    card_display = resolve_repo_path(args.card_display)
    gene_theme_ledger = resolve_repo_path(args.gene_theme_ledger)
    summary_comparison = resolve_repo_path(args.summary_comparison)
    output = resolve_repo_path(args.output)

    card_rows = read_tsv(card_display)
    ledger_rows = read_tsv(gene_theme_ledger)
    summary_rows = read_tsv(summary_comparison)

    require_columns(
        card_rows,
        card_display,
        {"component_1based", "suggested_component_label"},
    )
    require_columns(
        ledger_rows,
        gene_theme_ledger,
        {
            "component_1based",
            "gene",
            "rank",
            "theme_rank",
            "theme_label",
            "theme_source",
            "assignment_type",
        },
    )
    require_columns(
        summary_rows,
        summary_comparison,
        {"gene_name", "geneSPAR_collected_2026_summary_text"},
    )

    component_name_by_index = {
        int(row["component_1based"]): row["suggested_component_label"].strip()
        for row in card_rows
    }
    summary_by_gene_upper = build_summary_map(summary_rows)

    expected_components = set(range(1, 51))
    observed_components = {int(row["component_1based"]) for row in ledger_rows}
    if observed_components != expected_components:
        raise ValueError(
            "Gene-theme ledger does not cover exactly components 1-50: "
            f"{sorted(observed_components)}"
        )

    output_rows: list[dict[str, str]] = []
    missing_summaries: list[str] = []

    for row in sorted(ledger_rows, key=sort_ledger_row):
        component_1based = int(row["component_1based"])
        gene = row["gene"].strip()
        summary = summary_by_gene_upper.get(gene.upper())
        if summary is None:
            missing_summaries.append(gene)
            continue

        assignment_type = row["assignment_type"].strip()
        theme_rank = row["theme_rank"].strip()
        theme_label = row["theme_label"].strip()
        theme_source = row["theme_source"].strip()

        if assignment_type == "unresolved" or not theme_rank:
            theme_index = "unresolved"
            theme_name = "Unresolved by selected gene-set libraries"
        else:
            theme_index = f"theme_{int(theme_rank):02d}"
            if not theme_source or not theme_label:
                raise ValueError(
                    "Supported assignment missing source or label for "
                    f"component {component_1based}, gene {gene}"
                )
            theme_name = f"{theme_source}: {theme_label}"

        output_rows.append(
            {
                "component_index": f"C{component_1based:02d}",
                "component_name": component_name_by_index[component_1based],
                "theme_index": theme_index,
                "theme_name": theme_name,
                "gene_symbols": gene,
                "gene_summary_texts": summary,
            }
        )

    if missing_summaries:
        unique_missing = sorted(set(missing_summaries))
        raise ValueError(
            "Missing current NCBI summaries for ledger genes: "
            f"{unique_missing[:50]}"
        )

    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=OUTPUT_COLUMNS,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(output_rows)

    supported_rows = sum(
        1 for row in output_rows if row["theme_index"] != "unresolved"
    )
    unresolved_rows = len(output_rows) - supported_rows
    print(
        json.dumps(
            {
                "output": repo_relative(output),
                "rows_excluding_header": len(output_rows),
                "components": len({row["component_index"] for row in output_rows}),
                "unique_genes": len({row["gene_symbols"].upper() for row in output_rows}),
                "supported_rows": supported_rows,
                "unresolved_rows": unresolved_rows,
                "bytes": output.stat().st_size,
            },
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
