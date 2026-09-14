#!/usr/bin/env python3
"""Build the unambiguous GeneSPAR-2026 summary-only embedding input.

This branch excludes:
- genes that are empty in both GenePT-collected and GeneSPAR-collected-2026 text;
- genes with GenePT-collected summary but empty GeneSPAR-collected-2026 text.

It keeps:
- both non-empty and identical summaries;
- GenePT-empty / GeneSPAR-2026 non-empty summaries;
- both non-empty but different summaries, using the GeneSPAR-2026 summary.

Citation parentheticals such as "(Ohnishi et al., 2003 [PubMed ...])" are
kept. Terminal provider/date suffixes have already been removed by the upstream
cleaned comparison table.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
IN_TSV = ROOT / "genespar_project" / "data" / "gene_summaries" / "gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv"
OUTDIR = ROOT / "genespar_project" / "data" / "gene_summaries" / "embedding_inputs"
OUT_TSV = OUTDIR / "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept.tsv"
OUT_JSON = OUTDIR / "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_metadata.json"


def group_name(row: dict[str, str]) -> str:
    old = row["genePT_collected_summary_text"]
    new = row["geneSPAR_collected_2026_summary_text"]
    if old and new and old == new:
        return "both_summary_identical_texts"
    if not old and new:
        return "genePT_empty_geneSPAR_2026_summary"
    if old and new and old != new:
        return "both_summary_different_texts"
    if old and not new:
        return "excluded_genePT_summary_geneSPAR_2026_empty"
    return "excluded_both_empty_symbol_only"


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    out_rows: list[dict[str, str]] = []
    counts: dict[str, int] = {}
    with IN_TSV.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            group = group_name(row)
            counts[group] = counts.get(group, 0) + 1
            if group.startswith("excluded_"):
                continue
            text = row["geneSPAR_collected_2026_summary_text"]
            out_rows.append(
                {
                    "gene_name": row["gene_name"],
                    "embedding_text_summary_only": text,
                    "embedding_text_gene_symbol_plus_summary": f"Gene Symbol {row['gene_name']} {text}",
                    "source_group": group,
                    "genePT_collected_summary_text": row["genePT_collected_summary_text"],
                    "geneSPAR_collected_2026_summary_text": text,
                    "geneSPAR_collected_2026_summary_length_chars_cleaned": row["geneSPAR_collected_2026_summary_length_chars_cleaned"],
                }
            )

    fieldnames = [
        "gene_name",
        "embedding_text_summary_only",
        "embedding_text_gene_symbol_plus_summary",
        "source_group",
        "genePT_collected_summary_text",
        "geneSPAR_collected_2026_summary_text",
        "geneSPAR_collected_2026_summary_length_chars_cleaned",
    ]
    with OUT_TSV.open("w", newline="") as f:
        writer = csv.DictWriter(f, delimiter="\t", fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(out_rows)

    metadata = {
        "input_tsv": str(IN_TSV),
        "output_tsv": str(OUT_TSV),
        "n_output_genes": len(out_rows),
        "counts_all_groups": counts,
        "embedding_text_column_recommended": "embedding_text_summary_only",
        "alternate_genePT_style_text_column": "embedding_text_gene_symbol_plus_summary",
        "citation_parentheticals": "kept",
        "terminal_provider_date_suffixes": "removed upstream in cleaned comparison table",
        "alias_rescue_task007": "not used in this branch; the 202 genePT-summary/new2026-empty genes remain excluded",
    }
    OUT_JSON.write_text(json.dumps(metadata, indent=2))
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
