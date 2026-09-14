#!/usr/bin/env python3
"""Build clean GenePT-vs-GeneSPAR gene summary comparison tables.

The source comparison table is the task006 post-rescue comparison. This script
keeps one raw table with provenance suffixes intact and one cleaned table for
embedding inputs where terminal provider/date boilerplate is removed.
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SOURCE_TSV = (
    ROOT
    / "GeneSPARbiowulf"
    / "biowulf20260707_task006"
    / "results"
    / "ncbi_rescrape_task006_rescue"
    / "summary"
    / "ncbi_task006_rescued_current_vs_genept_released_all_genes.tsv"
)
OUTDIR = ROOT / "genespar_project" / "data" / "gene_summaries"
RAW_OUT = OUTDIR / "gene_summary_comparison_genePT_vs_geneSPAR_2026_raw.tsv"
CLEAN_OUT = OUTDIR / "gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv"
META_OUT = OUTDIR / "gene_summary_comparison_genePT_vs_geneSPAR_2026_metadata.json"


PROVENANCE_SUFFIX_RE = re.compile(
    r"\s*\[(?:provided|supplied|Source|source|based on|modified from)[^\]]*\]\s*$",
    flags=re.IGNORECASE,
)
TRAILING_GENE_PAGE_RE = re.compile(
    r"\s+Gene page\s+Transcripts and proteins table\s*$",
    flags=re.IGNORECASE,
)


def norm(text: str) -> str:
    return " ".join(str(text).split())


def summary_body(gene: str, text: str) -> str:
    text = norm(text)
    prefix = f"Gene Symbol {gene}"
    if text == prefix:
        return ""
    if text.startswith(prefix + " "):
        return text[len(prefix) :].strip()
    return text


def clean_for_embedding(text: str) -> str:
    text = norm(text)
    text = TRAILING_GENE_PAGE_RE.sub("", text).strip()
    # Some summaries have more than one terminal provider bracket.
    previous = None
    while previous != text:
        previous = text
        text = PROVENANCE_SUFFIX_RE.sub("", text).strip()
    return text


def bool_from_source(value: str) -> bool:
    return str(value).strip().lower() == "true"


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, delimiter="\t", fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fieldnames})


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    raw_rows: list[dict[str, object]] = []
    clean_rows: list[dict[str, object]] = []

    with SOURCE_TSV.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            gene = row["gene"]
            genept_raw = summary_body(gene, row["released_text"])
            genespar_raw = summary_body(gene, row["current_text"])
            genept_clean = clean_for_embedding(genept_raw)
            genespar_clean = clean_for_embedding(genespar_raw)

            base = {
                "gene_name": gene,
                "genePT_collected_has_summary": bool(genept_raw),
                "geneSPAR_collected_2026_has_summary": bool(genespar_raw),
                "both_have_summary": bool(genept_raw) and bool(genespar_raw),
                "genePT_only_has_summary": bool(genept_raw) and not bool(genespar_raw),
                "geneSPAR_2026_only_has_summary": bool(genespar_raw) and not bool(genept_raw),
                "neither_has_summary": not bool(genept_raw) and not bool(genespar_raw),
                "genePT_collected_summary_length_chars_raw": len(genept_raw),
                "geneSPAR_collected_2026_summary_length_chars_raw": len(genespar_raw),
                "genePT_collected_summary_length_chars_cleaned": len(genept_clean),
                "geneSPAR_collected_2026_summary_length_chars_cleaned": len(genespar_clean),
                "genePT_vs_geneSPAR_2026_cleaned_summary_equal": genept_clean == genespar_clean,
                "task006_present_current": bool_from_source(row["present_current"]),
                "task006_current_has_ui_pollution": bool_from_source(row["current_has_ui_pollution"]),
            }
            raw_rows.append(
                {
                    "gene_name": gene,
                    "genePT_collected_summary_text": genept_raw,
                    "geneSPAR_collected_2026_summary_text": genespar_raw,
                    **base,
                }
            )
            clean_rows.append(
                {
                    "gene_name": gene,
                    "genePT_collected_summary_text": genept_clean,
                    "geneSPAR_collected_2026_summary_text": genespar_clean,
                    **base,
                }
            )

    fieldnames = [
        "gene_name",
        "genePT_collected_summary_text",
        "geneSPAR_collected_2026_summary_text",
        "genePT_collected_has_summary",
        "geneSPAR_collected_2026_has_summary",
        "both_have_summary",
        "genePT_only_has_summary",
        "geneSPAR_2026_only_has_summary",
        "neither_has_summary",
        "genePT_collected_summary_length_chars_raw",
        "geneSPAR_collected_2026_summary_length_chars_raw",
        "genePT_collected_summary_length_chars_cleaned",
        "geneSPAR_collected_2026_summary_length_chars_cleaned",
        "genePT_vs_geneSPAR_2026_cleaned_summary_equal",
        "task006_present_current",
        "task006_current_has_ui_pollution",
    ]
    write_tsv(RAW_OUT, raw_rows, fieldnames)
    write_tsv(CLEAN_OUT, clean_rows, fieldnames)

    summary = {
        "source_tsv": str(SOURCE_TSV),
        "raw_output_tsv": str(RAW_OUT),
        "cleaned_for_embedding_output_tsv": str(CLEAN_OUT),
        "n_genes": len(clean_rows),
        "n_genePT_collected_has_summary": sum(bool(r["genePT_collected_has_summary"]) for r in clean_rows),
        "n_geneSPAR_collected_2026_has_summary": sum(bool(r["geneSPAR_collected_2026_has_summary"]) for r in clean_rows),
        "n_both_have_summary": sum(bool(r["both_have_summary"]) for r in clean_rows),
        "n_genePT_only_has_summary": sum(bool(r["genePT_only_has_summary"]) for r in clean_rows),
        "n_geneSPAR_2026_only_has_summary": sum(bool(r["geneSPAR_2026_only_has_summary"]) for r in clean_rows),
        "n_neither_has_summary": sum(bool(r["neither_has_summary"]) for r in clean_rows),
        "cleaning_rules": [
            "Removed leading 'Gene Symbol <gene>' prefix from both summary columns.",
            "Cleaned-for-embedding table removes terminal bracketed provider/date provenance, e.g. '[provided by RefSeq, Jul 2008]'.",
            "Cleaned-for-embedding table removes trailing 'Gene page Transcripts and proteins table' boilerplate.",
            "Raw table keeps provider/date provenance after the leading gene-symbol prefix is removed.",
        ],
    }
    META_OUT.write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
