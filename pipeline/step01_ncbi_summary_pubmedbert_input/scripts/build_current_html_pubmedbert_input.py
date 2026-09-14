#!/usr/bin/env python3
"""Build a PubMedBERT input TSV from a live current-NCBI collection.

This applies the same row-selection policy used for the paper input, but to a
new current-NCBI collection. The output is not expected to be byte-identical to
the July 2026 paper input unless NCBI content and mapping are unchanged.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
from pathlib import Path


DEFAULT_RELEASED_JSON = Path(
    "supplemental_data/ncbi_summary_pubmedbert_input/data/"
    "00_genept_released_ncbi_summary_snapshot_n33703.json.gz"
)
DEFAULT_CURRENT_TSV = Path(
    "results/step00_ncbi_summary_sources/current_redownload/summary/"
    "current_ncbi_summary_redownload_rows.tsv"
)
DEFAULT_OUTDIR = Path(
    "results/step01_ncbi_summary_pubmedbert_input/current_redownload"
)

PROVENANCE_SUFFIX_RE = re.compile(
    r"\s*\[(?:provided|supplied|Source|source|based on|modified from)[^\]]*\]\s*$",
    flags=re.IGNORECASE,
)
TRAILING_GENE_PAGE_RE = re.compile(
    r"\s+Gene page\s+Transcripts and proteins table\s*$",
    flags=re.IGNORECASE,
)
TITLE_RE = re.compile(
    r"\s+\[\s*Homo sapiens \(human\)\s*\]\s+Gene ID:.*$",
    flags=re.IGNORECASE,
)
DOWNLOAD_PATTERNS = (
    "your package will include",
    "download datasets",
    "file name download summary",
    "tsv and jsonl",
    "gene sequences (fasta)",
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_json_maybe_gzip(path: Path) -> object:
    if path.suffix == ".gz":
        with gzip.open(path, "rt") as handle:
            return json.load(handle)
    with path.open() as handle:
        return json.load(handle)


def normalize_space(text: object) -> str:
    return " ".join(str(text).split())


def summary_body(gene: str, text: object) -> str:
    text = normalize_space(text)
    prefix = f"Gene Symbol {gene}"
    if text == prefix:
        return ""
    if text.startswith(prefix + " "):
        return text[len(prefix) :].strip()
    return text


def clean_for_embedding(text: str) -> str:
    text = normalize_space(text)
    text = TRAILING_GENE_PAGE_RE.sub("", text).strip()
    previous = None
    while previous != text:
        previous = text
        text = PROVENANCE_SUFFIX_RE.sub("", text).strip()
    return text


def contains_download_text(text: str) -> bool:
    low = text.lower()
    return any(pattern in low for pattern in DOWNLOAD_PATTERNS)


def title_only(text: str) -> str:
    cleaned = TITLE_RE.sub("", text).strip()
    if cleaned == text.strip():
        raise ValueError(
            "Could not extract title before Homo sapiens/Gene ID marker: "
            f"{text[:160]}"
        )
    return cleaned


def group_name(genept_text: str, current_text: str) -> str:
    if genept_text and current_text and genept_text == current_text:
        return "both_summary_identical_texts"
    if not genept_text and current_text:
        return "genePT_empty_current_ncbi_summary"
    if genept_text and current_text and genept_text != current_text:
        return "both_summary_different_texts"
    if genept_text and not current_text:
        return "excluded_genePT_summary_current_ncbi_empty"
    return "excluded_both_empty_symbol_only"


def read_current_rows(path: Path) -> dict[str, dict[str, str]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"gene_name", "current_text"}
        missing = sorted(required - set(reader.fieldnames or []))
        if missing:
            raise ValueError(f"Current NCBI TSV missing columns: {missing}")
        return {row["gene_name"]: row for row in reader}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--released-json", type=Path, default=DEFAULT_RELEASED_JSON)
    parser.add_argument("--current-tsv", type=Path, default=DEFAULT_CURRENT_TSV)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    parser.add_argument(
        "--output-prefix",
        default="current_ncbi_summary_only_no-alias-rescue_citations-kept_external-download-cleaned",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    released = read_json_maybe_gzip(args.released_json)
    if not isinstance(released, dict):
        raise TypeError("Expected released JSON to map gene symbols to text.")
    current_by_gene = read_current_rows(args.current_tsv)

    comparison_rows: list[dict[str, object]] = []
    final_rows: list[dict[str, str]] = []
    changed_rows: list[dict[str, str]] = []
    group_counts: dict[str, int] = {}

    for gene, released_text in released.items():
        current_row = current_by_gene.get(gene, {})
        genept_clean = clean_for_embedding(summary_body(gene, released_text))
        current_clean = clean_for_embedding(summary_body(gene, current_row.get("current_text", "")))
        group = group_name(genept_clean, current_clean)
        group_counts[group] = group_counts.get(group, 0) + 1

        comparison_rows.append(
            {
                "gene_name": gene,
                "genePT_collected_summary_text": genept_clean,
                "current_ncbi_summary_text": current_clean,
                "genePT_collected_has_summary": bool(genept_clean),
                "current_ncbi_has_summary": bool(current_clean),
                "both_have_summary": bool(genept_clean) and bool(current_clean),
                "genePT_only_has_summary": bool(genept_clean) and not bool(current_clean),
                "current_ncbi_only_has_summary": bool(current_clean) and not bool(genept_clean),
                "neither_has_summary": not bool(genept_clean) and not bool(current_clean),
                "genePT_collected_summary_length_chars_cleaned": len(genept_clean),
                "current_ncbi_summary_length_chars_cleaned": len(current_clean),
                "genePT_vs_current_ncbi_cleaned_summary_equal": genept_clean == current_clean,
                "present_current": current_row.get("present_current", "False"),
            }
        )

        if group.startswith("excluded_"):
            continue

        summary = current_clean
        source_group = group
        if contains_download_text(summary):
            original_summary = summary
            summary = title_only(summary)
            source_group = "external_download_cleaned_current_title_only_no_genePT"
            changed_rows.append(
                {
                    "gene_name": gene,
                    "cleaning_method": "current_ncbi_title_only_no_genePT",
                    "replacement_summary": summary,
                    "original_embedding_text_summary_only": original_summary,
                    "original_current_ncbi_summary_text": original_summary,
                }
            )

        final_rows.append(
            {
                "gene_name": gene,
                "embedding_text_summary_only": summary,
                "embedding_text_gene_symbol_plus_summary": f"Gene Symbol {gene} {summary}",
                "source_group": source_group,
                "genePT_collected_summary_text": genept_clean,
                "current_ncbi_summary_text": summary,
                "current_ncbi_summary_length_chars_cleaned": str(len(summary)),
            }
        )

    args.outdir.mkdir(parents=True, exist_ok=True)
    comparison_tsv = args.outdir / f"{args.output_prefix}_comparison.tsv"
    final_tsv = args.outdir / f"n{len(final_rows)}_{args.output_prefix}.tsv"
    cleaning_report = args.outdir / f"n{len(changed_rows):05d}_external_download_cleaning_report.tsv"
    metadata_json = args.outdir / f"n{len(final_rows)}_{args.output_prefix}_metadata.json"

    comparison_fields = [
        "gene_name",
        "genePT_collected_summary_text",
        "current_ncbi_summary_text",
        "genePT_collected_has_summary",
        "current_ncbi_has_summary",
        "both_have_summary",
        "genePT_only_has_summary",
        "current_ncbi_only_has_summary",
        "neither_has_summary",
        "genePT_collected_summary_length_chars_cleaned",
        "current_ncbi_summary_length_chars_cleaned",
        "genePT_vs_current_ncbi_cleaned_summary_equal",
        "present_current",
    ]
    with comparison_tsv.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, delimiter="\t", fieldnames=comparison_fields, lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(comparison_rows)

    final_fields = [
        "gene_name",
        "embedding_text_summary_only",
        "embedding_text_gene_symbol_plus_summary",
        "source_group",
        "genePT_collected_summary_text",
        "current_ncbi_summary_text",
        "current_ncbi_summary_length_chars_cleaned",
    ]
    with final_tsv.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, delimiter="\t", fieldnames=final_fields, lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(final_rows)

    with cleaning_report.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "gene_name",
                "cleaning_method",
                "replacement_summary",
                "original_embedding_text_summary_only",
                "original_current_ncbi_summary_text",
            ],
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(changed_rows)

    metadata = {
        "released_json": str(args.released_json),
        "released_json_sha256": sha256_file(args.released_json),
        "current_tsv": str(args.current_tsv),
        "current_tsv_sha256": sha256_file(args.current_tsv),
        "n_gene_symbols": len(released),
        "n_current_rows": len(current_by_gene),
        "group_counts": group_counts,
        "n_final_summary_rows": len(final_rows),
        "n_external_download_cleaned_rows": len(changed_rows),
        "comparison_tsv": str(comparison_tsv),
        "comparison_tsv_sha256": sha256_file(comparison_tsv),
        "final_tsv": str(final_tsv),
        "final_tsv_sha256": sha256_file(final_tsv),
        "cleaning_report": str(cleaning_report),
        "cleaning_report_sha256": sha256_file(cleaning_report),
        "embedding_text_column_recommended": "embedding_text_summary_only",
        "alternate_genePT_style_text_column": "embedding_text_gene_symbol_plus_summary",
        "warning": (
            "This is a live/current NCBI-derived input and is date-dependent. "
            "Use Step01 frozen inputs for exact reproduction of the paper."
        ),
    }
    metadata_json.write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
