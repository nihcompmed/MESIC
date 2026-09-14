#!/usr/bin/env python3
"""Build the frozen Step01 PubMedBERT input from the Step00 source tables."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import shutil
from pathlib import Path


COMPARISON_TSV_NAME = (
    "gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv"
)
DEFAULT_COMPARISON_TSV = Path(
    "results/step00_ncbi_summary_sources/"
    "gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv.gz"
)
DEFAULT_SUPPLEMENTAL_COMPARISON_TSV = Path(
    "supplemental_data/ncbi_summary_pubmedbert_input/data/"
    "02_cleaned_genept_vs_july2026_ncbi_summary_comparison_n33703.tsv.gz"
)
DEFAULT_GENE_UNIVERSE = Path(
    "results/step00_ncbi_summary_sources/gene_universe_n33703_symbols.txt"
)
DEFAULT_GENEPT_JSON = Path(
    "supplemental_data/ncbi_summary_pubmedbert_input/data/"
    "00_genept_released_ncbi_summary_snapshot_n33703.json.gz"
)
DEFAULT_OUTPUT_DIR = Path("results/step01_ncbi_summary_pubmedbert_input")

EXPECTED_GROUP_COUNTS = {
    "both_have_summary_identical_texts": 15029,
    "genePT_empty_geneSPAR_2026_summary": 1397,
    "both_have_summary_different_texts": 5362,
    "genePT_summary_geneSPAR_2026_empty": 202,
    "both_empty_symbol_only": 11713,
}
EXPECTED_TOTAL_ROWS = 33703
EXPECTED_FINAL_ROWS = 21788
EXPECTED_CHANGED_ROWS = 43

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

GROUP_INFO = {
    "both_have_summary_identical_texts": {
        "filename": "n15029_both-summary-identical-texts.tsv",
        "source_group": "both_summary_identical_texts",
        "include": True,
        "description": "Both GenePT-collected and MESIC-collected-2026 have non-empty summaries, and the cleaned texts are identical.",
    },
    "genePT_empty_geneSPAR_2026_summary": {
        "filename": "n01397_genePT-empty-new2026-summary.tsv",
        "source_group": "genePT_empty_geneSPAR_2026_summary",
        "include": True,
        "description": "GenePT-collected is empty, but MESIC-collected-2026 has a non-empty summary.",
    },
    "both_have_summary_different_texts": {
        "filename": "n05362_both-summary-different-texts.tsv",
        "source_group": "both_summary_different_texts",
        "include": True,
        "description": "Both have non-empty summaries, but the cleaned texts differ.",
    },
    "genePT_summary_geneSPAR_2026_empty": {
        "filename": "n00202_genePT-summary-new2026-empty.tsv",
        "source_group": "excluded_genePT_summary_geneSPAR_2026_empty",
        "include": False,
        "description": "GenePT-collected has a non-empty summary, but MESIC-collected-2026 is empty.",
    },
    "both_empty_symbol_only": {
        "filename": "n11713_both-empty-symbol-only.tsv",
        "source_group": "excluded_both_empty_symbol_only",
        "include": False,
        "description": "Both GenePT-collected and MESIC-collected-2026 are empty or symbol-only.",
    },
}

FINAL_TSV_NAME = (
    "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_"
    "citations-kept_external-download-cleaned.tsv"
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_symbols(path: Path) -> list[str]:
    return path.read_text().splitlines()


def read_genept_symbols(path: Path) -> list[str]:
    if path.suffix == ".gz":
        with gzip.open(path, "rt") as handle:
            payload = json.load(handle)
    else:
        payload = json.loads(path.read_text())
    if not isinstance(payload, dict):
        raise TypeError("Expected GenePT JSON to map gene symbols to text.")
    return list(payload.keys())


def materialize_text_input(source: Path, destination: Path) -> Path:
    if source.resolve() == destination.resolve():
        return destination

    destination.parent.mkdir(parents=True, exist_ok=True)
    if source.suffix == ".gz":
        with gzip.open(source, "rb") as src, destination.open("wb") as dst:
            shutil.copyfileobj(src, dst)
    else:
        shutil.copyfile(source, destination)
    return destination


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


def classify_row(row: dict[str, str]) -> str:
    old = row["genePT_collected_summary_text"]
    new = row["geneSPAR_collected_2026_summary_text"]
    if old and new and old == new:
        return "both_have_summary_identical_texts"
    if not old and new:
        return "genePT_empty_geneSPAR_2026_summary"
    if old and new and old != new:
        return "both_have_summary_different_texts"
    if old and not new:
        return "genePT_summary_geneSPAR_2026_empty"
    return "both_empty_symbol_only"


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, delimiter="\t", fieldnames=fieldnames, lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--comparison-tsv", type=Path, default=DEFAULT_COMPARISON_TSV)
    parser.add_argument("--gene-universe", type=Path, default=DEFAULT_GENE_UNIVERSE)
    parser.add_argument("--genept-json", type=Path, default=DEFAULT_GENEPT_JSON)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--expected-total-rows", type=int, default=EXPECTED_TOTAL_ROWS)
    parser.add_argument("--expected-final-rows", type=int, default=EXPECTED_FINAL_ROWS)
    parser.add_argument(
        "--expected-changed-rows", type=int, default=EXPECTED_CHANGED_ROWS
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    output_dir = args.output_dir
    split_dir = output_dir / "split_groups_cleaned_for_embedding"
    materialized_comparison_tsv = output_dir / COMPARISON_TSV_NAME

    comparison_input = args.comparison_tsv
    if not comparison_input.exists() and comparison_input == DEFAULT_COMPARISON_TSV:
        comparison_input = DEFAULT_SUPPLEMENTAL_COMPARISON_TSV

    if not comparison_input.exists():
        raise FileNotFoundError(
            f"Comparison TSV not found: {args.comparison_tsv}. "
            "Run Step00 first, or pass "
            "--comparison-tsv supplemental_data/ncbi_summary_pubmedbert_input/data/"
            "02_cleaned_genept_vs_july2026_ncbi_summary_comparison_n33703.tsv.gz."
        )
    if args.gene_universe.exists():
        universe_symbols = read_symbols(args.gene_universe)
        gene_universe_source = args.gene_universe
        gene_universe_source_type = "step00_symbols_txt"
    else:
        if not args.genept_json.exists():
            raise FileNotFoundError(
                f"Step00 gene universe not found: {args.gene_universe}; "
                f"fallback GenePT JSON not found: {args.genept_json}"
            )
        universe_symbols = read_genept_symbols(args.genept_json)
        gene_universe_source = args.genept_json
        gene_universe_source_type = "supplemental_genept_json"

    comparison_tsv = materialize_text_input(
        comparison_input, materialized_comparison_tsv
    )

    with comparison_tsv.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        comparison_fieldnames = list(reader.fieldnames or [])
        rows = list(reader)

    required_columns = {
        "gene_name",
        "genePT_collected_summary_text",
        "geneSPAR_collected_2026_summary_text",
        "geneSPAR_collected_2026_summary_length_chars_cleaned",
    }
    missing = sorted(required_columns - set(comparison_fieldnames))
    if missing:
        raise ValueError(f"Comparison TSV missing required columns: {missing}")

    if len(rows) != args.expected_total_rows:
        raise ValueError(f"Expected {args.expected_total_rows} rows, observed {len(rows)}")

    comparison_symbols = [row["gene_name"] for row in rows]
    if comparison_symbols != universe_symbols:
        raise ValueError("Comparison table gene order does not match the gene universe.")

    grouped_rows = {group: [] for group in GROUP_INFO}
    final_rows: list[dict[str, str]] = []
    changed_rows: list[dict[str, str]] = []

    for row in rows:
        group = classify_row(row)
        grouped_rows[group].append(row)
        info = GROUP_INFO[group]
        if not info["include"]:
            continue

        gene = row["gene_name"]
        summary = row["geneSPAR_collected_2026_summary_text"]
        output_source_group = info["source_group"]
        original_summary = summary

        if contains_download_text(summary):
            summary = title_only(summary)
            output_source_group = "external_download_cleaned_current_title_only_no_genePT"
            changed_rows.append(
                {
                    "gene_name": gene,
                    "cleaning_method": "current_geneSPAR_title_only_no_genePT",
                    "replacement_summary": summary,
                    "original_embedding_text_summary_only": original_summary,
                    "original_geneSPAR_collected_2026_summary_text": original_summary,
                }
            )

        final_rows.append(
            {
                "gene_name": gene,
                "embedding_text_summary_only": summary,
                "embedding_text_gene_symbol_plus_summary": f"Gene Symbol {gene} {summary}",
                "source_group": output_source_group,
                "genePT_collected_summary_text": row["genePT_collected_summary_text"],
                "geneSPAR_collected_2026_summary_text": summary,
                "geneSPAR_collected_2026_summary_length_chars_cleaned": str(len(summary)),
            }
        )

    group_counts = {group: len(grouped_rows[group]) for group in GROUP_INFO}
    if group_counts != EXPECTED_GROUP_COUNTS:
        raise ValueError(f"Unexpected split-group counts: {group_counts}")
    if len(final_rows) != args.expected_final_rows:
        raise ValueError(
            f"Expected {args.expected_final_rows} final rows, observed {len(final_rows)}"
        )
    if len(changed_rows) != args.expected_changed_rows:
        raise ValueError(
            f"Expected {args.expected_changed_rows} contaminated rows, "
            f"observed {len(changed_rows)}"
        )
    remaining = {
        pattern: sum(
            1 for row in final_rows if pattern in row["embedding_text_summary_only"].lower()
        )
        for pattern in DOWNLOAD_PATTERNS
    }
    if any(remaining.values()):
        raise ValueError(f"External-download boilerplate remains: {remaining}")

    output_dir.mkdir(parents=True, exist_ok=True)
    split_dir.mkdir(parents=True, exist_ok=True)

    for group, info in GROUP_INFO.items():
        write_tsv(split_dir / info["filename"], grouped_rows[group], comparison_fieldnames)

    split_count_rows = [
        {
            "group": group,
            "count": str(group_counts[group]),
            "description": GROUP_INFO[group]["description"],
            "file": str(split_dir / GROUP_INFO[group]["filename"]),
        }
        for group in GROUP_INFO
    ]
    write_tsv(
        split_dir / "gene_summary_split_group_counts.tsv",
        split_count_rows,
        ["group", "count", "description", "file"],
    )
    (split_dir / "gene_summary_split_group_counts.json").write_text(
        json.dumps(
            {
                "source": str(comparison_tsv),
                "n_total": len(rows),
                "groups": split_count_rows,
            },
            indent=2,
        )
        + "\n"
    )

    final_tsv = output_dir / FINAL_TSV_NAME
    final_fieldnames = [
        "gene_name",
        "embedding_text_summary_only",
        "embedding_text_gene_symbol_plus_summary",
        "source_group",
        "genePT_collected_summary_text",
        "geneSPAR_collected_2026_summary_text",
        "geneSPAR_collected_2026_summary_length_chars_cleaned",
    ]
    write_tsv(final_tsv, final_rows, final_fieldnames)

    cleaning_report = output_dir / "external_download_43genes_cleaning_report.tsv"
    write_tsv(
        cleaning_report,
        changed_rows,
        [
            "gene_name",
            "cleaning_method",
            "replacement_summary",
            "original_embedding_text_summary_only",
            "original_geneSPAR_collected_2026_summary_text",
        ],
    )

    metadata_json = output_dir / "step01_ncbi_summary_pubmedbert_input_metadata.json"
    checksums_txt = output_dir / "step01_checksums.sha256"

    output_paths = [
        comparison_input,
        comparison_tsv,
        gene_universe_source,
        final_tsv,
        cleaning_report,
        split_dir / "gene_summary_split_group_counts.tsv",
        split_dir / "gene_summary_split_group_counts.json",
    ] + [split_dir / GROUP_INFO[group]["filename"] for group in GROUP_INFO]

    output_checksums = {str(path): sha256_file(path) for path in output_paths}
    metadata = {
        "step": "step01_ncbi_summary_pubmedbert_input",
        "phase": "frozen_july2026",
        "deterministic_reproduction_policy": "Use the Step00 frozen compressed comparison TSV and Step00 gene universe; generated Step01 result TSVs are materialized locally and are not uploaded as repository source files.",
        "frozen_comparison_input": str(comparison_input),
        "frozen_comparison_input_sha256": sha256_file(comparison_input),
        "comparison_tsv": str(comparison_tsv),
        "comparison_tsv_sha256": sha256_file(comparison_tsv),
        "gene_universe": str(gene_universe_source),
        "gene_universe_source_type": gene_universe_source_type,
        "gene_universe_sha256": sha256_file(gene_universe_source),
        "n_total_comparison_rows": len(rows),
        "split_group_counts": group_counts,
        "n_final_summary_rows": len(final_rows),
        "final_summary_tsv": str(final_tsv),
        "final_summary_tsv_sha256": sha256_file(final_tsv),
        "alias_rescue": "audited historically but not used in this no-alias-rescue final input",
        "external_download_cleaning": {
            "n_changed_rows": len(changed_rows),
            "changed_genes": [row["gene_name"] for row in changed_rows],
            "patterns": DOWNLOAD_PATTERNS,
            "remaining_pattern_counts": remaining,
            "rule": "For contaminated rows, keep only the current NCBI title before the Homo sapiens/Gene ID/download UI metadata. Do not use GenePT fallback text.",
        },
        "outputs": {
            "final_summary_tsv": str(final_tsv),
            "cleaning_report": str(cleaning_report),
            "split_group_dir": str(split_dir),
            "metadata_json": str(metadata_json),
            "checksums_txt": str(checksums_txt),
        },
        "output_checksums": output_checksums,
    }
    metadata_json.write_text(json.dumps(metadata, indent=2) + "\n")

    checksum_rows = [(sha256_file(path), str(path)) for path in output_paths]
    checksum_rows.append((sha256_file(metadata_json), str(metadata_json)))
    checksums_txt.write_text(
        "".join(f"{checksum}  {path}\n" for checksum, path in checksum_rows)
    )

    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
