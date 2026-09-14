#!/usr/bin/env python3
"""Build a current NCBI FTP-derived PubMedBERT input from Step00 sources.

Step00 owns source acquisition and source-vs-frozen audits. This Step01 script
owns the model-ready text table. Its output is date-dependent and is not a
byte-identical reproduction target for the paper unless the current NCBI inputs
and resulting checksums happen to match the frozen July 2026 input.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path


DEFAULT_SOURCE_TSV = Path(
    "results/step00_ncbi_summary_sources/current_ftp/"
    "current_ncbi_ftp_gene_summary_exact_symbol_n33703.tsv"
)
DEFAULT_FROZEN_FINAL = Path(
    "supplemental_data/ncbi_summary_pubmedbert_input/data/"
    "03_pubmedbert_ncbi_summary_input_n21788.tsv.gz"
)
DEFAULT_OUTDIR = Path("results/step01_ncbi_summary_pubmedbert_input/current_ftp")
EXPECTED_SOURCE_ROWS = 33703
EXPECTED_FROZEN_ROWS = 21788

SOURCE_REQUIRED_COLUMNS = {
    "gene_name",
    "current_ncbi_ftp_cleaned_summary_text",
    "current_source_group_vs_genePT_released",
    "genePT_released_cleaned_summary_text",
    "mapping_status",
    "ncbi_gene_id",
    "ncbi_symbol",
    "summary_source",
    "ncbi_gene_info_modification_date",
}
FINAL_FIELDS = [
    "gene_name",
    "embedding_text_summary_only",
    "embedding_text_gene_symbol_plus_summary",
    "source_group",
    "genePT_collected_summary_text",
    "current_ncbi_ftp_summary_text",
    "current_ncbi_ftp_summary_length_chars_cleaned",
    "mapping_status",
    "ncbi_gene_id",
    "ncbi_symbol",
    "summary_source",
    "ncbi_gene_info_modification_date",
]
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


def open_text_maybe_gzip(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", newline="")
    return path.open(newline="")


def safe_fraction(numerator: int, denominator: int) -> float | None:
    if denominator == 0:
        return None
    return numerator / denominator


def read_frozen_final(path: Path, expected_rows: int) -> dict[str, str]:
    with open_text_maybe_gzip(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"gene_name", "embedding_text_summary_only"}
        missing = sorted(required - set(reader.fieldnames or []))
        if missing:
            raise ValueError(f"Frozen final file missing columns: {missing}")
        rows = list(reader)
    if len(rows) != expected_rows:
        raise ValueError(f"Expected {expected_rows} frozen rows, observed {len(rows)}")
    return {row["gene_name"]: row["embedding_text_summary_only"] for row in rows}


def read_source_rows(path: Path, expected_rows: int | None) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = sorted(SOURCE_REQUIRED_COLUMNS - set(reader.fieldnames or []))
        if missing:
            raise ValueError(f"Step00 current FTP source table missing columns: {missing}")
        rows = list(reader)
    if expected_rows is not None and len(rows) != expected_rows:
        raise ValueError(f"Expected {expected_rows} Step00 source rows, observed {len(rows)}")
    return rows


def frozen_overlap_category(
    gene: str, current_summary: str, frozen_final: dict[str, str]
) -> str:
    if current_summary and gene in frozen_final:
        if current_summary == frozen_final[gene]:
            return "current_and_frozen_final_identical_text"
        return "current_and_frozen_final_different_text"
    if current_summary:
        return "current_only_not_in_frozen_final"
    if gene in frozen_final:
        return "frozen_final_only_missing_current"
    return "neither_current_nor_frozen_final_input"


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, delimiter="\t", fieldnames=fieldnames, lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-tsv", type=Path, default=DEFAULT_SOURCE_TSV)
    parser.add_argument("--frozen-final", type=Path, default=DEFAULT_FROZEN_FINAL)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    parser.add_argument(
        "--output-prefix", default="current_ncbi_ftp_pubmedbert_input_exact_symbol"
    )
    parser.add_argument(
        "--expected-source-rows", type=int, default=EXPECTED_SOURCE_ROWS
    )
    parser.add_argument(
        "--expected-frozen-rows", type=int, default=EXPECTED_FROZEN_ROWS
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.source_tsv.exists():
        raise FileNotFoundError(f"Step00 source table not found: {args.source_tsv}")
    if not args.frozen_final.exists():
        raise FileNotFoundError(f"Frozen final input not found: {args.frozen_final}")

    source_rows = read_source_rows(args.source_tsv, args.expected_source_rows)
    frozen_final = read_frozen_final(args.frozen_final, args.expected_frozen_rows)

    final_rows: list[dict[str, str]] = []
    for row in source_rows:
        gene = row["gene_name"]
        summary = row["current_ncbi_ftp_cleaned_summary_text"]
        if not summary:
            continue
        final_rows.append(
            {
                "gene_name": gene,
                "embedding_text_summary_only": summary,
                "embedding_text_gene_symbol_plus_summary": f"Gene Symbol {gene} {summary}",
                "source_group": row["current_source_group_vs_genePT_released"],
                "genePT_collected_summary_text": row[
                    "genePT_released_cleaned_summary_text"
                ],
                "current_ncbi_ftp_summary_text": summary,
                "current_ncbi_ftp_summary_length_chars_cleaned": str(len(summary)),
                "mapping_status": row["mapping_status"],
                "ncbi_gene_id": row["ncbi_gene_id"],
                "ncbi_symbol": row["ncbi_symbol"],
                "summary_source": row["summary_source"],
                "ncbi_gene_info_modification_date": row[
                    "ncbi_gene_info_modification_date"
                ],
            }
        )

    genes = [row["gene_name"] for row in final_rows]
    if len(set(genes)) != len(genes):
        raise ValueError("Current FTP PubMedBERT input contains duplicate genes.")
    remaining = {
        pattern: sum(
            1 for row in final_rows if pattern in row["embedding_text_summary_only"].lower()
        )
        for pattern in DOWNLOAD_PATTERNS
    }
    if any(remaining.values()):
        raise ValueError(f"External-download boilerplate remains: {remaining}")

    current_by_gene = {
        row["gene_name"]: row["embedding_text_summary_only"] for row in final_rows
    }
    current_genes = set(current_by_gene)
    frozen_genes = set(frozen_final)
    overlap_genes = current_genes & frozen_genes
    union_genes = current_genes | frozen_genes
    category_counts = Counter(
        frozen_overlap_category(
            row["gene_name"], row["embedding_text_summary_only"], frozen_final
        )
        for row in final_rows
    )
    category_counts.update(
        Counter(
            {
                "frozen_final_only_missing_current": len(
                    frozen_genes - current_genes
                )
            }
        )
    )
    n_overlap_identical_text = sum(
        current_by_gene[gene] == frozen_final[gene] for gene in overlap_genes
    )
    n_overlap_different_text = len(overlap_genes) - n_overlap_identical_text
    overlap_summary = {
        "n_current_pubmedbert_input_rows": len(final_rows),
        "n_frozen_final_pubmedbert_input_rows": len(frozen_final),
        "n_overlap_genes": len(overlap_genes),
        "n_union_genes": len(union_genes),
        "n_current_only_not_in_frozen_final": len(current_genes - frozen_genes),
        "n_frozen_final_missing_from_current": len(frozen_genes - current_genes),
        "n_overlap_identical_text": n_overlap_identical_text,
        "n_overlap_different_text": n_overlap_different_text,
        "fraction_frozen_final_genes_recovered_by_current": safe_fraction(
            len(overlap_genes), len(frozen_final)
        ),
        "fraction_current_genes_found_in_frozen_final": safe_fraction(
            len(overlap_genes), len(current_genes)
        ),
        "jaccard_current_vs_frozen_final_gene_sets": safe_fraction(
            len(overlap_genes), len(union_genes)
        ),
        "fraction_overlap_genes_with_identical_text": safe_fraction(
            n_overlap_identical_text, len(overlap_genes)
        ),
        "fraction_frozen_final_rows_with_identical_text": safe_fraction(
            n_overlap_identical_text, len(frozen_final)
        ),
    }

    args.outdir.mkdir(parents=True, exist_ok=True)
    final_tsv = args.outdir / f"n{len(final_rows)}_{args.output_prefix}.tsv"
    overlap_report_tsv = args.outdir / "current_ncbi_ftp_pubmedbert_input_overlap_report.tsv"
    metadata_json = args.outdir / "current_ncbi_ftp_pubmedbert_input_metadata.json"
    checksums_txt = args.outdir / "current_ncbi_ftp_pubmedbert_input_checksums.sha256"

    write_tsv(final_tsv, final_rows, FINAL_FIELDS)
    write_tsv(
        overlap_report_tsv,
        [
            {"metric": key, "value": "" if value is None else value}
            for key, value in overlap_summary.items()
        ],
        ["metric", "value"],
    )

    source_group_counts = Counter(row["source_group"] for row in final_rows)
    mapping_status_counts = Counter(row["mapping_status"] for row in final_rows)
    metadata = {
        "step": "step01_ncbi_summary_pubmedbert_input",
        "phase": "current_ncbi_ftp",
        "source_step00_current_ftp_tsv": str(args.source_tsv),
        "source_step00_current_ftp_tsv_sha256": sha256_file(args.source_tsv),
        "frozen_final_pubmedbert_input_tsv_gz": str(args.frozen_final),
        "frozen_final_pubmedbert_input_tsv_gz_sha256": sha256_file(
            args.frozen_final
        ),
        "n_step00_source_rows": len(source_rows),
        "n_current_pubmedbert_input_rows": len(final_rows),
        "source_group_counts": dict(sorted(source_group_counts.items())),
        "mapping_status_counts": dict(sorted(mapping_status_counts.items())),
        "current_vs_frozen_final_category_counts": dict(sorted(category_counts.items())),
        "current_vs_frozen_final_overlap_summary": overlap_summary,
        "remaining_external_download_pattern_counts": remaining,
        "outputs": {
            "final_tsv": str(final_tsv),
            "overlap_report_tsv": str(overlap_report_tsv),
            "metadata_json": str(metadata_json),
            "checksums_txt": str(checksums_txt),
        },
        "output_checksums": {
            "final_tsv_sha256": sha256_file(final_tsv),
            "overlap_report_tsv_sha256": sha256_file(overlap_report_tsv),
        },
        "warning": (
            "This is a current NCBI FTP-derived Step01 input. Use the frozen "
            "Step01 input for exact paper reproduction."
        ),
    }
    metadata_json.write_text(json.dumps(metadata, indent=2) + "\n")

    checksum_rows = [
        (sha256_file(args.source_tsv), str(args.source_tsv)),
        (sha256_file(args.frozen_final), str(args.frozen_final)),
        (sha256_file(final_tsv), str(final_tsv)),
        (sha256_file(overlap_report_tsv), str(overlap_report_tsv)),
        (sha256_file(metadata_json), str(metadata_json)),
    ]
    checksums_txt.write_text(
        "".join(f"{checksum}  {path}\n" for checksum, path in checksum_rows)
    )
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
