#!/usr/bin/env python3
"""Build a current NCBI FTP summary audit for the GenePT gene universe.

This is a current-data drift audit, not the deterministic paper input. It maps
the 33,703 GenePT symbols to the current NCBI human gene_info file by exact
official symbol, joins current gene_summary text by GeneID, applies the same
terminal-provider cleaning used by the frozen Step00/Step01 path, and compares
the result with the frozen July 2026 paper inputs. Step01 owns construction of
PubMedBERT input TSVs from these source/audit tables.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path


DEFAULT_RELEASED_JSON = Path(
    "supplemental_data/ncbi_summary_pubmedbert_input/data/"
    "00_genept_released_ncbi_summary_snapshot_n33703.json.gz"
)
DEFAULT_FROZEN_COMPARISON = Path(
    "supplemental_data/ncbi_summary_pubmedbert_input/data/"
    "02_cleaned_genept_vs_july2026_ncbi_summary_comparison_n33703.tsv.gz"
)
DEFAULT_FROZEN_FINAL = Path(
    "supplemental_data/ncbi_summary_pubmedbert_input/data/"
    "03_pubmedbert_ncbi_summary_input_n21788.tsv.gz"
)
DEFAULT_OUTPUT_DIR = Path("results/step00_ncbi_summary_sources/current_ftp")
DEFAULT_RAW_DIR = DEFAULT_OUTPUT_DIR / "raw_downloads"
DEFAULT_GENE_SUMMARY = DEFAULT_RAW_DIR / "gene_summary.gz"
DEFAULT_GENE_INFO = DEFAULT_RAW_DIR / "Homo_sapiens.gene_info.gz"
DEFAULT_GENE_SUMMARY_URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_summary.gz"
DEFAULT_GENE_INFO_URL = (
    "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/"
    "Homo_sapiens.gene_info.gz"
)
EXPECTED_GENEPT_COUNT = 33703

PROVENANCE_SUFFIX_RE = re.compile(
    r"\s*\[(?:provided|supplied|Source|source|based on|modified from)[^\]]*\]\s*$",
    flags=re.IGNORECASE,
)
TRAILING_GENE_PAGE_RE = re.compile(
    r"\s+Gene page\s+Transcripts and proteins table\s*$",
    flags=re.IGNORECASE,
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


def read_json_maybe_gzip(path: Path) -> object:
    if path.suffix == ".gz":
        with gzip.open(path, "rt") as handle:
            return json.load(handle)
    with path.open() as handle:
        return json.load(handle)


def norm(text: object) -> str:
    return " ".join(str(text).split())


def summary_body(gene: str, text: object) -> str:
    text = norm(text)
    prefix = f"Gene Symbol {gene}"
    if text == prefix:
        return ""
    if text.startswith(prefix + " "):
        return text[len(prefix) :].strip()
    return text


def clean_for_embedding(text: object) -> str:
    text = norm(text)
    text = TRAILING_GENE_PAGE_RE.sub("", text).strip()
    previous = None
    while previous != text:
        previous = text
        text = PROVENANCE_SUFFIX_RE.sub("", text).strip()
    return text


def read_gene_info_by_symbol(path: Path) -> dict[str, list[dict[str, str]]]:
    by_symbol: dict[str, list[dict[str, str]]] = defaultdict(list)
    with open_text_maybe_gzip(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"#tax_id", "GeneID", "Symbol", "description", "type_of_gene"}
        missing = sorted(required - set(reader.fieldnames or []))
        if missing:
            raise ValueError(f"gene_info file missing columns: {missing}")
        for row in reader:
            if row.get("#tax_id") == "9606":
                by_symbol[row.get("Symbol", "")].append(row)
    return by_symbol


def read_gene_summary_by_geneid(path: Path) -> dict[str, list[dict[str, str]]]:
    by_geneid: dict[str, list[dict[str, str]]] = defaultdict(list)
    with open_text_maybe_gzip(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"#tax_id", "GeneID", "Source", "Summary"}
        missing = sorted(required - set(reader.fieldnames or []))
        if missing:
            raise ValueError(f"gene_summary file missing columns: {missing}")
        for row in reader:
            if row.get("#tax_id") == "9606":
                by_geneid[row.get("GeneID", "")].append(row)
    return by_geneid


def choose_gene_info_match(
    gene: str, by_symbol: dict[str, list[dict[str, str]]]
) -> tuple[str, dict[str, str] | None]:
    matches = by_symbol.get(gene, [])
    if len(matches) == 1:
        return "exact_symbol_unique", matches[0]
    if len(matches) > 1:
        chosen = sorted(
            matches,
            key=lambda row: (
                int(row["GeneID"]) if row.get("GeneID", "").isdigit() else 10**18
            ),
        )[0]
        return "exact_symbol_multiple_chose_lowest_geneid", chosen
    return "no_exact_symbol_match", None


def choose_summary(rows: list[dict[str, str]]) -> tuple[str, str]:
    if not rows:
        return "", ""
    for row in rows:
        if row.get("Source") == "RefSeq":
            return row.get("Summary", ""), row.get("Source", "")
    row = rows[0]
    return row.get("Summary", ""), row.get("Source", "")


def source_group(genept_summary: str, current_summary: str) -> str:
    if genept_summary and current_summary and genept_summary == current_summary:
        return "both_summary_identical_texts"
    if genept_summary and current_summary:
        return "both_summary_different_texts"
    if not genept_summary and current_summary:
        return "genePT_empty_current_ncbi_summary"
    if genept_summary and not current_summary:
        return "excluded_genePT_summary_current_ncbi_empty"
    return "excluded_both_empty_symbol_only"


def frozen_final_category(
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


def safe_fraction(numerator: int, denominator: int) -> float | None:
    if denominator == 0:
        return None
    return numerator / denominator


def read_frozen_2026_comparison(path: Path) -> dict[str, str]:
    frozen: dict[str, str] = {}
    with open_text_maybe_gzip(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"gene_name", "geneSPAR_collected_2026_summary_text"}
        missing = sorted(required - set(reader.fieldnames or []))
        if missing:
            raise ValueError(f"Frozen comparison file missing columns: {missing}")
        for row in reader:
            frozen[row["gene_name"]] = row["geneSPAR_collected_2026_summary_text"]
    return frozen


def read_frozen_final(path: Path) -> dict[str, str]:
    frozen: dict[str, str] = {}
    with open_text_maybe_gzip(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"gene_name", "embedding_text_summary_only"}
        missing = sorted(required - set(reader.fieldnames or []))
        if missing:
            raise ValueError(f"Frozen final file missing columns: {missing}")
        for row in reader:
            frozen[row["gene_name"]] = row["embedding_text_summary_only"]
    return frozen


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
    parser.add_argument("--genept-json", type=Path, default=DEFAULT_RELEASED_JSON)
    parser.add_argument("--gene-info", type=Path, default=DEFAULT_GENE_INFO)
    parser.add_argument("--gene-summary", type=Path, default=DEFAULT_GENE_SUMMARY)
    parser.add_argument("--gene-info-url", default=DEFAULT_GENE_INFO_URL)
    parser.add_argument("--gene-summary-url", default=DEFAULT_GENE_SUMMARY_URL)
    parser.add_argument(
        "--frozen-comparison", type=Path, default=DEFAULT_FROZEN_COMPARISON
    )
    parser.add_argument("--frozen-final", type=Path, default=DEFAULT_FROZEN_FINAL)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--run-date", default=date.today().isoformat())
    parser.add_argument(
        "--expected-genept-count", type=int, default=EXPECTED_GENEPT_COUNT
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    for path in [
        args.genept_json,
        args.gene_info,
        args.gene_summary,
        args.frozen_comparison,
        args.frozen_final,
    ]:
        if not path.exists():
            raise FileNotFoundError(f"Required input not found: {path}")

    released = read_json_maybe_gzip(args.genept_json)
    if not isinstance(released, dict):
        raise TypeError("Expected GenePT JSON to map gene symbols to text.")
    genes = list(released.keys())
    if len(genes) != args.expected_genept_count:
        raise ValueError(
            f"Expected {args.expected_genept_count} GenePT symbols, got {len(genes)}."
        )

    by_symbol = read_gene_info_by_symbol(args.gene_info)
    summary_by_geneid = read_gene_summary_by_geneid(args.gene_summary)
    frozen_2026 = read_frozen_2026_comparison(args.frozen_comparison)
    frozen_final = read_frozen_final(args.frozen_final)

    current_rows: list[dict[str, object]] = []
    comparison_rows: list[dict[str, object]] = []

    for row_index, gene in enumerate(genes):
        genept_clean = clean_for_embedding(summary_body(gene, released[gene]))
        mapping_status, gene_info = choose_gene_info_match(gene, by_symbol)
        if gene_info is None:
            geneid = ""
            ncbi_symbol = ""
            description = ""
            gene_type = ""
            modification_date = ""
            raw_summary = ""
            summary_source = ""
        else:
            geneid = gene_info.get("GeneID", "")
            ncbi_symbol = gene_info.get("Symbol", "")
            description = gene_info.get("description", "")
            gene_type = gene_info.get("type_of_gene", "")
            modification_date = gene_info.get("Modification_date", "")
            raw_summary, summary_source = choose_summary(
                summary_by_geneid.get(geneid, [])
            )

        raw_summary = norm(raw_summary)
        cleaned_summary = clean_for_embedding(raw_summary)
        frozen_2026_summary = frozen_2026.get(gene, "")
        frozen_final_summary = frozen_final.get(gene, "")
        current_source_group = source_group(genept_clean, cleaned_summary)
        current_vs_frozen_final = frozen_final_category(
            gene, cleaned_summary, frozen_final
        )

        current_rows.append(
            {
                "row_index": row_index,
                "gene_name": gene,
                "mapping_status": mapping_status,
                "ncbi_gene_id": geneid,
                "ncbi_symbol": ncbi_symbol,
                "ncbi_gene_description": description,
                "ncbi_gene_type": gene_type,
                "ncbi_gene_info_modification_date": modification_date,
                "summary_source": summary_source,
                "genePT_released_cleaned_has_summary": str(bool(genept_clean)),
                "current_ncbi_ftp_raw_has_summary": str(bool(raw_summary)),
                "current_ncbi_ftp_cleaned_has_summary": str(bool(cleaned_summary)),
                "current_source_group_vs_genePT_released": current_source_group,
                "current_ncbi_ftp_raw_summary_length_chars": len(raw_summary),
                "current_ncbi_ftp_cleaned_summary_length_chars": len(cleaned_summary),
                "current_ncbi_ftp_raw_summary_text": raw_summary,
                "current_ncbi_ftp_cleaned_summary_text": cleaned_summary,
                "genePT_released_cleaned_summary_text": genept_clean,
            }
        )
        comparison_rows.append(
            {
                "row_index": row_index,
                "gene_name": gene,
                "mapping_status": mapping_status,
                "ncbi_gene_id": geneid,
                "current_ftp_cleaned_has_summary": str(bool(cleaned_summary)),
                "genePT_released_has_summary": str(bool(genept_clean)),
                "frozen_2026_has_summary": str(bool(frozen_2026_summary)),
                "frozen_final_embedding_included": str(gene in frozen_final),
                "current_source_group_vs_genePT_released": current_source_group,
                "current_vs_frozen_final_overlap_category": current_vs_frozen_final,
                "current_ftp_cleaned_equals_genePT_released_summary": str(
                    bool(cleaned_summary) and cleaned_summary == genept_clean
                ),
                "current_ftp_cleaned_equals_frozen_2026_summary": str(
                    bool(cleaned_summary)
                    and cleaned_summary == frozen_2026_summary
                ),
                "current_ftp_cleaned_equals_frozen_final_embedding_text": str(
                    gene in frozen_final and cleaned_summary == frozen_final_summary
                ),
                "current_ftp_cleaned_summary_length_chars": len(cleaned_summary),
                "genePT_released_summary_length_chars": len(genept_clean),
                "frozen_2026_summary_length_chars": len(frozen_2026_summary),
                "frozen_final_embedding_length_chars": len(frozen_final_summary),
                "current_ftp_cleaned_summary_text": cleaned_summary,
                "current_ftp_raw_summary_text": raw_summary,
                "genePT_released_summary_text": genept_clean,
                "frozen_2026_summary_text": frozen_2026_summary,
                "frozen_final_embedding_text": frozen_final_summary,
            }
        )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    current_tsv = (
        args.output_dir / "current_ncbi_ftp_gene_summary_exact_symbol_n33703.tsv"
    )
    comparison_tsv = (
        args.output_dir
        / "current_ncbi_ftp_cleaned_vs_frozen_summaries_exact_symbol_n33703.tsv"
    )
    overlap_report_tsv = (
        args.output_dir / "current_ncbi_ftp_nonempty_summary_overlap_report.tsv"
    )
    metadata_json = (
        args.output_dir / "current_ncbi_ftp_exact_symbol_comparison_metadata.json"
    )
    checksums_txt = args.output_dir / "current_ncbi_ftp_checksums.sha256"

    write_tsv(current_tsv, current_rows, list(current_rows[0]))
    write_tsv(comparison_tsv, comparison_rows, list(comparison_rows[0]))

    current_nonempty_genes = {
        str(row["gene_name"])
        for row in current_rows
        if row["current_ncbi_ftp_cleaned_has_summary"] == "True"
    }
    frozen_final_genes = set(frozen_final)
    overlap_genes = current_nonempty_genes & frozen_final_genes
    union_genes = current_nonempty_genes | frozen_final_genes
    status_counts = Counter(row["mapping_status"] for row in current_rows)
    current_source_group_counts = Counter(
        row["current_source_group_vs_genePT_released"]
        for row in current_rows
        if row["current_ncbi_ftp_cleaned_has_summary"] == "True"
    )
    frozen_final_category_counts = Counter(
        row["current_vs_frozen_final_overlap_category"] for row in comparison_rows
    )
    category_counts = {
        "both_empty": 0,
        "current_only": 0,
        "frozen_2026_only": 0,
        "both_nonempty_equal": 0,
        "both_nonempty_different": 0,
    }
    for row in comparison_rows:
        current_has = row["current_ftp_cleaned_has_summary"] == "True"
        frozen_has = row["frozen_2026_has_summary"] == "True"
        equal = row["current_ftp_cleaned_equals_frozen_2026_summary"] == "True"
        if current_has and frozen_has and equal:
            category_counts["both_nonempty_equal"] += 1
        elif current_has and frozen_has:
            category_counts["both_nonempty_different"] += 1
        elif current_has:
            category_counts["current_only"] += 1
        elif frozen_has:
            category_counts["frozen_2026_only"] += 1
        else:
            category_counts["both_empty"] += 1

    n_overlap_identical_text = frozen_final_category_counts[
        "current_and_frozen_final_identical_text"
    ]
    n_overlap_different_text = frozen_final_category_counts[
        "current_and_frozen_final_different_text"
    ]
    overlap_summary = {
        "n_current_nonempty_summary_rows": len(current_nonempty_genes),
        "n_frozen_final_pubmedbert_input_rows": len(frozen_final),
        "n_overlap_genes": len(overlap_genes),
        "n_union_genes": len(union_genes),
        "n_current_only_not_in_frozen_final": len(
            current_nonempty_genes - frozen_final_genes
        ),
        "n_frozen_final_missing_from_current": len(
            frozen_final_genes - current_nonempty_genes
        ),
        "n_overlap_identical_text": n_overlap_identical_text,
        "n_overlap_different_text": n_overlap_different_text,
        "fraction_frozen_final_genes_recovered_by_current": safe_fraction(
            len(overlap_genes), len(frozen_final)
        ),
        "fraction_current_genes_found_in_frozen_final": safe_fraction(
            len(overlap_genes), len(current_nonempty_genes)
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
    overlap_report_rows = [
        {"metric": key, "value": "" if value is None else value}
        for key, value in overlap_summary.items()
    ]
    write_tsv(overlap_report_tsv, overlap_report_rows, ["metric", "value"])

    summary_counts = {
        "n_genept_universe": len(genes),
        "n_current_exact_symbol_mapped": sum(
            str(row["mapping_status"]).startswith("exact_symbol")
            for row in current_rows
        ),
        "n_no_exact_symbol_match": status_counts.get("no_exact_symbol_match", 0),
        "n_current_ftp_cleaned_has_summary": len(current_nonempty_genes),
        "n_frozen_2026_has_summary": sum(
            bool(frozen_2026.get(gene, "")) for gene in genes
        ),
        "n_frozen_final_embedding_rows": len(frozen_final),
        "n_current_nonempty_summary_genes_overlap_frozen_final": len(overlap_genes),
        "n_current_nonempty_summary_not_in_frozen_final": len(
            current_nonempty_genes - frozen_final_genes
        ),
        "n_frozen_final_missing_from_current_nonempty_summary": len(
            frozen_final_genes - current_nonempty_genes
        ),
        "n_current_cleaned_equals_frozen_final_text": sum(
            row["gene_name"] in frozen_final
            and row["current_ncbi_ftp_cleaned_summary_text"]
            == frozen_final[row["gene_name"]]
            for row in current_rows
        ),
    }

    metadata = {
        "run_date": args.run_date,
        "method": (
            "NCBI FTP current snapshot with exact symbol matching and Step00 "
            "terminal-provider cleaning."
        ),
        "no_alias_rescue_primary": True,
        "cleaning_rules": [
            "Normalize whitespace.",
            "Remove trailing Gene page Transcripts and proteins table boilerplate.",
            (
                "Remove terminal bracketed provider/source/date suffixes only at "
                "the end of the summary."
            ),
        ],
        "raw_downloads": {
            "gene_summary_gz": str(args.gene_summary),
            "gene_summary_url": args.gene_summary_url,
            "gene_summary_gz_sha256": sha256_file(args.gene_summary),
            "homo_sapiens_gene_info_gz": str(args.gene_info),
            "homo_sapiens_gene_info_url": args.gene_info_url,
            "homo_sapiens_gene_info_gz_sha256": sha256_file(args.gene_info),
        },
        "inputs": {
            "genept_released_json": str(args.genept_json),
            "genept_released_json_sha256": sha256_file(args.genept_json),
            "frozen_2026_comparison_tsv_gz": str(args.frozen_comparison),
            "frozen_2026_comparison_tsv_gz_sha256": sha256_file(
                args.frozen_comparison
            ),
            "frozen_final_pubmedbert_input_tsv_gz": str(args.frozen_final),
            "frozen_final_pubmedbert_input_tsv_gz_sha256": sha256_file(
                args.frozen_final
            ),
        },
        "mapping_status_counts": dict(status_counts),
        "current_nonempty_summary_source_group_counts": dict(
            current_source_group_counts
        ),
        "current_cleaned_vs_frozen_2026_category_counts": category_counts,
        "current_nonempty_summary_vs_frozen_final_category_counts": dict(
            frozen_final_category_counts
        ),
        "summary_counts": summary_counts,
        "current_nonempty_summary_vs_frozen_final_overlap_summary": overlap_summary,
        "step01_current_input_construction": {
            "source_table_for_step01": str(current_tsv),
            "note": (
                "Step00 does not write PubMedBERT input TSVs. Run the Step01 "
                "current FTP builder on this source table to construct the "
                "date-dependent PubMedBERT input."
            ),
        },
        "outputs": {
            "current_gene_summary_tsv": str(current_tsv),
            "current_gene_summary_tsv_sha256": sha256_file(current_tsv),
            "comparison_tsv": str(comparison_tsv),
            "comparison_tsv_sha256": sha256_file(comparison_tsv),
            "overlap_report_tsv": str(overlap_report_tsv),
            "overlap_report_tsv_sha256": sha256_file(overlap_report_tsv),
        },
        "warning": (
            "Current FTP is not the same retrieval method as the historical "
            "July 2026 HTML page collection; use this as a drift/source audit, "
            "not as a byte-identical reproduction claim unless hashes match."
        ),
    }
    metadata_json.write_text(json.dumps(metadata, indent=2) + "\n")

    checksum_rows = [
        (sha256_file(args.gene_summary), str(args.gene_summary)),
        (sha256_file(args.gene_info), str(args.gene_info)),
        (sha256_file(current_tsv), str(current_tsv)),
        (sha256_file(comparison_tsv), str(comparison_tsv)),
        (sha256_file(overlap_report_tsv), str(overlap_report_tsv)),
        (sha256_file(metadata_json), str(metadata_json)),
    ]
    checksums_txt.write_text(
        "".join(f"{checksum}  {path}\n" for checksum, path in checksum_rows)
    )
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
