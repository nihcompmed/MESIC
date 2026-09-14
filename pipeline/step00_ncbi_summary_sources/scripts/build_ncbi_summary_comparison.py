#!/usr/bin/env python3
"""Rebuild the frozen NCBI summary comparison table used by Step01.

This script preserves the July 2026 cleaning and row-comparison rules relevant
to Step01. It starts from the archived July 2026 GenePT-vs-current-NCBI
comparison snapshot in Supplemental Data and writes the compressed cleaned
comparison table consumed by Step01 under `results/`.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
from io import StringIO
from pathlib import Path


DEFAULT_ARCHIVED_COMPARISON_TSV = Path(
    "supplemental_data/ncbi_summary_pubmedbert_input/data/"
    "01_july2026_genept_vs_ncbi_gene_summary_snapshot_n33703.tsv.gz"
)
DEFAULT_OUTPUT_DIR = Path("results/step00_ncbi_summary_sources")
DEFAULT_FROZEN_OUTPUT = Path(
    "results/step00_ncbi_summary_sources/"
    "gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv.gz"
)

EXPECTED_SOURCE_GZ_SHA256 = (
    "04403644023f10b671f70a62136fbdb308eb4552af7fc80cb23b4a893fbb9078"
)
EXPECTED_FROZEN_GZ_SHA256 = (
    "772d3143a2f7cc333c2bf9bcbd7a850055cbd3d665b9d70cd2cdacf2533f579f"
)
EXPECTED_FROZEN_TSV_SHA256 = (
    "3e8b4a38da1b9a99c1004faf1fd21a48f7933afb25dde3a98985065bf59d908f"
)
EXPECTED_COUNTS = {
    "n_genes": 33703,
    "n_genePT_collected_has_summary": 20593,
    "n_geneSPAR_collected_2026_has_summary": 21788,
    "n_both_have_summary": 20391,
    "n_genePT_only_has_summary": 202,
    "n_geneSPAR_2026_only_has_summary": 1397,
    "n_neither_has_summary": 11713,
    "n_cleaned_summary_equal": 26742,
    "n_cleaned_summary_different": 6961,
}

PROVENANCE_SUFFIX_RE = re.compile(
    r"\s*\[(?:provided|supplied|Source|source|based on|modified from)[^\]]*\]\s*$",
    flags=re.IGNORECASE,
)
TRAILING_GENE_PAGE_RE = re.compile(
    r"\s+Gene page\s+Transcripts and proteins table\s*$",
    flags=re.IGNORECASE,
)

FIELDNAMES = [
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
    "july2026_snapshot_present_current",
    "july2026_snapshot_current_has_ui_pollution",
]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def open_text_maybe_gzip(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", newline="")
    return path.open(newline="")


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


def clean_for_embedding(text: str) -> str:
    text = norm(text)
    text = TRAILING_GENE_PAGE_RE.sub("", text).strip()
    previous = None
    while previous != text:
        previous = text
        text = PROVENANCE_SUFFIX_RE.sub("", text).strip()
    return text


def bool_from_source(value: object) -> bool:
    return str(value).strip().lower() == "true"


def require_columns(fieldnames: list[str] | None) -> None:
    required = {
        "gene",
        "released_text",
        "current_text",
        "present_current",
        "current_has_ui_pollution",
    }
    missing = sorted(required - set(fieldnames or []))
    if missing:
        raise ValueError(f"Archived comparison table missing columns: {missing}")


def write_gzip_like_gzip_dash_n(path: Path, data: bytes) -> None:
    """Write deterministic gzip bytes matching `gzip -n` for this table."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as raw_handle:
        with gzip.GzipFile(
            filename="",
            mode="wb",
            fileobj=raw_handle,
            mtime=0,
            compresslevel=6,
        ) as gz_handle:
            gz_handle.write(data)

    # Python writes OS=255 in the gzip header. GNU gzip on Unix writes OS=3.
    # The compressed payload is the same; setting this byte keeps the archived
    # paper artifact byte-for-byte reproducible.
    blob = bytearray(path.read_bytes())
    if len(blob) < 10 or blob[:2] != b"\x1f\x8b":
        raise ValueError(f"Generated file is not a gzip stream: {path}")
    blob[9] = 3
    path.write_bytes(blob)


def build_cleaned_comparison(source_tsv: Path) -> tuple[bytes, dict[str, int]]:
    with open_text_maybe_gzip(source_tsv) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        require_columns(reader.fieldnames)

        text_buffer = StringIO()
        writer = csv.DictWriter(
            text_buffer,
            delimiter="\t",
            fieldnames=FIELDNAMES,
            lineterminator="\n",
        )
        writer.writeheader()

        counts = {key: 0 for key in EXPECTED_COUNTS}
        for row in reader:
            gene = row["gene"]
            genept_raw = summary_body(gene, row["released_text"])
            genespar_raw = summary_body(gene, row["current_text"])
            genept_clean = clean_for_embedding(genept_raw)
            genespar_clean = clean_for_embedding(genespar_raw)

            genept_has = bool(genept_raw)
            genespar_has = bool(genespar_raw)
            cleaned_equal = genept_clean == genespar_clean

            counts["n_genes"] += 1
            counts["n_genePT_collected_has_summary"] += int(genept_has)
            counts["n_geneSPAR_collected_2026_has_summary"] += int(genespar_has)
            counts["n_both_have_summary"] += int(genept_has and genespar_has)
            counts["n_genePT_only_has_summary"] += int(genept_has and not genespar_has)
            counts["n_geneSPAR_2026_only_has_summary"] += int(genespar_has and not genept_has)
            counts["n_neither_has_summary"] += int(not genept_has and not genespar_has)
            counts["n_cleaned_summary_equal"] += int(cleaned_equal)
            counts["n_cleaned_summary_different"] += int(not cleaned_equal)

            writer.writerow(
                {
                    "gene_name": gene,
                    "genePT_collected_summary_text": genept_clean,
                    "geneSPAR_collected_2026_summary_text": genespar_clean,
                    "genePT_collected_has_summary": genept_has,
                    "geneSPAR_collected_2026_has_summary": genespar_has,
                    "both_have_summary": genept_has and genespar_has,
                    "genePT_only_has_summary": genept_has and not genespar_has,
                    "geneSPAR_2026_only_has_summary": genespar_has and not genept_has,
                    "neither_has_summary": not genept_has and not genespar_has,
                    "genePT_collected_summary_length_chars_raw": len(genept_raw),
                    "geneSPAR_collected_2026_summary_length_chars_raw": len(genespar_raw),
                    "genePT_collected_summary_length_chars_cleaned": len(genept_clean),
                    "geneSPAR_collected_2026_summary_length_chars_cleaned": len(genespar_clean),
                    "genePT_vs_geneSPAR_2026_cleaned_summary_equal": cleaned_equal,
                    "july2026_snapshot_present_current": bool_from_source(
                        row["present_current"]
                    ),
                    "july2026_snapshot_current_has_ui_pollution": bool_from_source(
                        row["current_has_ui_pollution"]
                    ),
                }
            )

    return text_buffer.getvalue().encode(), counts


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archived-comparison-tsv",
        type=Path,
        default=DEFAULT_ARCHIVED_COMPARISON_TSV,
        help="Archived July 2026 GenePT-vs-current-NCBI comparison snapshot.",
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--frozen-output", type=Path, default=DEFAULT_FROZEN_OUTPUT)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    source_tsv = args.archived_comparison_tsv
    if not source_tsv.exists():
        raise FileNotFoundError(f"Archived comparison table not found: {source_tsv}")

    source_gz_sha = sha256_file(source_tsv)
    if source_gz_sha != EXPECTED_SOURCE_GZ_SHA256:
        raise ValueError(
            f"Unexpected archived comparison source SHA256: {source_gz_sha}; "
            f"expected {EXPECTED_SOURCE_GZ_SHA256}"
        )

    frozen_tsv_bytes, counts = build_cleaned_comparison(source_tsv)
    mismatched_counts = {
        key: (counts[key], expected)
        for key, expected in EXPECTED_COUNTS.items()
        if counts[key] != expected
    }
    if mismatched_counts:
        raise ValueError(f"Unexpected comparison-table counts: {mismatched_counts}")

    frozen_tsv_sha = sha256_bytes(frozen_tsv_bytes)
    if frozen_tsv_sha != EXPECTED_FROZEN_TSV_SHA256:
        raise ValueError(
            f"Unexpected cleaned comparison TSV SHA256: {frozen_tsv_sha}; "
            f"expected {EXPECTED_FROZEN_TSV_SHA256}"
        )

    write_gzip_like_gzip_dash_n(args.frozen_output, frozen_tsv_bytes)
    frozen_gz_sha = sha256_file(args.frozen_output)
    if frozen_gz_sha != EXPECTED_FROZEN_GZ_SHA256:
        raise ValueError(
            f"Unexpected frozen comparison gzip SHA256: {frozen_gz_sha}; "
            f"expected {EXPECTED_FROZEN_GZ_SHA256}"
        )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = args.output_dir / "step00_ncbi_summary_comparison_metadata.json"
    summary_tsv = args.output_dir / "step00_ncbi_summary_comparison_summary.tsv"
    checksums_txt = args.output_dir / "step00_ncbi_summary_comparison_checksums.sha256"

    metadata = {
        "step": "step00_ncbi_summary_sources",
        "phase": "frozen_july2026_summary_comparison",
        "purpose": "Rebuild the frozen GenePT-vs-2026 NCBI summary comparison table consumed by Step01.",
        "source_archived_comparison_tsv": str(source_tsv),
        "source_archived_comparison_tsv_sha256": source_gz_sha,
        "frozen_output_gzip": str(args.frozen_output),
        "frozen_output_gzip_sha256": frozen_gz_sha,
        "frozen_output_uncompressed_sha256": frozen_tsv_sha,
        "counts": counts,
        "cleaning_rules": [
            "Remove leading 'Gene Symbol <gene>' prefix from released and current summary text.",
            "Remove trailing 'Gene page Transcripts and proteins table' boilerplate.",
            "Remove terminal bracketed provider/source/date suffixes only when they occur at the end of the summary.",
            "Do not remove PubMed citation parentheticals or non-terminal provider/source text.",
        ],
        "deterministic_scope": (
            "This step rebuilds the archived Step01 frozen comparison artifact "
            "from the archived July 2026 comparison snapshot. It does not redownload live "
            "NCBI Gene pages."
        ),
    }
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n")

    with summary_tsv.open("w", newline="") as handle:
        fieldnames = [
            "source_archived_comparison_tsv_sha256",
            "frozen_output_gzip_sha256",
            "frozen_output_uncompressed_sha256",
            *counts.keys(),
        ]
        writer = csv.DictWriter(
            handle, delimiter="\t", fieldnames=fieldnames, lineterminator="\n"
        )
        writer.writeheader()
        writer.writerow(
            {
                "source_archived_comparison_tsv_sha256": source_gz_sha,
                "frozen_output_gzip_sha256": frozen_gz_sha,
                "frozen_output_uncompressed_sha256": frozen_tsv_sha,
                **counts,
            }
        )

    checksum_rows = [
        (source_gz_sha, str(source_tsv)),
        (frozen_gz_sha, str(args.frozen_output)),
        (sha256_file(metadata_path), str(metadata_path)),
        (sha256_file(summary_tsv), str(summary_tsv)),
    ]
    checksums_txt.write_text(
        "".join(f"{checksum}  {path}\n" for checksum, path in checksum_rows)
    )
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
