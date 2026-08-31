#!/usr/bin/env python3
"""Validate the Step01 summary TSV before PubMedBERT embedding."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_INPUT_TSV = (
    REPO_ROOT
    / "results"
    / "step01_ncbi_summary_texts"
    / "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv"
)
EXPECTED_INPUT_SHA256 = (
    "65fc3b5b4a7158835d6a75c15f2f1b841668148393e90b06574cfc48034c854a"
)
EXPECTED_ROWS = 21788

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


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-tsv", type=Path, default=DEFAULT_INPUT_TSV)
    parser.add_argument("--gene-column", default="gene_name")
    parser.add_argument("--text-column", default="embedding_text_summary_only")
    parser.add_argument("--expected-rows", type=int, default=EXPECTED_ROWS)
    parser.add_argument("--expected-sha256", default=EXPECTED_INPUT_SHA256)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.input_tsv.exists():
        raise SystemExit(
            f"Missing Step02 input TSV: {args.input_tsv}\n"
            "Run Step01 first to materialize the ignored local TSV outputs."
        )

    with args.input_tsv.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)

    required = {args.gene_column, args.text_column, "source_group"}
    missing = sorted(required - set(fieldnames))
    if missing:
        raise SystemExit(f"Step02 input is missing required columns: {missing}")

    genes = [row[args.gene_column] for row in rows]
    texts = [row[args.text_column] for row in rows]
    remaining = {
        pattern: sum(1 for text in texts if pattern in text.lower())
        for pattern in DOWNLOAD_PATTERNS
    }
    source_counts = Counter(row["source_group"] for row in rows)
    input_sha256 = sha256_file(args.input_tsv)

    report = {
        "input_tsv": str(args.input_tsv),
        "input_sha256": input_sha256,
        "n_rows": len(rows),
        "n_unique_genes": len(set(genes)),
        "gene_column": args.gene_column,
        "text_column": args.text_column,
        "first_gene": genes[0] if genes else None,
        "last_gene": genes[-1] if genes else None,
        "source_group_counts": dict(sorted(source_counts.items())),
        "remaining_external_download_pattern_counts": remaining,
    }

    failures: list[str] = []
    if len(rows) != args.expected_rows:
        failures.append(f"expected {args.expected_rows} rows, observed {len(rows)}")
    if len(set(genes)) != len(genes):
        failures.append("gene symbols are not unique")
    if any(not gene for gene in genes):
        failures.append("empty gene symbol found")
    if any(not text.strip() for text in texts):
        failures.append("empty summary text found")
    if any(remaining.values()):
        failures.append(f"external-download boilerplate remains: {remaining}")
    if args.expected_sha256 and input_sha256 != args.expected_sha256:
        failures.append(
            f"input SHA-256 mismatch: expected {args.expected_sha256}, observed {input_sha256}"
        )

    if failures:
        raise SystemExit(json.dumps(report, indent=2) + "\n" + "\n".join(failures))

    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
