#!/usr/bin/env python3
"""Build the Step00 GeneSPAR starting gene universe from GenePT NCBI summaries."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path


DEFAULT_INPUT = Path("data/external_reference_inputs/NCBI_summary_of_genes.json")
DEFAULT_OUTPUT_DIR = Path("results/step00_gene_universe")
DEFAULT_EXPECTED_COUNT = 33703


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def normalized_text(value: object) -> str:
    return " ".join(str(value).split())


def has_summary_beyond_symbol(symbol: str, text: str) -> bool:
    prefix = f"Gene Symbol {symbol}"
    if text == prefix:
        return False
    if text.startswith(prefix + " "):
        return bool(text[len(prefix) :].strip())
    return bool(text)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ncbi-summary-json",
        type=Path,
        default=DEFAULT_INPUT,
        help="GenePT NCBI_summary_of_genes.json file.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Directory for Step00 output files.",
    )
    parser.add_argument(
        "--recorded-input-json",
        default=str(DEFAULT_INPUT),
        help=(
            "Repository-relative input path to record in metadata/checksums. "
            "Use this to keep metadata stable when staging from an external copy."
        ),
    )
    parser.add_argument(
        "--expected-count",
        type=int,
        default=DEFAULT_EXPECTED_COUNT,
        help="Expected number of unique gene symbols.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_json = args.ncbi_summary_json
    output_dir = args.output_dir

    if not input_json.exists():
        raise FileNotFoundError(f"Input JSON not found: {input_json}")

    with input_json.open() as handle:
        summary_by_symbol = json.load(handle)

    if not isinstance(summary_by_symbol, dict):
        raise TypeError("Expected top-level JSON object mapping gene symbols to text.")

    symbols = list(summary_by_symbol.keys())
    stripped_symbols = [symbol.strip() for symbol in symbols]

    if any(not symbol for symbol in stripped_symbols):
        raise ValueError("Input contains at least one empty gene symbol.")
    if stripped_symbols != symbols:
        raise ValueError("Input contains gene symbols with leading/trailing whitespace.")
    if len(set(symbols)) != len(symbols):
        raise ValueError("Input contains duplicate gene symbols after JSON parsing.")
    if len(symbols) != args.expected_count:
        raise ValueError(
            f"Expected {args.expected_count} symbols, observed {len(symbols)}."
        )

    rows = []
    n_with_summary = 0
    n_symbol_only = 0
    n_empty_values = 0

    for row_index, symbol in enumerate(symbols):
        text = normalized_text(summary_by_symbol[symbol])
        if not text:
            n_empty_values += 1
        has_summary = has_summary_beyond_symbol(symbol, text)
        if has_summary:
            n_with_summary += 1
        else:
            n_symbol_only += 1
        rows.append(
            {
                "row_index": row_index,
                "gene_symbol": symbol,
                "source_summary_length_chars": len(text),
                "source_has_summary_beyond_gene_symbol": str(has_summary),
            }
        )

    output_dir.mkdir(parents=True, exist_ok=True)
    symbols_txt = output_dir / f"gene_universe_n{len(symbols)}_symbols.txt"
    symbols_tsv = output_dir / f"gene_universe_n{len(symbols)}_symbols.tsv"
    metadata_json = output_dir / "step00_gene_universe_metadata.json"
    checksums_txt = output_dir / "step00_checksums.sha256"

    symbols_txt.write_text("\n".join(symbols) + "\n")
    with symbols_tsv.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "row_index",
                "gene_symbol",
                "source_summary_length_chars",
                "source_has_summary_beyond_gene_symbol",
            ],
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    output_checksums = {
        "symbols_txt_sha256": sha256_file(symbols_txt),
        "symbols_tsv_sha256": sha256_file(symbols_tsv),
    }
    input_json_sha256 = sha256_file(input_json)
    metadata = {
        "step": "step00_gene_universe",
        "source": "GenePT-released NCBI_summary_of_genes.json",
        "input_json": args.recorded_input_json,
        "input_json_sha256": input_json_sha256,
        "n_gene_symbols": len(symbols),
        "n_symbols_with_summary_beyond_gene_symbol": n_with_summary,
        "n_symbol_only_or_empty_text": n_symbol_only,
        "n_empty_values": n_empty_values,
        "symbol_order": "preserved from JSON insertion order",
        "output_checksums": output_checksums,
        "outputs": {
            "symbols_txt": str(symbols_txt),
            "symbols_tsv": str(symbols_tsv),
            "metadata_json": str(metadata_json),
            "checksums_txt": str(checksums_txt),
        },
    }
    metadata_json.write_text(json.dumps(metadata, indent=2) + "\n")
    checksum_rows = [
        (input_json_sha256, args.recorded_input_json),
        (output_checksums["symbols_txt_sha256"], str(symbols_txt)),
        (output_checksums["symbols_tsv_sha256"], str(symbols_tsv)),
        (sha256_file(metadata_json), str(metadata_json)),
    ]
    checksums_txt.write_text(
        "".join(f"{checksum}  {path}\n" for checksum, path in checksum_rows)
    )
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
