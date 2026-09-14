#!/usr/bin/env python3
"""Build the Step00 gene universe from the GenePT-released NCBI summaries."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path


DEFAULT_INPUT = Path(
    "supplemental_data/ncbi_summary_pubmedbert_input/data/"
    "00_genept_released_ncbi_summary_snapshot_n33703.json.gz"
)
DEFAULT_OUTPUT_DIR = Path("results/step00_ncbi_summary_sources")
DEFAULT_EXPECTED_COUNT = 33703
EXPECTED_INPUT_FILE_SHA256 = (
    "e45b08aa64e8039635267c93e9f5a8be48da64b19547f92d575256cce3d037d8"
)
EXPECTED_INPUT_JSON_SHA256 = (
    "3db721b7cfbc35795428c6a7ab4e8a9c59fb5f5ccb8c64af50dd3c97c2d4de2e"
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_bytes_maybe_gzip(path: Path) -> bytes:
    if path.suffix == ".gz":
        with gzip.open(path, "rb") as handle:
            return handle.read()
    return path.read_bytes()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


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
        help="GenePT NCBI_summary_of_genes JSON or JSON.gz file.",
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
    parser.add_argument(
        "--skip-input-sha-check",
        action="store_true",
        help="Skip the expected GenePT JSON checksum guard for exploratory runs.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_json = args.ncbi_summary_json
    output_dir = args.output_dir

    if not input_json.exists():
        raise FileNotFoundError(f"Input JSON not found: {input_json}")

    input_file_sha256 = sha256_file(input_json)
    input_json_bytes = read_bytes_maybe_gzip(input_json)
    input_json_sha256 = sha256_bytes(input_json_bytes)
    if not args.skip_input_sha_check:
        expected_file_sha256 = (
            EXPECTED_INPUT_FILE_SHA256
            if input_json.suffix == ".gz"
            else EXPECTED_INPUT_JSON_SHA256
        )
        if input_file_sha256 != expected_file_sha256:
            raise ValueError(
                f"Unexpected GenePT summary file SHA256: {input_file_sha256}; "
                f"expected {expected_file_sha256}"
            )
        if input_json_sha256 != EXPECTED_INPUT_JSON_SHA256:
            raise ValueError(
                f"Unexpected GenePT summary JSON payload SHA256: {input_json_sha256}; "
                f"expected {EXPECTED_INPUT_JSON_SHA256}"
            )

    summary_by_symbol = json.loads(input_json_bytes.decode())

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
    checksums_txt = output_dir / "step00_gene_universe_checksums.sha256"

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
    metadata = {
        "step": "step00_ncbi_summary_sources",
        "phase": "gene_universe",
        "source": "GenePT-released NCBI_summary_of_genes.json",
        "input_json": args.recorded_input_json,
        "input_file_sha256": input_file_sha256,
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
        (input_file_sha256, args.recorded_input_json),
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
