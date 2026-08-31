#!/usr/bin/env python3
"""Reference utility: collect redownloaded NCBI summary chunks.

This creates a dated current-NCBI summary table from reference redownload
chunks. It does not reproduce the frozen paper input unless the live web pages
match the original collection exactly.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


DEFAULT_SYMBOLS = Path("results/step00_gene_universe/gene_universe_n33703_symbols.txt")
DEFAULT_CHUNKS = Path("results/step01_ncbi_summary_texts/reference_redownload/chunks")
DEFAULT_OUTDIR = Path("results/step01_ncbi_summary_texts/reference_redownload/summary")


def normalize_space(text: object) -> str:
    return " ".join(str(text).split())


def strip_gene_symbol_prefix(gene: str, text: str) -> str:
    text = normalize_space(text)
    prefix = f"Gene Symbol {gene}"
    if text == prefix:
        return ""
    if text.startswith(prefix + " "):
        return text[len(prefix) :].strip()
    return text


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--symbols", type=Path, default=DEFAULT_SYMBOLS)
    parser.add_argument("--chunks", type=Path, default=DEFAULT_CHUNKS)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    symbols = args.symbols.read_text().splitlines()
    current: dict[str, str] = {}
    for path in sorted(args.chunks.glob("chunk_*_of_*.json")):
        current.update(json.loads(path.read_text()))

    args.outdir.mkdir(parents=True, exist_ok=True)
    json_path = args.outdir / "NCBI_summary_of_genes_current_redownload.json"
    tsv_path = args.outdir / "current_ncbi_summary_redownload_rows.tsv"
    summary_json = args.outdir / "current_ncbi_summary_redownload_summary.json"

    ordered = {symbol: current.get(symbol, "") for symbol in symbols}
    json_path.write_text(json.dumps(ordered, indent=2, sort_keys=False) + "\n")

    rows = []
    for symbol in symbols:
        text = ordered[symbol]
        body = strip_gene_symbol_prefix(symbol, text)
        rows.append(
            {
                "gene_name": symbol,
                "present_current": str(symbol in current),
                "current_has_summary": str(bool(body)),
                "current_summary_length_chars": len(body),
                "current_text": normalize_space(text),
                "current_summary_text": body,
            }
        )

    with tsv_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "gene_name",
                "present_current",
                "current_has_summary",
                "current_summary_length_chars",
                "current_text",
                "current_summary_text",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)

    summary = {
        "symbols": str(args.symbols),
        "chunks": str(args.chunks),
        "n_symbols": len(symbols),
        "n_rows_present_in_chunks": sum(symbol in current for symbol in symbols),
        "n_current_has_summary": sum(row["current_has_summary"] == "True" for row in rows),
        "output_json": str(json_path),
        "output_tsv": str(tsv_path),
        "warning": "Live NCBI redownload output is date-dependent and is not the frozen paper input.",
    }
    summary_json.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

