#!/usr/bin/env python3
"""Map Step00 gene symbols to NCBI Gene IDs using mygene.info.

This is a live lookup step. Results may differ from the July 2026 paper
collection if gene symbols or external mappings change.
"""

from __future__ import annotations

import argparse
import csv
import json
import time
from pathlib import Path


DEFAULT_SYMBOLS = Path(
    "results/step00_ncbi_summary_sources/gene_universe_n33703_symbols.txt"
)
DEFAULT_OUTDIR = Path("results/step00_ncbi_summary_sources/current_redownload")


def choose_hit(query: str, hits: list[dict[str, object]]) -> dict[str, object] | None:
    if not hits:
        return None
    query_upper = query.upper()
    for hit in hits:
        if str(hit.get("symbol", "")).upper() == query_upper and "_id" in hit:
            return hit
    for hit in hits:
        if "_id" in hit:
            return hit
    return hits[0]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--symbols", type=Path, default=DEFAULT_SYMBOLS)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    parser.add_argument("--chunk-size", type=int, default=1000)
    parser.add_argument("--sleep", type=float, default=0.2)
    parser.add_argument("--limit", type=int, default=None)
    return parser.parse_args()


def main() -> None:
    try:
        import mygene
    except ImportError as exc:
        raise SystemExit("Install optional dependency `mygene` to run this script.") from exc

    args = parse_args()
    genes = args.symbols.read_text().splitlines()
    if args.limit is not None:
        genes = genes[: args.limit]

    args.outdir.mkdir(parents=True, exist_ok=True)
    mapping_tsv = args.outdir / "gene_to_ncbi_id_mapping.tsv"
    summary_json = args.outdir / "gene_to_ncbi_id_mapping_summary.json"

    mg = mygene.MyGeneInfo()
    rows: list[dict[str, object]] = []
    for start in range(0, len(genes), args.chunk_size):
        chunk = genes[start : start + args.chunk_size]
        try:
            result = mg.querymany(
                chunk,
                scopes="symbol",
                species="human",
                fields="symbol,name,taxid,entrezgene",
                as_dataframe=False,
                verbose=False,
            )
        except Exception as exc:
            for gene in chunk:
                rows.append(
                    {
                        "gene": gene,
                        "status": "query_error",
                        "n_hits": 0,
                        "ncbi_gene_id": "",
                        "mapped_symbol": "",
                        "mapped_name": "",
                        "taxid": "",
                        "error": repr(exc),
                    }
                )
            time.sleep(args.sleep)
            continue

        by_query: dict[str, list[dict[str, object]]] = {}
        for item in result:
            by_query.setdefault(str(item.get("query", "")), []).append(item)

        for gene in chunk:
            hits = by_query.get(gene, [])
            hit = choose_hit(gene, hits)
            if not hit or hit.get("notfound"):
                rows.append(
                    {
                        "gene": gene,
                        "status": "notfound",
                        "n_hits": len(hits),
                        "ncbi_gene_id": "",
                        "mapped_symbol": "",
                        "mapped_name": "",
                        "taxid": "",
                        "error": "",
                    }
                )
                continue
            rows.append(
                {
                    "gene": gene,
                    "status": "mapped",
                    "n_hits": len(hits),
                    "ncbi_gene_id": str(hit.get("_id", hit.get("entrezgene", ""))),
                    "mapped_symbol": str(hit.get("symbol", "")),
                    "mapped_name": str(hit.get("name", "")),
                    "taxid": str(hit.get("taxid", "")),
                    "error": "",
                }
            )
        time.sleep(args.sleep)

    fieldnames = [
        "gene",
        "status",
        "n_hits",
        "ncbi_gene_id",
        "mapped_symbol",
        "mapped_name",
        "taxid",
        "error",
    ]
    with mapping_tsv.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, delimiter="\t", fieldnames=fieldnames, lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)

    summary = {
        "symbols": str(args.symbols),
        "n_genes": len(genes),
        "n_mapped": sum(row["status"] == "mapped" for row in rows),
        "n_notfound": sum(row["status"] == "notfound" for row in rows),
        "n_query_error": sum(row["status"] == "query_error" for row in rows),
        "output_tsv": str(mapping_tsv),
        "warning": "Live mygene mapping may differ from the frozen paper input.",
    }
    summary_json.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
