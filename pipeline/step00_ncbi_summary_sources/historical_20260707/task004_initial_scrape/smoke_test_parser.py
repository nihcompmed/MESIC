#!/usr/bin/env python
import argparse
import json
import os
from pathlib import Path

import pandas as pd

from fetch_ncbi_chunk import rough_text_from_gene_id


DEFAULT_GENES = ["KRT17", "PUS1", "PKD1", "UCK1", "FZD7", "TFAM"]


def parse_args():
    task_dir = Path(os.environ.get("TASK_DIR", ".")).resolve()
    default_base = task_dir / "results" / "ncbi_rescrape_1000chunks_fixed_parser"
    ap = argparse.ArgumentParser(description="Smoke-test current NCBI summary extraction.")
    ap.add_argument("--mapping", default=str(default_base / "gene_to_ncbi_id_mapping.tsv"))
    ap.add_argument("--genes", nargs="*", default=DEFAULT_GENES)
    ap.add_argument("--sleep", type=float, default=0.05)
    ap.add_argument("--timeout", type=float, default=30.0)
    ap.add_argument("--retries", type=int, default=1)
    ap.add_argument("--out", default=str(default_base / "smoke_test_parser.json"))
    return ap.parse_args()


def main():
    args = parse_args()
    mapping = pd.read_csv(args.mapping, sep="\t", dtype=str).fillna("")
    by_gene = {row["gene"]: row for _, row in mapping.iterrows()}

    rows = []
    for gene in args.genes:
        row = by_gene.get(gene)
        if row is None:
            rows.append({"gene": gene, "summary_found": False, "method_or_error": "gene_not_in_mapping"})
            continue
        summary, http_status, method = rough_text_from_gene_id(
            row["ncbi_gene_id"],
            timeout=args.timeout,
            retries=args.retries,
            user_agent="GeneSPAR parser smoke test",
            sleep=args.sleep,
        )
        rows.append({
            "gene": gene,
            "ncbi_gene_id": row["ncbi_gene_id"],
            "http_status": http_status,
            "method_or_error": method,
            "summary_found": bool(summary),
            "summary_length_chars": len(summary),
            "summary_preview": summary[:350],
        })

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rows, indent=2))
    print(json.dumps(rows, indent=2))

    n_found = sum(bool(r.get("summary_found")) for r in rows)
    if n_found < max(1, len(args.genes) // 2):
        raise SystemExit(f"Smoke test failed: only {n_found}/{len(args.genes)} summaries found")


if __name__ == "__main__":
    main()
