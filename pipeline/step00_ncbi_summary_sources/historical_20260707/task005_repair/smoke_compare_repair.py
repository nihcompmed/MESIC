#!/usr/bin/env python
import argparse
import json
import os
from pathlib import Path

import pandas as pd

from fetch_ncbi_chunk import rough_text_from_gene_id


DEFAULT_GENES = ["KRT17", "PKD1", "CUTC", "LINC01409", "UST", "PUS1", "TFAM"]


def parse_args():
    root = Path(os.environ.get("GENESPAR_ROOT", ".")).resolve()
    task_dir = Path(os.environ.get("TASK_DIR", ".")).resolve()
    default_task004 = root / "GeneSPARbiowulf" / "biowulf20260707_task004" / "results" / "ncbi_rescrape_1000chunks_fixed_parser"
    default_out = task_dir / "results" / "ncbi_rescrape_task005_repair"
    ap = argparse.ArgumentParser(description="Compare task004 before text to task005 strict parser after text.")
    ap.add_argument("--task004-base", default=str(default_task004))
    ap.add_argument("--outbase", default=str(default_out))
    ap.add_argument("--genes", nargs="*", default=DEFAULT_GENES)
    ap.add_argument("--sleep", type=float, default=0.2)
    ap.add_argument("--timeout", type=float, default=45.0)
    ap.add_argument("--retries", type=int, default=2)
    return ap.parse_args()


def norm(text):
    return " ".join(str(text).split())


def main():
    args = parse_args()
    task004 = Path(args.task004_base)
    outbase = Path(args.outbase)
    outbase.mkdir(parents=True, exist_ok=True)

    current = json.loads((task004 / "NCBI_summary_of_genes_current_rescrape.json").read_text())
    repair_mapping = pd.read_csv(outbase / "gene_to_ncbi_id_mapping.tsv", sep="\t", dtype=str).fillna("")
    full_mapping = pd.read_csv(task004 / "gene_to_ncbi_id_mapping.tsv", sep="\t", dtype=str).fillna("")
    repair_by_gene = {row["gene"]: row for _, row in repair_mapping.iterrows()}
    full_by_gene = {row["gene"]: row for _, row in full_mapping.iterrows()}

    rows = []
    for gene in args.genes:
        row = repair_by_gene.get(gene)
        source_mapping = "repair_mapping"
        if row is None:
            row = full_by_gene.get(gene)
            source_mapping = "task004_full_mapping"
        before = norm(current.get(gene, ""))
        if row is None:
            rows.append({
                "gene": gene,
                "before_preview": before[:700],
                "after_found": False,
                "after_method_or_error": "gene_not_in_repair_mapping",
                "after_preview": "",
            })
            continue
        summary, http_status, method = rough_text_from_gene_id(
            row["ncbi_gene_id"],
            timeout=args.timeout,
            retries=args.retries,
            user_agent="GeneSPAR task005 strict parser smoke test",
            sleep=args.sleep,
        )
        rows.append({
            "gene": gene,
            "ncbi_gene_id": row["ncbi_gene_id"],
            "source_mapping": source_mapping,
            "repair_reason": row.get("task005_repair_reason", ""),
            "before_preview": before[:700],
            "after_http_status": http_status,
            "after_found": bool(summary),
            "after_method_or_error": method,
            "after_length_chars": len(summary),
            "after_preview": summary[:700],
        })

    out_json = outbase / "smoke_compare_repair.json"
    out_tsv = outbase / "smoke_compare_repair.tsv"
    out_json.write_text(json.dumps(rows, indent=2))
    pd.DataFrame(rows).to_csv(out_tsv, sep="\t", index=False)
    print(json.dumps(rows, indent=2))
    print(f"saved {out_json}")
    print(f"saved {out_tsv}")


if __name__ == "__main__":
    main()
