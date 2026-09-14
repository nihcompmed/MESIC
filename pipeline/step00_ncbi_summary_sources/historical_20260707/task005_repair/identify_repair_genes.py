#!/usr/bin/env python
import argparse
import json
import os
from pathlib import Path

import pandas as pd


BAD_UI_MARKERS = [
    "Summary (text)",
    "Tabular (text)",
    "ASN.1 XML",
    "Choose Destination",
    "Full Report (text)",
    "Gene Table (text)",
    "Add to Clipboard",
    "Add to Collections",
    "An error has occured",
    "Hide sidebar",
    "Supplemental Content",
    "Related information",
    "BioAssay by Target",
    "General information",
    "Recent activity",
    "Your browsing activity is empty",
    "Follow NCBI",
    "National Library of Medicine",
    "Web Policies",
    "HHS Vulnerability Disclosure",
]


def parse_args():
    root = Path(os.environ.get("GENESPAR_ROOT", ".")).resolve()
    task_dir = Path(os.environ.get("TASK_DIR", ".")).resolve()
    default_task004 = root / "GeneSPARbiowulf" / "biowulf20260707_task004" / "results" / "ncbi_rescrape_1000chunks_fixed_parser"
    default_out = task_dir / "results" / "ncbi_rescrape_task005_repair"
    ap = argparse.ArgumentParser(description="Identify task004 genes needing strict-parser repair.")
    ap.add_argument("--task004-base", default=str(default_task004))
    ap.add_argument("--outbase", default=str(default_out))
    return ap.parse_args()


def norm(text):
    return " ".join(str(text).split())


def body(gene, text):
    text = norm(text)
    prefix = f"Gene Symbol {gene}"
    if text == prefix:
        return ""
    if text.startswith(prefix):
        return text[len(prefix):].strip()
    return text


def has_ui_pollution(text):
    return any(marker in str(text) for marker in BAD_UI_MARKERS)


def main():
    args = parse_args()
    task004 = Path(args.task004_base)
    outbase = Path(args.outbase)
    outbase.mkdir(parents=True, exist_ok=True)

    current_json = task004 / "NCBI_summary_of_genes_current_rescrape.json"
    mapping_tsv = task004 / "gene_to_ncbi_id_mapping.tsv"
    if not current_json.exists():
        raise FileNotFoundError(current_json)
    if not mapping_tsv.exists():
        raise FileNotFoundError(mapping_tsv)

    current = json.loads(current_json.read_text())
    mapping = pd.read_csv(mapping_tsv, sep="\t", dtype=str).fillna("")

    bad_genes = []
    reasons = {}
    for gene, text in current.items():
        gene_reasons = []
        if not body(gene, text):
            gene_reasons.append("symbol_only_or_empty")
        if has_ui_pollution(text):
            gene_reasons.append("ui_pollution")
        if gene_reasons:
            bad_genes.append(gene)
            reasons[gene] = ",".join(gene_reasons)

    repair_mapping = mapping[mapping["gene"].isin(set(bad_genes))].copy()
    repair_mapping["task005_repair_reason"] = repair_mapping["gene"].map(reasons).fillna("")
    repair_mapping.to_csv(outbase / "gene_to_ncbi_id_mapping.tsv", sep="\t", index=False)

    summary = {
        "task004_base": str(task004.resolve()),
        "n_task004_genes": len(current),
        "n_repair_genes": int(len(repair_mapping)),
        "n_symbol_only_or_empty": int(sum("symbol_only_or_empty" in r for r in reasons.values())),
        "n_ui_pollution": int(sum("ui_pollution" in r for r in reasons.values())),
        "out_mapping": str((outbase / "gene_to_ncbi_id_mapping.tsv").resolve()),
    }
    (outbase / "repair_gene_summary.json").write_text(json.dumps(summary, indent=2))
    pd.DataFrame([summary]).to_csv(outbase / "repair_gene_summary.tsv", sep="\t", index=False)

    examples = []
    for gene in bad_genes[:50]:
        examples.append({
            "gene": gene,
            "reason": reasons[gene],
            "task004_text_preview": norm(current[gene])[:500],
        })
    pd.DataFrame(examples).to_csv(outbase / "repair_gene_examples.tsv", sep="\t", index=False)

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
