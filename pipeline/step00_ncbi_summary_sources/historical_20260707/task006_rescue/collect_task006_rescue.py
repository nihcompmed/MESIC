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
    task005 = root / "GeneSPARbiowulf" / "biowulf20260707_task005" / "results" / "ncbi_rescrape_task005_repair"
    ap = argparse.ArgumentParser()
    ap.add_argument("--task005-base", default=str(task005))
    ap.add_argument("--released-json", default=str(root / "genePT_zenodo" / "GenePT_embedding_v2" / "NCBI_summary_of_genes.json"))
    ap.add_argument("--outbase", default=str(task_dir / "results" / "ncbi_rescrape_task006_rescue"))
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
    outbase = Path(args.outbase)
    summary_dir = outbase / "summary"
    summary_dir.mkdir(parents=True, exist_ok=True)
    task005 = Path(args.task005_base)
    released = json.loads(Path(args.released_json).read_text())
    base_current = json.loads((task005 / "NCBI_summary_of_genes_current_rescrape_task005_repaired.json").read_text())

    rescued = {}
    chunk_rows = []
    for p in sorted((outbase / "chunks").glob("chunk_*_of_*.json")):
        rescued.update(json.loads(p.read_text()))
    for p in sorted((outbase / "chunks").glob("chunk_*_of_*.tsv")):
        chunk_rows.append(pd.read_csv(p, sep="\t", dtype=str).fillna(""))
    chunk_df = pd.concat(chunk_rows, ignore_index=True) if chunk_rows else pd.DataFrame()
    if not chunk_df.empty:
        chunk_df.to_csv(outbase / "task006_rescue_chunk_details.tsv", sep="\t", index=False)

    merged = dict(base_current)
    for gene, text in rescued.items():
        if body(gene, text):
            merged[gene] = text

    rows = []
    for gene, rel_text in released.items():
        cur_text = merged.get(gene, "")
        rel_norm = norm(rel_text)
        cur_norm = norm(cur_text)
        rel_body = body(gene, rel_norm)
        cur_body = body(gene, cur_norm)
        rows.append({
            "gene": gene,
            "present_current": gene in merged,
            "released_has_summary": bool(rel_body),
            "current_has_summary": bool(cur_body),
            "current_has_ui_pollution": has_ui_pollution(cur_norm),
            "exact_equal": cur_text == rel_text,
            "whitespace_normalized_equal": cur_norm == rel_norm,
            "body_whitespace_normalized_equal": cur_body == rel_body,
            "released_body_length": len(rel_body),
            "current_body_length": len(cur_body),
            "released_text": rel_norm,
            "current_text": cur_norm,
        })
    df = pd.DataFrame(rows)
    df.to_csv(summary_dir / "ncbi_task006_rescued_current_vs_genept_released_all_genes.tsv", sep="\t", index=False)
    df[~df["body_whitespace_normalized_equal"]].to_csv(
        summary_dir / "ncbi_task006_rescued_current_vs_genept_released_differences.tsv",
        sep="\t",
        index=False,
    )
    merged_path = outbase / "NCBI_summary_of_genes_current_rescrape_task006_rescued.json"
    merged_path.write_text(json.dumps({g: merged.get(g, "") for g in released}, indent=2, sort_keys=False))

    n_rescue_found = 0
    n_rescue_attempted = 0
    if not chunk_df.empty:
        n_rescue_attempted = int(len(chunk_df))
        n_rescue_found = int((chunk_df["summary_found"].astype(str) == "True").sum())

    summary = {
        "task005_base": str(task005.resolve()),
        "released_json": str(Path(args.released_json).resolve()),
        "n_released_genes": int(len(released)),
        "n_task005_current_genes": int(len(base_current)),
        "n_rescue_chunk_genes": int(len(rescued)),
        "n_rescue_attempted": n_rescue_attempted,
        "n_rescue_found_summary": n_rescue_found,
        "n_merged_genes": int(len(merged)),
        "n_current_has_summary": int(df["current_has_summary"].sum()),
        "n_current_has_ui_pollution": int(df["current_has_ui_pollution"].sum()),
        "n_released_has_summary": int(df["released_has_summary"].sum()),
        "n_released_no_summary_current_has_summary": int((~df["released_has_summary"] & df["current_has_summary"]).sum()),
        "n_released_has_summary_current_no_summary": int((df["released_has_summary"] & ~df["current_has_summary"]).sum()),
        "n_body_whitespace_normalized_equal": int(df["body_whitespace_normalized_equal"].sum()),
        "n_body_different": int((~df["body_whitespace_normalized_equal"]).sum()),
        "merged_json": str(merged_path.resolve()),
    }
    (summary_dir / "ncbi_task006_rescued_current_vs_genept_released_summary.json").write_text(json.dumps(summary, indent=2))
    pd.DataFrame([summary]).to_csv(summary_dir / "ncbi_task006_rescued_current_vs_genept_released_summary.tsv", sep="\t", index=False)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

