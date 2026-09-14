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
    default_released = root / "genePT_zenodo" / "GenePT_embedding_v2" / "NCBI_summary_of_genes.json"
    default_out = task_dir / "results" / "ncbi_rescrape_task005_repair"
    ap = argparse.ArgumentParser(description="Merge task005 repaired chunks into task004 current JSON and compare to released JSON.")
    ap.add_argument("--task004-base", default=str(default_task004))
    ap.add_argument("--released-json", default=str(default_released))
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
    summary_dir = outbase / "summary"
    summary_dir.mkdir(parents=True, exist_ok=True)

    task004_current = json.loads((task004 / "NCBI_summary_of_genes_current_rescrape.json").read_text())
    released = json.loads(Path(args.released_json).read_text())

    repaired = {}
    for path in sorted((outbase / "chunks").glob("chunk_*_of_*.json")):
        repaired.update(json.loads(path.read_text()))

    merged = dict(task004_current)
    merged.update(repaired)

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
    df.to_csv(summary_dir / "ncbi_task005_repaired_current_vs_genept_released_all_genes.tsv", sep="\t", index=False)
    df[~df["body_whitespace_normalized_equal"]].to_csv(
        summary_dir / "ncbi_task005_repaired_current_vs_genept_released_differences.tsv",
        sep="\t",
        index=False,
    )
    merged_path = outbase / "NCBI_summary_of_genes_current_rescrape_task005_repaired.json"
    merged_path.write_text(json.dumps({g: merged.get(g, "") for g in released}, indent=2, sort_keys=False))

    summary = {
        "task004_base": str(task004.resolve()),
        "released_json": str(Path(args.released_json).resolve()),
        "n_released_genes": int(len(released)),
        "n_task004_current_genes": int(len(task004_current)),
        "n_repaired_chunk_genes": int(len(repaired)),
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
    (summary_dir / "ncbi_task005_repaired_current_vs_genept_released_summary.json").write_text(json.dumps(summary, indent=2))
    pd.DataFrame([summary]).to_csv(
        summary_dir / "ncbi_task005_repaired_current_vs_genept_released_summary.tsv",
        sep="\t",
        index=False,
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
