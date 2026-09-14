#!/usr/bin/env python
import argparse
import json
import os
from pathlib import Path

import pandas as pd


def parse_args():
    root = Path(os.environ.get("GENESPAR_ROOT", ".")).resolve()
    task_dir = Path(os.environ.get("TASK_DIR", ".")).resolve()
    ap = argparse.ArgumentParser(description="Collect current NCBI scrape chunks and compare to GenePT released JSON.")
    ap.add_argument("--released-json", default=str(root / "genePT_zenodo" / "GenePT_embedding_v2" / "NCBI_summary_of_genes.json"))
    ap.add_argument("--base", default=str(task_dir / "results" / "ncbi_rescrape_1000chunks_fixed_parser"))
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


def main():
    args = parse_args()
    base = Path(args.base)
    outdir = base / "summary"
    outdir.mkdir(parents=True, exist_ok=True)
    with Path(args.released_json).open() as f:
        released = json.load(f)

    current = {}
    for path in sorted((base / "chunks").glob("chunk_*_of_*.json")):
        with path.open() as f:
            current.update(json.load(f))

    rows = []
    for gene, rel_text in released.items():
        cur_text = current.get(gene)
        rel_norm = norm(rel_text)
        cur_norm = norm(cur_text) if cur_text is not None else ""
        rel_body = body(gene, rel_norm)
        cur_body = body(gene, cur_norm)
        rows.append({
            "gene": gene,
            "present_current": cur_text is not None,
            "released_has_summary": bool(rel_body),
            "current_has_summary": bool(cur_body),
            "exact_equal": cur_text == rel_text,
            "whitespace_normalized_equal": cur_norm == rel_norm,
            "body_whitespace_normalized_equal": cur_body == rel_body,
            "released_text_length": len(rel_norm),
            "current_text_length": len(cur_norm),
            "released_body_length": len(rel_body),
            "current_body_length": len(cur_body),
            "released_text": rel_norm,
            "current_text": cur_norm,
        })

    df = pd.DataFrame(rows)
    df.to_csv(outdir / "ncbi_current_vs_genept_released_all_genes.tsv", sep="\t", index=False)
    diff_cols = [
        "gene",
        "present_current",
        "released_has_summary",
        "current_has_summary",
        "exact_equal",
        "whitespace_normalized_equal",
        "body_whitespace_normalized_equal",
        "released_text_length",
        "current_text_length",
        "released_body_length",
        "current_body_length",
        "released_text",
        "current_text",
    ]
    diffs = df[~df["body_whitespace_normalized_equal"]].copy()
    diffs[diff_cols].to_csv(outdir / "ncbi_current_vs_genept_released_differences.tsv", sep="\t", index=False)

    summary = {
        "released_json": str(Path(args.released_json).resolve()),
        "n_released_genes": int(len(released)),
        "n_current_genes": int(len(current)),
        "n_present_current": int(df["present_current"].sum()),
        "n_exact_equal": int(df["exact_equal"].sum()),
        "n_whitespace_normalized_equal": int(df["whitespace_normalized_equal"].sum()),
        "n_body_whitespace_normalized_equal": int(df["body_whitespace_normalized_equal"].sum()),
        "n_released_has_summary": int(df["released_has_summary"].sum()),
        "n_current_has_summary": int(df["current_has_summary"].sum()),
        "n_released_no_summary_current_has_summary": int((~df["released_has_summary"] & df["current_has_summary"]).sum()),
        "n_released_has_summary_current_no_summary": int((df["released_has_summary"] & ~df["current_has_summary"]).sum()),
        "n_body_different": int((~df["body_whitespace_normalized_equal"]).sum()),
    }
    with (outdir / "ncbi_current_vs_genept_released_summary.json").open("w") as f:
        json.dump(summary, f, indent=2)
    pd.DataFrame([summary]).to_csv(outdir / "ncbi_current_vs_genept_released_summary.tsv", sep="\t", index=False)
    with (base / "NCBI_summary_of_genes_current_rescrape.json").open("w") as f:
        json.dump({g: current.get(g, "") for g in released}, f, indent=2, sort_keys=False)

    print(json.dumps(summary, indent=2))
    print(f"saved {outdir}")


if __name__ == "__main__":
    main()
