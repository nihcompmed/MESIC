#!/usr/bin/env python
import argparse
import hashlib
import json
import os
import re
from pathlib import Path

import pandas as pd


DOWNLOAD_PATTERNS = (
    "your package will include a detailed data report",
    "Download Datasets Gene Sequences",
    "Transcript sequences (FASTA)",
    "Protein sequences(FASTA)",
)

TITLE_RE = re.compile(r"\s+\[\s*Homo sapiens \(human\)\s*\]\s+Gene ID:.*$", re.IGNORECASE)


def sha256_file(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def contains_download_text(text):
    low = str(text).lower()
    return any(pattern.lower() in low for pattern in DOWNLOAD_PATTERNS)


def title_only(text):
    cleaned = TITLE_RE.sub("", str(text)).strip()
    if cleaned == str(text).strip():
        raise ValueError(f"Could not extract title before Homo sapiens/Gene ID marker: {text[:120]}")
    return cleaned


def parse_args():
    ap = argparse.ArgumentParser(description="Create the 43-row external-download-cleaned PubMedBERT input TSV.")
    ap.add_argument("--input", default=os.environ.get("ORIGINAL_INPUT_TSV"))
    ap.add_argument("--output", default=os.environ.get("INPUT_TSV"))
    ap.add_argument("--report-tsv", default=os.environ.get("CLEAN_REPORT_TSV"))
    ap.add_argument("--metadata-json", default=os.environ.get("CLEAN_METADATA_JSON"))
    ap.add_argument("--gene-column", default=os.environ.get("GENE_COLUMN", "gene_name"))
    ap.add_argument("--text-column", default=os.environ.get("TEXT_COLUMN", "embedding_text_summary_only"))
    ap.add_argument("--expected-n-changed", type=int, default=43)
    return ap.parse_args()


def main():
    args = parse_args()
    if not args.input or not args.output:
        raise SystemExit("Missing input/output. Source config.sh or pass --input/--output.")

    input_path = Path(args.input)
    output_path = Path(args.output)
    report_path = Path(args.report_tsv) if args.report_tsv else output_path.with_suffix(".cleaning_report.tsv")
    metadata_path = Path(args.metadata_json) if args.metadata_json else output_path.with_suffix(".metadata.json")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    metadata_path.parent.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_path, sep="\t", dtype=str).fillna("")
    required = {args.gene_column, args.text_column}
    missing = sorted(required - set(df.columns))
    if missing:
        raise SystemExit(f"Input missing columns: {missing}")

    target_mask = df[args.text_column].map(contains_download_text)
    changed_rows = []
    for idx in df.index[target_mask]:
        gene = str(df.at[idx, args.gene_column])
        old_summary = str(df.at[idx, args.text_column])
        old_genespar_summary = (
            str(df.at[idx, "geneSPAR_collected_2026_summary_text"])
            if "geneSPAR_collected_2026_summary_text" in df.columns
            else old_summary
        )
        replacement = title_only(old_summary)

        df.at[idx, args.text_column] = replacement
        if "geneSPAR_collected_2026_summary_text" in df.columns:
            df.at[idx, "geneSPAR_collected_2026_summary_text"] = replacement
        if "embedding_text_gene_symbol_plus_summary" in df.columns:
            df.at[idx, "embedding_text_gene_symbol_plus_summary"] = f"Gene Symbol {gene} {replacement}"
        if "source_group" in df.columns:
            df.at[idx, "source_group"] = "external_download_cleaned_current_title_only_no_genePT"
        if "geneSPAR_collected_2026_summary_length_chars_cleaned" in df.columns:
            df.at[idx, "geneSPAR_collected_2026_summary_length_chars_cleaned"] = str(len(replacement))

        changed_rows.append(
            {
                "gene_name": gene,
                "cleaning_method": "current_geneSPAR_title_only_no_genePT",
                "replacement_summary": replacement,
                "original_embedding_text_summary_only": old_summary,
                "original_geneSPAR_collected_2026_summary_text": old_genespar_summary,
            }
        )

    n_changed = len(changed_rows)
    if n_changed != args.expected_n_changed:
        raise SystemExit(f"Expected {args.expected_n_changed} contaminated rows, found {n_changed}. Refusing to write.")

    remaining = {
        pattern: int(df[args.text_column].astype(str).str.contains(pattern, case=False, regex=False).sum())
        for pattern in DOWNLOAD_PATTERNS
    }
    if any(remaining.values()):
        raise SystemExit(f"External-download boilerplate remains after cleaning: {remaining}")

    df.to_csv(output_path, sep="\t", index=False)
    pd.DataFrame(changed_rows).to_csv(report_path, sep="\t", index=False)

    metadata = {
        "input": str(input_path),
        "output": str(output_path),
        "report_tsv": str(report_path),
        "input_sha256": sha256_file(input_path),
        "output_sha256": sha256_file(output_path),
        "n_rows": int(len(df)),
        "n_changed_rows": int(n_changed),
        "changed_genes": [row["gene_name"] for row in changed_rows],
        "remaining_external_download_pattern_counts": remaining,
        "cleaning_rule": "For rows containing NCBI Datasets download boilerplate, keep only the current GeneSPAR/NCBI title before '[ Homo sapiens (human) ] Gene ID:'. Do not use GenePT fallback text.",
    }
    with metadata_path.open("w") as f:
        json.dump(metadata, f, indent=2)
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
