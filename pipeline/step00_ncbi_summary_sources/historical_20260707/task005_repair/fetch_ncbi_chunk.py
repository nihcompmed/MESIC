#!/usr/bin/env python
import argparse
import json
import os
import random
import time
from pathlib import Path

import html2text
import pandas as pd
import requests
from bs4 import BeautifulSoup
from tqdm import tqdm


PARTS_TO_REMOVE = [
    "##  Summary\n",
    "NEW",
    "Try the newGene table",
    "Try the newTranscript table",
    "**",
    "\nGo to the top of the page Help\n",
]

STOP_AFTER_SUMMARY = {
    "Expression",
    "Orthologs",
    "Genomic context",
    "Genomic regions, transcripts, and products",
    "Bibliography",
    "GeneRIFs: Gene References Into Functions",
    "Phenotypes",
    "Variation",
    "HIV-1 interactions",
    "Pathways from PubChem",
    "Interactions",
    "General gene information",
}

SUMMARY_METADATA_LABELS = {
    "Official Symbol",
    "Official Full Name",
    "Primary source",
    "See related",
    "Gene type",
    "RefSeq status",
    "Organism",
    "Lineage",
    "Also known as",
    "Summary",
}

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
    task_dir = Path(os.environ.get("TASK_DIR", ".")).resolve()
    ap = argparse.ArgumentParser(description="Scrape one chunk of current NCBI gene summary pages.")
    ap.add_argument("--mapping", default=str(task_dir / "results" / "ncbi_rescrape" / "gene_to_ncbi_id_mapping.tsv"))
    ap.add_argument("--outdir", default=str(task_dir / "results" / "ncbi_rescrape" / "chunks"))
    ap.add_argument("--chunk-index", type=int, required=True)
    ap.add_argument("--n-chunks", type=int, required=True)
    ap.add_argument("--sleep", type=float, default=0.7)
    ap.add_argument("--timeout", type=float, default=30.0)
    ap.add_argument("--retries", type=int, default=2)
    ap.add_argument("--user-agent", default="GeneSPAR provenance check (academic; respectful chunked requests)")
    return ap.parse_args()


def normalize_space(text):
    return " ".join(str(text).split())


def clean_summary_text(text):
    return normalize_space(text)


def looks_like_functional_summary(text):
    if not text:
        return False
    if len(text) < 30:
        return False
    if any(marker in text for marker in BAD_UI_MARKERS):
        return False
    metadata_markers = [
        "Official Symbol",
        "Official Full Name",
        "Primary source",
        "Gene type",
        "RefSeq status",
        "Organism",
        "Lineage",
        "Also known as",
    ]
    return not any(marker in text for marker in metadata_markers)


def candidate_summary_from_lines(lines, start):
    pieces = []
    for line in lines[start:]:
        line = normalize_space(line)
        if not line:
            continue
        if line in STOP_AFTER_SUMMARY:
            break
        if line in {"Go to the top of the page", "Help"}:
            continue
        if line.startswith("Try the new"):
            continue
        pieces.append(line)
    return clean_summary_text(" ".join(pieces))


def extract_summary_from_soup(soup):
    old_summary_tab = soup.find("div", {"class": "rprt-section gene-summary"})
    if old_summary_tab:
        converter = html2text.HTML2Text()
        converter.ignore_links = True
        summary_text = converter.handle(str(old_summary_tab))
        for part in PARTS_TO_REMOVE:
            summary_text = summary_text.replace(part, " ")
        summary_text = clean_summary_text(summary_text.replace("\n", " "))
        if looks_like_functional_summary(summary_text):
            return summary_text, "old_div_gene_summary"

    lines = [
        normalize_space(x)
        for x in soup.get_text("\n").splitlines()
        if normalize_space(x)
    ]
    candidates = []
    for i, line in enumerate(lines):
        if line != "Summary" or i + 1 >= len(lines):
            continue
        next_line = lines[i + 1]
        if next_line in SUMMARY_METADATA_LABELS or next_line.startswith("Official "):
            continue
        candidate = candidate_summary_from_lines(lines, i + 1)
        if looks_like_functional_summary(candidate):
            candidates.append((candidate, "visible_text_summary_label"))

    if candidates:
        return candidates[0]
    return "", "summary_text_not_found"


def rough_text_from_gene_id(gene_id, timeout, retries, user_agent, sleep):
    url = f"https://www.ncbi.nlm.nih.gov/gene/{gene_id}"
    headers = {"User-Agent": user_agent}
    last_error = ""
    for attempt in range(retries + 1):
        try:
            response = requests.get(url, timeout=timeout, headers=headers)
            status_code = response.status_code
            if status_code != 200:
                last_error = f"status_code={status_code}"
            else:
                soup = BeautifulSoup(response.content, "html.parser")
                summary_text, method = extract_summary_from_soup(soup)
                if not summary_text:
                    return "", status_code, method
                return summary_text, status_code, method
        except Exception as e:
            last_error = repr(e)
        time.sleep(sleep * (attempt + 1))
    return "", None, last_error


def main():
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(args.mapping, sep="\t", dtype=str).fillna("")
    assigned = df.iloc[args.chunk_index :: args.n_chunks].copy()

    out_json = {}
    rows = []
    for _, row in tqdm(assigned.iterrows(), total=len(assigned), desc=f"chunk {args.chunk_index}/{args.n_chunks}"):
        gene = row["gene"]
        ncbi_id = row.get("ncbi_gene_id", "")
        status = row.get("status", "")
        if status != "mapped" or not ncbi_id:
            summary = ""
            http_status = ""
            error = f"no_ncbi_id:{status}"
        else:
            summary, http_status, error = rough_text_from_gene_id(
                ncbi_id,
                timeout=args.timeout,
                retries=args.retries,
                user_agent=args.user_agent,
                sleep=args.sleep,
            )
            time.sleep(args.sleep + random.uniform(0, 0.2))

        text = f"Gene Symbol {gene}" if not summary else f"Gene Symbol {gene} {summary}"
        out_json[gene] = text
        rows.append({
            "gene": gene,
            "ncbi_gene_id": ncbi_id,
            "mapped_symbol": row.get("mapped_symbol", ""),
            "http_status": http_status,
            "summary_found": bool(summary),
            "summary_length_chars": len(summary),
            "error": error,
            "current_text": text,
        })

    stem = f"chunk_{args.chunk_index:03d}_of_{args.n_chunks:03d}"
    with (outdir / f"{stem}.json").open("w") as f:
        json.dump(out_json, f, indent=2, sort_keys=False)
    pd.DataFrame(rows).to_csv(outdir / f"{stem}.tsv", sep="\t", index=False)
    print(f"saved {outdir / (stem + '.json')}")
    print(f"saved {outdir / (stem + '.tsv')}")


if __name__ == "__main__":
    main()
