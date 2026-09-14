#!/usr/bin/env python
import argparse
import json
import os
import random
import re
import time
from pathlib import Path

import html2text
import pandas as pd
import requests
from bs4 import BeautifulSoup
from tqdm import tqdm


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
    "NCBI Reference Sequences (RefSeq)",
    "Related sequences",
    "Additional links",
}

METADATA_LABELS = {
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


def parse_args():
    task_dir = Path(os.environ.get("TASK_DIR", ".")).resolve()
    ap = argparse.ArgumentParser()
    ap.add_argument("--mapping", default=str(task_dir / "results" / "ncbi_rescrape_task006_rescue" / "task006_rescue_gene_mapping.tsv"))
    ap.add_argument("--outdir", default=str(task_dir / "results" / "ncbi_rescrape_task006_rescue" / "chunks"))
    ap.add_argument("--chunk-index", type=int, required=True)
    ap.add_argument("--n-chunks", type=int, required=True)
    ap.add_argument("--sleep", type=float, default=1.0)
    ap.add_argument("--timeout", type=float, default=45.0)
    ap.add_argument("--retries", type=int, default=8)
    ap.add_argument("--user-agent", default="GeneSPAR NCBI summary rescue (academic; low-rate retry)")
    return ap.parse_args()


def normalize_space(text):
    return " ".join(str(text).split())


def clean_summary(text):
    text = normalize_space(text)
    text = re.sub(r"\s+Gene page\s+Transcripts and proteins table\s*$", "", text)
    return text.strip()


def looks_like_summary(text):
    text = clean_summary(text)
    if len(text) < 30:
        return False
    if any(marker in text for marker in BAD_UI_MARKERS):
        return False
    if any(marker in text for marker in ["Official Symbol", "Official Full Name", "Primary source", "Gene type", "RefSeq status", "Organism", "Lineage"]):
        return False
    return True


def summary_from_lines(lines, start):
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
    return clean_summary(" ".join(pieces))


def extract_summary(soup):
    old_div = soup.find("div", {"class": "rprt-section gene-summary"})
    if old_div:
        converter = html2text.HTML2Text()
        converter.ignore_links = True
        text = converter.handle(str(old_div))
        for part in ["##  Summary\n", "NEW", "Try the newGene table", "Try the newTranscript table", "**", "\nGo to the top of the page Help\n"]:
            text = text.replace(part, " ")
        text = clean_summary(text.replace("\n", " "))
        if looks_like_summary(text):
            return text, "old_div_gene_summary"

    lines = [normalize_space(x) for x in soup.get_text("\n").splitlines() if normalize_space(x)]

    candidates = []
    for i, line in enumerate(lines):
        if line != "Summary" or i + 1 >= len(lines):
            continue
        next_line = lines[i + 1]
        if next_line in METADATA_LABELS or next_line.startswith("Official "):
            continue
        cand = summary_from_lines(lines, i + 1)
        if looks_like_summary(cand):
            candidates.append((cand, "visible_text_summary_label"))

    if candidates:
        return max(candidates, key=lambda x: len(x[0]))

    # Fallback for current NCBI full-report table: field label "Summary"
    # followed later by expression/ortholog labels. This catches pages whose
    # text stream includes metadata before the actual summary field.
    for i, line in enumerate(lines):
        if line != "Summary":
            continue
        window = lines[i + 1 : min(len(lines), i + 40)]
        for j, value in enumerate(window):
            if value in METADATA_LABELS or value.startswith("Official "):
                continue
            cand = summary_from_lines(window, j)
            if looks_like_summary(cand):
                return cand, "visible_text_summary_window"

    return "", "summary_text_not_found"


def fetch(gene_id, timeout, retries, user_agent, sleep):
    url = f"https://www.ncbi.nlm.nih.gov/gene/{gene_id}"
    headers = {"User-Agent": user_agent}
    last_status = ""
    last_error = ""
    for attempt in range(retries + 1):
        try:
            r = requests.get(url, timeout=timeout, headers=headers)
            last_status = r.status_code
            if r.status_code == 200:
                soup = BeautifulSoup(r.content, "html.parser")
                summary, method = extract_summary(soup)
                if summary:
                    return summary, last_status, method, attempt + 1
                last_error = method
            else:
                last_error = f"status_code={r.status_code}"
        except Exception as e:
            last_error = repr(e)
            last_status = ""
        time.sleep(sleep * (attempt + 1) + random.uniform(0, 0.4))
    return "", last_status, last_error, retries + 1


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
            method = f"no_ncbi_id:{status}"
            attempts = 0
        else:
            summary, http_status, method, attempts = fetch(
                ncbi_id,
                timeout=args.timeout,
                retries=args.retries,
                user_agent=args.user_agent,
                sleep=args.sleep,
            )
            time.sleep(args.sleep + random.uniform(0, 0.4))
        text = f"Gene Symbol {gene}" if not summary else f"Gene Symbol {gene} {summary}"
        out_json[gene] = text
        rows.append({
            "gene": gene,
            "ncbi_gene_id": ncbi_id,
            "mapped_symbol": row.get("mapped_symbol", ""),
            "http_status": http_status,
            "summary_found": bool(summary),
            "summary_length_chars": len(summary),
            "method_or_error": method,
            "attempts": attempts,
            "current_text": text,
        })
    stem = f"chunk_{args.chunk_index:03d}_of_{args.n_chunks:03d}"
    (outdir / f"{stem}.json").write_text(json.dumps(out_json, indent=2, sort_keys=False))
    pd.DataFrame(rows).to_csv(outdir / f"{stem}.tsv", sep="\t", index=False)
    print(f"saved {outdir / (stem + '.json')}")
    print(f"saved {outdir / (stem + '.tsv')}")


if __name__ == "__main__":
    main()

