#!/usr/bin/env python3
"""Fetch one chunk of current NCBI Gene summary pages.

This downloads live NCBI Gene HTML pages by GeneID and extracts the visible
summary text. It creates a dated/current collection, not the frozen paper input.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import random
import time
from pathlib import Path


DEFAULT_MAPPING = Path(
    "results/step00_ncbi_summary_sources/current_redownload/"
    "gene_to_ncbi_id_mapping.tsv"
)
DEFAULT_OUTDIR = Path("results/step00_ncbi_summary_sources/current_redownload/chunks")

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

BAD_UI_MARKERS = {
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
}


def normalize_space(text: object) -> str:
    return " ".join(str(text).split())


def clean_summary(text: object) -> str:
    text = normalize_space(text)
    suffix = "Gene page Transcripts and proteins table"
    if text.lower().endswith(suffix.lower()):
        text = text[: -len(suffix)].strip()
    return text


def looks_like_summary(text: str) -> bool:
    text = clean_summary(text)
    if len(text) < 30:
        return False
    if any(marker in text for marker in BAD_UI_MARKERS):
        return False
    metadata_markers = METADATA_LABELS - {"Summary"}
    return not any(marker in text for marker in metadata_markers)


def summary_from_lines(lines: list[str], start: int) -> str:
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


def extract_summary_from_html(html: bytes) -> tuple[str, str]:
    try:
        from bs4 import BeautifulSoup
    except ImportError as exc:
        raise SystemExit(
            "Install optional dependency `beautifulsoup4` to run this script."
        ) from exc

    soup = BeautifulSoup(html, "html.parser")
    old_div = soup.find("div", {"class": "rprt-section gene-summary"})
    if old_div:
        text = clean_summary(old_div.get_text(" "))
        if looks_like_summary(text):
            return text, "old_div_gene_summary"

    lines = [
        normalize_space(item)
        for item in soup.get_text("\n").splitlines()
        if normalize_space(item)
    ]
    candidates: list[tuple[str, str]] = []
    for index, line in enumerate(lines):
        if line != "Summary" or index + 1 >= len(lines):
            continue
        next_line = lines[index + 1]
        if next_line in METADATA_LABELS or next_line.startswith("Official "):
            continue
        candidate = summary_from_lines(lines, index + 1)
        if looks_like_summary(candidate):
            candidates.append((candidate, "visible_text_summary_label"))
    if candidates:
        return max(candidates, key=lambda item: len(item[0]))
    return "", "summary_text_not_found"


def fetch_summary(
    ncbi_gene_id: str,
    timeout: float,
    retries: int,
    user_agent: str,
    sleep: float,
) -> tuple[str, object, str, int, bytes]:
    try:
        import requests
    except ImportError as exc:
        raise SystemExit("Install optional dependency `requests` to run this script.") from exc

    url = f"https://www.ncbi.nlm.nih.gov/gene/{ncbi_gene_id}"
    headers = {"User-Agent": user_agent}
    last_status: object = ""
    last_error = ""
    last_content = b""
    for attempt in range(retries + 1):
        try:
            response = requests.get(url, timeout=timeout, headers=headers)
            last_status = response.status_code
            last_content = response.content
            if response.status_code == 200:
                summary, method = extract_summary_from_html(response.content)
                if summary:
                    return summary, last_status, method, attempt + 1, response.content
                last_error = method
            else:
                last_error = f"status_code={response.status_code}"
        except Exception as exc:
            last_status = ""
            last_error = repr(exc)
            last_content = b""
        time.sleep(sleep * (attempt + 1) + random.uniform(0, 0.4))
    return "", last_status, last_error, retries + 1, last_content


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mapping", type=Path, default=DEFAULT_MAPPING)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    parser.add_argument("--chunk-index", type=int, required=True)
    parser.add_argument("--n-chunks", type=int, required=True)
    parser.add_argument("--sleep", type=float, default=0.7)
    parser.add_argument("--timeout", type=float, default=30.0)
    parser.add_argument("--retries", type=int, default=2)
    parser.add_argument(
        "--user-agent",
        default="MESIC NCBI summary collection (academic; respectful chunked requests)",
    )
    parser.add_argument(
        "--raw-html-dir",
        type=Path,
        default=None,
        help="Optional directory for gzipped raw NCBI HTML responses.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    if args.raw_html_dir is not None:
        args.raw_html_dir.mkdir(parents=True, exist_ok=True)

    with args.mapping.open(newline="") as handle:
        mapping_rows = list(csv.DictReader(handle, delimiter="\t"))
    assigned = mapping_rows[args.chunk_index :: args.n_chunks]

    out_json: dict[str, str] = {}
    rows: list[dict[str, object]] = []
    for row in assigned:
        gene = row["gene"]
        ncbi_id = row.get("ncbi_gene_id", "")
        status = row.get("status", "")
        if status != "mapped" or not ncbi_id:
            summary = ""
            http_status: object = ""
            method_or_error = f"no_ncbi_id:{status}"
            attempts = 0
            html = b""
        else:
            summary, http_status, method_or_error, attempts, html = fetch_summary(
                ncbi_id,
                timeout=args.timeout,
                retries=args.retries,
                user_agent=args.user_agent,
                sleep=args.sleep,
            )
            if args.raw_html_dir is not None and html:
                html_path = args.raw_html_dir / f"{gene}__GeneID_{ncbi_id}.html.gz"
                with gzip.open(html_path, "wb", compresslevel=6) as handle:
                    handle.write(html)
            time.sleep(args.sleep + random.uniform(0, 0.2))

        current_text = f"Gene Symbol {gene}" if not summary else f"Gene Symbol {gene} {summary}"
        out_json[gene] = current_text
        rows.append(
            {
                "gene": gene,
                "ncbi_gene_id": ncbi_id,
                "mapped_symbol": row.get("mapped_symbol", ""),
                "http_status": http_status,
                "summary_found": str(bool(summary)),
                "summary_length_chars": len(summary),
                "method_or_error": method_or_error,
                "attempts": attempts,
                "current_text": current_text,
            }
        )

    stem = f"chunk_{args.chunk_index:03d}_of_{args.n_chunks:03d}"
    json_path = args.outdir / f"{stem}.json"
    tsv_path = args.outdir / f"{stem}.tsv"
    json_path.write_text(json.dumps(out_json, indent=2, sort_keys=False) + "\n")
    with tsv_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "gene",
                "ncbi_gene_id",
                "mapped_symbol",
                "http_status",
                "summary_found",
                "summary_length_chars",
                "method_or_error",
                "attempts",
                "current_text",
            ],
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"saved {json_path}")
    print(f"saved {tsv_path}")


if __name__ == "__main__":
    main()
