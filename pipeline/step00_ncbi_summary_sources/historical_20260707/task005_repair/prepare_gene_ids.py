#!/usr/bin/env python
import argparse
import json
import os
import time
from pathlib import Path

import mygene
import pandas as pd
from tqdm import tqdm


def parse_args():
    root = Path(os.environ.get("GENESPAR_ROOT", ".")).resolve()
    task_dir = Path(os.environ.get("TASK_DIR", ".")).resolve()
    ap = argparse.ArgumentParser(description="Map released GenePT genes to NCBI Gene IDs via mygene.")
    ap.add_argument("--json", default=str(root / "genePT_zenodo" / "GenePT_embedding_v2" / "NCBI_summary_of_genes.json"))
    ap.add_argument("--outdir", default=str(task_dir / "results" / "ncbi_rescrape"))
    ap.add_argument("--chunk-size", type=int, default=1000)
    ap.add_argument("--sleep", type=float, default=0.2)
    ap.add_argument("--limit", type=int, default=None, help="Optional small test limit.")
    return ap.parse_args()


def choose_hit(query, hits):
    if not hits:
        return None
    query_upper = query.upper()
    for hit in hits:
        if str(hit.get("symbol", "")).upper() == query_upper and "_id" in hit:
            return hit
    for hit in hits:
        if "_id" in hit:
            return hit
    return hits[0]


def main():
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    with Path(args.json).open() as f:
        released = json.load(f)
    genes = list(released.keys())
    if args.limit:
        genes = genes[: args.limit]

    mg = mygene.MyGeneInfo()
    rows = []
    for start in tqdm(range(0, len(genes), args.chunk_size), desc="mygene chunks"):
        chunk = genes[start : start + args.chunk_size]
        try:
            result = mg.querymany(
                chunk,
                scopes="symbol",
                species="human",
                fields="symbol,name,taxid,entrezgene",
                as_dataframe=False,
                verbose=False,
            )
        except Exception as e:
            for g in chunk:
                rows.append({"gene": g, "status": "query_error", "error": repr(e)})
            time.sleep(args.sleep)
            continue

        by_query = {}
        for item in result:
            by_query.setdefault(str(item.get("query", "")), []).append(item)

        for gene in chunk:
            hits = by_query.get(gene, [])
            hit = choose_hit(gene, hits)
            if not hit or hit.get("notfound"):
                rows.append({
                    "gene": gene,
                    "status": "notfound",
                    "n_hits": len(hits),
                    "ncbi_gene_id": "",
                    "mapped_symbol": "",
                    "mapped_name": "",
                    "taxid": "",
                    "error": "",
                })
                continue
            rows.append({
                "gene": gene,
                "status": "mapped",
                "n_hits": len(hits),
                "ncbi_gene_id": str(hit.get("_id", hit.get("entrezgene", ""))),
                "mapped_symbol": str(hit.get("symbol", "")),
                "mapped_name": str(hit.get("name", "")),
                "taxid": str(hit.get("taxid", "")),
                "error": "",
            })
        time.sleep(args.sleep)

    df = pd.DataFrame(rows)
    df.to_csv(outdir / "gene_to_ncbi_id_mapping.tsv", sep="\t", index=False)
    summary = {
        "n_genes": int(len(genes)),
        "n_mapped": int((df["status"] == "mapped").sum()),
        "n_notfound": int((df["status"] == "notfound").sum()),
        "n_query_error": int((df["status"] == "query_error").sum()),
        "json": str(Path(args.json).resolve()),
    }
    with (outdir / "gene_to_ncbi_id_mapping_summary.json").open("w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
