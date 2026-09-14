#!/usr/bin/env python
import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd


SMOKE_GENES = ["ALG14", "RNPC3", "PSMA5", "GSTM1", "CD2"]


def main():
    task_dir = Path(os.environ.get("TASK_DIR", ".")).resolve()
    outbase = task_dir / "results" / "ncbi_rescrape_task006_rescue"
    mapping = pd.read_csv(outbase / "task006_rescue_gene_mapping.tsv", sep="\t", dtype=str).fillna("")
    smoke = mapping[mapping["gene"].isin(SMOKE_GENES)].copy()
    out = outbase / "smoke_rescue_mapping.tsv"
    smoke.to_csv(out, sep="\t", index=False)
    tmp = outbase / "smoke_chunks"
    cmd = [
        sys.executable,
        str(task_dir / "fetch_ncbi_rescue_chunk.py"),
        "--mapping",
        str(out),
        "--outdir",
        str(tmp),
        "--chunk-index",
        "0",
        "--n-chunks",
        "1",
        "--sleep",
        "1.0",
        "--timeout",
        "45",
        "--retries",
        "8",
    ]
    subprocess.check_call(cmd)
    rows = pd.read_csv(tmp / "chunk_000_of_001.tsv", sep="\t", dtype=str).fillna("")
    rows.to_csv(outbase / "smoke_rescue_results.tsv", sep="\t", index=False)
    print(rows[["gene", "ncbi_gene_id", "http_status", "summary_found", "summary_length_chars", "method_or_error", "attempts"]].to_string(index=False))
    print(f"saved {outbase / 'smoke_rescue_results.tsv'}")
    print(json.dumps(json.loads((tmp / "chunk_000_of_001.json").read_text()), indent=2)[:4000])


if __name__ == "__main__":
    main()

