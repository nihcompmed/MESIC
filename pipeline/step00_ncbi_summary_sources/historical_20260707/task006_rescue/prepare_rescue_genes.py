#!/usr/bin/env python
import json
import os
from pathlib import Path

import pandas as pd


def main():
    root = Path(os.environ.get("GENESPAR_ROOT", ".")).resolve()
    task_dir = Path(os.environ.get("TASK_DIR", ".")).resolve()
    task005 = root / "GeneSPARbiowulf" / "biowulf20260707_task005" / "results" / "ncbi_rescrape_task005_repair"
    all_genes = pd.read_csv(
        task005 / "summary" / "ncbi_task005_repaired_current_vs_genept_released_all_genes.tsv",
        sep="\t",
        dtype=str,
    ).fillna("")
    mapping = pd.read_csv(task005 / "gene_to_ncbi_id_mapping.tsv", sep="\t", dtype=str).fillna("")
    rescue = all_genes[
        (all_genes["released_has_summary"] == "True")
        & (all_genes["current_has_summary"] == "False")
    ].copy()
    rescue = rescue[["gene", "released_body_length", "released_text", "current_text"]].merge(
        mapping,
        on="gene",
        how="left",
    )
    outbase = task_dir / "results" / "ncbi_rescrape_task006_rescue"
    outbase.mkdir(parents=True, exist_ok=True)
    out = outbase / "task006_rescue_gene_mapping.tsv"
    rescue.to_csv(out, sep="\t", index=False)
    summary = {
        "n_rescue_genes": int(len(rescue)),
        "n_mapped": int((rescue["status"] == "mapped").sum()),
        "n_unmapped": int((rescue["status"] != "mapped").sum()),
        "out_mapping": str(out.resolve()),
    }
    (outbase / "task006_rescue_gene_summary.json").write_text(json.dumps(summary, indent=2))
    pd.DataFrame([summary]).to_csv(outbase / "task006_rescue_gene_summary.tsv", sep="\t", index=False)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

