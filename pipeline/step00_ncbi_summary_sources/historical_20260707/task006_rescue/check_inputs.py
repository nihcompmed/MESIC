#!/usr/bin/env python
import importlib
import os
import sys
from pathlib import Path


def main():
    root = Path(os.environ.get("GENESPAR_ROOT", ".")).resolve()
    task_dir = Path(os.environ.get("TASK_DIR", ".")).resolve()
    print(f"Python={sys.executable}")
    print(f"GENESPAR_ROOT={root}")
    print(f"TASK_DIR={task_dir}")
    ok = True
    for mod in ["requests", "bs4", "html2text", "pandas", "tqdm"]:
        try:
            m = importlib.import_module(mod)
            print(f"module OK: {mod} {getattr(m, '__version__', '')}")
        except Exception as e:
            print(f"MISSING: python module {mod}: {e}")
            ok = False

    paths = [
        root / "genePT_zenodo" / "GenePT_embedding_v2" / "NCBI_summary_of_genes.json",
        root / "GeneSPARbiowulf" / "biowulf20260707_task005" / "results" / "ncbi_rescrape_task005_repair" / "NCBI_summary_of_genes_current_rescrape_task005_repaired.json",
        root / "GeneSPARbiowulf" / "biowulf20260707_task005" / "results" / "ncbi_rescrape_task005_repair" / "summary" / "ncbi_task005_repaired_current_vs_genept_released_all_genes.tsv",
        root / "GeneSPARbiowulf" / "biowulf20260707_task005" / "results" / "ncbi_rescrape_task005_repair" / "gene_to_ncbi_id_mapping.tsv",
    ]
    for path in paths:
        if path.exists():
            print(f"file OK: {path}")
        else:
            print(f"MISSING: {path}")
            ok = False
    if not ok:
        raise SystemExit(2)
    print("All checks passed.")


if __name__ == "__main__":
    main()

