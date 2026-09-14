#!/usr/bin/env python
import importlib
import os
import sys
from pathlib import Path


def main():
    root = Path(os.environ.get("GENESPAR_ROOT", ".")).resolve()
    required_modules = ["requests", "bs4", "html2text", "mygene", "pandas", "tqdm"]
    missing = []

    print(f"Python={sys.executable}")
    print(f"GENESPAR_ROOT={root}")
    for mod in required_modules:
        try:
            m = importlib.import_module(mod)
            print(f"module OK: {mod} {getattr(m, '__version__', '')}")
        except Exception as e:
            missing.append(f"python module {mod}: {e}")

    required_files = [
        root / "genePT_zenodo" / "GenePT_embedding_v2" / "NCBI_summary_of_genes.json",
        root / "GenePT-main" / "request_ncbi_text_for_genes.ipynb",
    ]
    for p in required_files:
        if p.exists():
            print(f"file OK: {p}")
        else:
            missing.append(f"file missing: {p}")

    if missing:
        print("\nMISSING:")
        for item in missing:
            print(f"  {item}")
        raise SystemExit(2)

    print("\nAll checks passed.")


if __name__ == "__main__":
    main()
