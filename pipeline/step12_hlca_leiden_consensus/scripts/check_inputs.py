#!/usr/bin/env python
from __future__ import annotations

import importlib
import os
from pathlib import Path


def check_module(name: str) -> bool:
    try:
        mod = importlib.import_module(name)
    except Exception as exc:
        print(f"module MISSING: {name}: {exc}")
        return False
    print(f"module OK: {name} {getattr(mod, '__version__', '')}")
    return True


def check_file(label: str, path: str | Path, required: bool = True) -> bool:
    p = Path(path)
    ok = p.exists() and p.stat().st_size > 0
    if ok:
        print(f"{label} OK: {p}")
        return True
    msg = f"{label} missing/empty: {p}"
    if required:
        print(msg)
        return False
    print(f"{msg} (optional)")
    return True


def main() -> None:
    ok = True
    for name in ["numpy", "pandas", "sklearn", "scipy"]:
        ok &= check_module(name)

    leiden_dir = Path(os.environ["LEIDEN_RESULTS_DIR"])
    ok &= check_file("leiden_partition_catalog", leiden_dir / "summary" / "leiden_partition_catalog.tsv")
    metadata_tsv = os.environ.get("Z49_METADATA_TSV", "")
    if metadata_tsv:
        check_file("metadata_tsv", metadata_tsv, required=False)

    if not ok:
        raise SystemExit("Required checks failed.")
    print("All checks passed.")


if __name__ == "__main__":
    main()
