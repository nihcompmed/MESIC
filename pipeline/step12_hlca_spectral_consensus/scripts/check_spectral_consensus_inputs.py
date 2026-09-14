#!/usr/bin/env python
from __future__ import annotations

import importlib
import os
from pathlib import Path

import pandas as pd


def parse_ints(value: str) -> list[int]:
    out: list[int] = []
    for token in value.split(","):
        token = token.strip()
        if token:
            out.append(int(token))
    return sorted(set(out))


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
    if required:
        print(f"{label} MISSING/empty: {p}")
        return False
    print(f"{label} missing/empty: {p} (optional)")
    return True


def main() -> None:
    ok = True
    for name in ["numpy", "pandas", "sklearn", "scipy"]:
        ok &= check_module(name)

    catalog_path = Path(os.environ["SPECTRAL_ASSIGNMENT_CATALOG"])
    ok &= check_file("spectral assignment catalog", catalog_path)
    check_file("metadata_npz", os.environ.get("METADATA_NPZ", ""), required=False)
    metadata_tsv = os.environ.get("Z49_METADATA_TSV", "")
    if metadata_tsv:
        check_file("metadata_tsv", metadata_tsv, required=False)
    if not ok:
        raise SystemExit("Required checks failed.")

    catalog = pd.read_csv(catalog_path, sep="\t")
    required_cols = {"method", "n_neighbors", "k", "seed", "n_clusters", "n_cells", "partition_npz", "run_id"}
    missing_cols = required_cols - set(catalog.columns)
    if missing_cols:
        raise SystemExit(f"catalog missing columns: {sorted(missing_cols)}")

    expected = int(os.environ["SPECTRAL_EXPECTED_RUNS_PER_NN"])
    require_exact = os.environ.get("SPECTRAL_REQUIRE_EXACT_RUNS", "1") == "1"
    k = int(os.environ["SPECTRAL_FINAL_K"])
    rows = []
    for nn in parse_ints(os.environ["SPECTRAL_CONSENSUS_N_NEIGHBORS"]):
        sub = catalog[
            (catalog["method"].astype(str) == "spectral_precomputed")
            & (catalog["n_neighbors"].astype(int) == nn)
            & (catalog["k"].astype(int) == k)
            & (catalog["n_clusters"].astype(int) == k)
        ].copy()
        n_runs = len(sub)
        rows.append({"n_neighbors": nn, "k": k, "exact_k_runs": n_runs})
        if require_exact and n_runs != expected:
            raise SystemExit(f"nn={nn}, k={k}: expected {expected} exact-k runs, found {n_runs}")
        if n_runs == 0:
            raise SystemExit(f"nn={nn}, k={k}: no exact-k spectral runs selected")
        missing_paths = [p for p in sub["partition_npz"].astype(str).head(20) if not Path(p).exists()]
        if missing_paths:
            raise SystemExit(f"partition path missing on this filesystem: {missing_paths[0]}")

    print(pd.DataFrame(rows).to_string(index=False))
    print("All checks passed.")


if __name__ == "__main__":
    main()
