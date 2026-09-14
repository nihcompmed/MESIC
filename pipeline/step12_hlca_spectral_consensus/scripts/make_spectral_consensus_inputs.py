#!/usr/bin/env python
from __future__ import annotations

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


def main() -> None:
    outdir = Path(os.environ["OUTDIR"])
    summary_dir = Path(os.environ["SUMMARY_DIR"])
    outdir.mkdir(parents=True, exist_ok=True)
    summary_dir.mkdir(parents=True, exist_ok=True)

    catalog_path = Path(os.environ["SPECTRAL_ASSIGNMENT_CATALOG"])
    catalog = pd.read_csv(catalog_path, sep="\t")
    k = int(os.environ["SPECTRAL_FINAL_K"])
    expected = int(os.environ["SPECTRAL_EXPECTED_RUNS_PER_NN"])
    require_exact = os.environ.get("SPECTRAL_REQUIRE_EXACT_RUNS", "1") == "1"

    settings_rows = []
    run_frames = []
    for nn in parse_ints(os.environ["SPECTRAL_CONSENSUS_N_NEIGHBORS"]):
        setting_id = f"spectral_nn{nn}_k{k:02d}_exact{k}"
        runs = catalog[
            (catalog["method"].astype(str) == "spectral_precomputed")
            & (catalog["n_neighbors"].astype(int) == nn)
            & (catalog["k"].astype(int) == k)
            & (catalog["n_clusters"].astype(int) == k)
        ].sort_values("seed").copy()

        if runs.empty:
            raise SystemExit(f"No exact-k spectral runs selected for nn={nn}, k={k}.")
        if require_exact and len(runs) != expected:
            raise SystemExit(f"nn={nn}, k={k}: expected {expected} exact-k runs, found {len(runs)}")
        missing_paths = [p for p in runs["partition_npz"].astype(str) if not Path(p).exists()]
        if missing_paths:
            raise SystemExit(f"Partition path missing on this filesystem: {missing_paths[0]}")

        if runs["n_cells"].astype(int).nunique() != 1:
            raise SystemExit(f"nn={nn}, k={k}: selected runs have inconsistent n_cells")

        settings_rows.append(
            {
                "setting_id": setting_id,
                "family": "spectral",
                "method": "spectral_precomputed",
                "n_neighbors": nn,
                "k": k,
                "n_runs": int(len(runs)),
                "n_cells": int(runs["n_cells"].iloc[0]),
                "seed_min": int(runs["seed"].min()),
                "seed_max": int(runs["seed"].max()),
                "selection": "exact_k_only",
                "source_catalog": str(catalog_path),
            }
        )
        runs.insert(0, "setting_id", setting_id)
        run_frames.append(runs)

    settings = pd.DataFrame(settings_rows)
    all_runs = pd.concat(run_frames, ignore_index=True)
    settings.to_csv(os.environ["CONSENSUS_SETTINGS_TSV"], sep="\t", index=False)
    all_runs.to_csv(os.environ["CONSENSUS_RUNS_TSV"], sep="\t", index=False)
    print(os.environ["CONSENSUS_SETTINGS_TSV"])
    print(settings.to_string(index=False))
    print(os.environ["CONSENSUS_RUNS_TSV"])
    print(f"selected exact-k runs: {len(all_runs)}")


if __name__ == "__main__":
    main()
