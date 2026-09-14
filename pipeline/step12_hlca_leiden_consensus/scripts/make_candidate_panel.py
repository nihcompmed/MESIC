#!/usr/bin/env python
"""Materialize the recurrent Leiden settings selected for exact ARI checks.

Inputs:
    The Step12b sweep catalog and ``LEIDEN_SETTING_SPECS`` from
    ``step12_env.sh``.

Outputs:
    ``candidate_settings.tsv`` plus the ignored ``candidate_runs.tsv`` listing
    all partition NPZ files selected for the configured candidate settings.

Role:
    Generating preparation script for Step12d. It filters existing sweep
    outputs and does not run Leiden or compute ARI values.
"""

from __future__ import annotations

import os
from pathlib import Path

import pandas as pd


def parse_specs(raw: str) -> list[dict]:
    specs = []
    for item in raw.split(","):
        item = item.strip()
        if not item:
            continue
        parts = item.split(":")
        if len(parts) != 4:
            raise ValueError(f"Bad LEIDEN_SETTING_SPECS item: {item}")
        setting_id, nn, resolution, target_k = parts
        specs.append(
            {
                "setting_id": setting_id,
                "n_neighbors": int(nn),
                "resolution": float(resolution),
                "target_k": target_k if target_k == "all" else int(target_k),
            }
        )
    return specs


def main() -> None:
    outdir = Path(os.environ["OUTDIR"])
    summary_dir = Path(os.environ["SUMMARY_DIR"])
    outdir.mkdir(parents=True, exist_ok=True)
    summary_dir.mkdir(parents=True, exist_ok=True)

    catalog_path = Path(os.environ["LEIDEN_RESULTS_DIR"]) / "summary" / "leiden_partition_catalog.tsv"
    catalog = pd.read_csv(catalog_path, sep="\t")
    specs = parse_specs(os.environ["LEIDEN_SETTING_SPECS"])

    settings = []
    run_tables = []
    for spec in specs:
        runs = catalog[
            (catalog["method"] == "leiden")
            & (catalog["n_neighbors"].astype(int) == spec["n_neighbors"])
            & (catalog["resolution"].round(6) == round(float(spec["resolution"]), 6))
        ].copy()
        if spec["target_k"] != "all":
            runs = runs[runs["n_clusters"].astype(int) == int(spec["target_k"])].copy()
        if runs.empty:
            raise SystemExit(f"No runs found for {spec}")

        runs = runs.sort_values("seed").reset_index(drop=True)
        missing_paths = [p for p in runs["partition_npz"].astype(str) if not Path(p).exists()]
        if missing_paths:
            raise SystemExit(
                "At least one selected partition_npz path is missing on this filesystem. "
                f"Example: {missing_paths[0]}"
            )

        setting = {
            **spec,
            "family": "leiden",
            "method": "leiden",
            "n_runs": int(len(runs)),
            "n_cells": int(runs["n_cells"].iloc[0]),
            "n_clusters_min": int(runs["n_clusters"].min()),
            "n_clusters_max": int(runs["n_clusters"].max()),
            "n_clusters_mode": int(runs["n_clusters"].mode().iloc[0]),
            "target_k_label": str(spec["target_k"]),
        }
        settings.append(setting)
        runs.insert(0, "setting_id", spec["setting_id"])
        run_tables.append(runs)

    settings_df = pd.DataFrame(settings)
    runs_df = pd.concat(run_tables, ignore_index=True)
    settings_df.to_csv(os.environ["CANDIDATE_SETTINGS_TSV"], sep="\t", index=False)
    runs_df.to_csv(os.environ["CANDIDATE_RUNS_TSV"], sep="\t", index=False)

    print(os.environ["CANDIDATE_SETTINGS_TSV"])
    print(settings_df.to_string(index=False))
    print(os.environ["CANDIDATE_RUNS_TSV"])
    print(f"candidate runs: {len(runs_df)}")


if __name__ == "__main__":
    main()
