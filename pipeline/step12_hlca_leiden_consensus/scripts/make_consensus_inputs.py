#!/usr/bin/env python
"""Select Step12e exact-k Leiden runs for final consensus.

Inputs:
    The Step12b sweep catalog and final-selection variables from
    ``step12_env.sh``: ``LEIDEN_FINAL_N_NEIGHBORS``,
    ``LEIDEN_FINAL_RESOLUTION``, and ``LEIDEN_FINAL_K``.

Outputs:
    ``consensus_settings.tsv`` plus the ignored ``consensus_runs.tsv`` listing
    the exact-k partition NPZ files used by the final consensus job.

Role:
    Generating preparation script. It selects completed sweep partitions but
    does not compute pairwise ARI or final labels.
"""

from __future__ import annotations

import os
from pathlib import Path

import pandas as pd


def main() -> None:
    outdir = Path(os.environ["OUTDIR"])
    summary_dir = Path(os.environ["SUMMARY_DIR"])
    outdir.mkdir(parents=True, exist_ok=True)
    summary_dir.mkdir(parents=True, exist_ok=True)

    catalog_path = Path(os.environ["LEIDEN_RESULTS_DIR"]) / "summary" / "leiden_partition_catalog.tsv"
    catalog = pd.read_csv(catalog_path, sep="\t")

    leiden_nn = int(os.environ["LEIDEN_FINAL_N_NEIGHBORS"])
    leiden_resolution = float(os.environ["LEIDEN_FINAL_RESOLUTION"])
    leiden_k = int(os.environ["LEIDEN_FINAL_K"])
    setting_id = f"leiden_nn{leiden_nn}_r{str(leiden_resolution).replace('.', 'p')}_exact{leiden_k}"

    runs = catalog[
        (catalog["method"] == "leiden")
        & (catalog["n_neighbors"].astype(int) == leiden_nn)
        & (catalog["resolution"].round(6) == round(leiden_resolution, 6))
        & (catalog["n_clusters"].astype(int) == leiden_k)
    ].sort_values("seed").copy()

    if runs.empty:
        raise SystemExit("No Leiden exact-K runs selected.")

    missing_paths = [p for p in runs["partition_npz"].astype(str) if not Path(p).exists()]
    if missing_paths:
        raise SystemExit(f"Partition path missing on this filesystem: {missing_paths[0]}")

    settings = pd.DataFrame(
        [
            {
                "setting_id": setting_id,
                "family": "leiden",
                "method": "leiden",
                "n_neighbors": leiden_nn,
                "resolution": leiden_resolution,
                "k": leiden_k,
                "n_runs": int(len(runs)),
                "n_cells": int(runs["n_cells"].iloc[0]),
                "seed_min": int(runs["seed"].min()),
                "seed_max": int(runs["seed"].max()),
                "selection": "exact_k_only",
                "source_catalog": str(catalog_path),
            }
        ]
    )

    runs.insert(0, "setting_id", setting_id)
    settings.to_csv(os.environ["CONSENSUS_SETTINGS_TSV"], sep="\t", index=False)
    runs.to_csv(os.environ["CONSENSUS_RUNS_TSV"], sep="\t", index=False)
    print(os.environ["CONSENSUS_SETTINGS_TSV"])
    print(settings.to_string(index=False))
    print(os.environ["CONSENSUS_RUNS_TSV"])
    print(f"selected exact-k runs: {len(runs)}")


if __name__ == "__main__":
    main()
