#!/usr/bin/env python
from __future__ import annotations

import json
import os
from pathlib import Path

import pandas as pd


def main() -> None:
    metadata_dir = Path(os.environ["METADATA_DIR"])
    summary_dir = Path(os.environ["SUMMARY_DIR"])
    count_dir = Path(os.environ["CLUSTER_COUNT_DIR"])
    grid = pd.read_csv(os.environ["GRID_TSV"], sep="\t")
    rows = []
    for path in sorted(metadata_dir.glob("spectral_*.json")):
        rows.append(json.loads(path.read_text()))
    if not rows:
        raise SystemExit(f"No metadata JSON files found in {metadata_dir}")
    catalog_all = pd.DataFrame(rows)
    grid_run_ids = set(grid["run_id"])
    extra = catalog_all[~catalog_all["run_id"].isin(grid_run_ids)].copy()
    if not extra.empty:
        extra.to_csv(summary_dir / "extra_metadata_not_in_current_grid.tsv", sep="\t", index=False)
    catalog = catalog_all[catalog_all["run_id"].isin(grid_run_ids)].copy()
    if catalog.empty:
        raise SystemExit("No metadata JSON files match the current grid.")
    catalog.to_csv(summary_dir / "spectral_assignment_partition_catalog.tsv", sep="\t", index=False)

    done = set(catalog["run_id"])
    audit = grid[["run_id", "k", "seed", "n_neighbors", "embedding_npz"]].copy()
    audit["status"] = ["DONE" if x in done else "NOT_DONE" for x in audit["run_id"]]
    audit.to_csv(summary_dir / "completion_audit.tsv", sep="\t", index=False)

    summary = (
        catalog.groupby(["n_neighbors", "k"], as_index=False)
        .agg(
            n_runs=("run_id", "count"),
            n_clusters_min=("n_clusters", "min"),
            n_clusters_median=("n_clusters", "median"),
            n_clusters_max=("n_clusters", "max"),
            max_cluster_fraction_max=("max_cluster_fraction", "max"),
            fit_seconds_median=("fit_seconds", "median"),
            inertia_median=("inertia", "median"),
        )
        .sort_values(["n_neighbors", "k"])
    )
    summary.to_csv(summary_dir / "spectral_assignment_cluster_count_summary.tsv", sep="\t", index=False)

    current_count_ids = set(catalog["run_id"])
    count_rows = []
    for path in sorted(count_dir.glob("spectral_*.tsv")):
        if path.stem in current_count_ids:
            count_rows.append(pd.read_csv(path, sep="\t"))
    if count_rows:
        pd.concat(count_rows, ignore_index=True).to_csv(
            summary_dir / "spectral_assignment_cluster_counts_all.tsv",
            sep="\t",
            index=False,
        )

    print(f"wrote {summary_dir / 'completion_audit.tsv'}")
    print(audit["status"].value_counts().to_string())
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
