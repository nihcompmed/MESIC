#!/usr/bin/env python
"""Validate the generated Step04 sweep summaries.

This is a file-contract check, not a rerun of RossPCA. It verifies that the
Step04 result folder contains the manifest, RossPCA metrics table, ordinary
PCA baseline metrics, grouped summary, combined model-selection points, and
collector metadata.

Historical defaults checked here are:

    k = 50
    n_rosspca_fits = 404
    n_pca_baseline = 1
    selected_fit_tag = k50_ls1_seed021_random_normalized

The check confirms that every manifest row has a metrics row, that no RossPCA
fits are reported missing by the collector, that all RossPCA and PCA-baseline
rows use `k=50`, and that the expected selected-fit row is present with the
expected lambda/init/seed/core-size values.
"""
from __future__ import annotations

import csv
import json
import os
import argparse
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTBASE = REPO_ROOT / "results" / "step04_rosspca_sweep"


def read_tsv(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def parse_args():
    ap = argparse.ArgumentParser(description="Validate Step04 RossPCA sweep summaries.")
    ap.add_argument("--outbase", default=os.environ.get("ROSS_OUTBASE", str(DEFAULT_OUTBASE)))
    ap.add_argument("--expected-k", type=int, default=int(os.environ.get("ROSS_K", "50")))
    ap.add_argument("--expected-n-rosspca", type=int, default=404)
    ap.add_argument("--expected-n-pca-baseline", type=int, default=1)
    ap.add_argument("--expected-selected-fit-tag", default="k50_ls1_seed021_random_normalized")
    return ap.parse_args()


def main():
    args = parse_args()
    outbase = Path(args.outbase)
    manifest_path = outbase / "manifest" / "rosspca_run_manifest.tsv"
    metrics_path = outbase / "summary" / "rosspca_sweep_metrics.tsv"
    pca_metrics_path = outbase / "summary" / "pca_baseline_metrics.tsv"
    metadata_path = outbase / "summary" / "collect_metadata.json"
    group_path = outbase / "summary" / "rosspca_sweep_group_summary.tsv"
    selection_path = outbase / "summary" / "combined_model_selection_points.tsv"

    for path in [
        manifest_path,
        metrics_path,
        pca_metrics_path,
        metadata_path,
        group_path,
        selection_path,
    ]:
        if not path.exists():
            raise SystemExit(f"Missing required Step 04 output: {path}")

    manifest = read_tsv(manifest_path)
    metrics = read_tsv(metrics_path)
    pca_metrics = read_tsv(pca_metrics_path)
    groups = read_tsv(group_path)
    selection = read_tsv(selection_path)
    meta = json.loads(metadata_path.read_text())

    if len(metrics) != len(manifest):
        raise SystemExit(f"Expected {len(manifest)} RossPCA metrics, found {len(metrics)}")
    if len(metrics) != args.expected_n_rosspca:
        raise SystemExit(f"Expected {args.expected_n_rosspca} RossPCA metrics, found {len(metrics)}")
    if len(pca_metrics) != args.expected_n_pca_baseline:
        raise SystemExit(
            f"Expected {args.expected_n_pca_baseline} PCA baseline row, found {len(pca_metrics)}"
        )
    if int(meta.get("n_rosspca_missing", -1)) != 0:
        raise SystemExit(f"Collector reports missing RossPCA runs: {meta}")

    bad_k = [row for row in metrics if int(float(row["k"])) != args.expected_k]
    if bad_k:
        raise SystemExit(f"Found {len(bad_k)} RossPCA rows with k != {args.expected_k}")
    pca_k = int(float(pca_metrics[0]["k"]))
    if pca_k != args.expected_k:
        raise SystemExit(f"PCA baseline k={pca_k}, expected {args.expected_k}")

    if len(groups) != 8:
        raise SystemExit(f"Expected 8 group summary rows, found {len(groups)}")
    if len(selection) != args.expected_n_rosspca + args.expected_n_pca_baseline:
        raise SystemExit(f"Unexpected model-selection row count: {len(selection)}")

    selected = [
        row for row in selection if row.get("fit_tag") == args.expected_selected_fit_tag
    ]
    if len(selected) != 1:
        raise SystemExit(
            f"Expected one selected-fit row for {args.expected_selected_fit_tag}, found {len(selected)}"
        )
    row = selected[0]
    if row["lambda_score"] != "1.0" or row["lambda_ortho"] != "0.1":
        raise SystemExit(f"Selected row has unexpected lambdas: {row}")
    if row["init"] != "random_normalized" or row["seed"] != "21":
        raise SystemExit(f"Selected row has unexpected init/seed: {row}")
    if row["median_core_size"] != "18.0":
        raise SystemExit(f"Selected row has unexpected median core size: {row}")

    print(
        json.dumps(
            {
                "status": "ok",
                "outbase": str(outbase),
                "n_rosspca_fits": len(metrics),
                "n_pca_baseline": len(pca_metrics),
                "k": args.expected_k,
                "selected_fit_tag": args.expected_selected_fit_tag,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
