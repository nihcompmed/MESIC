#!/usr/bin/env python
"""Pack selected Step12 partitions for exact pairwise-ARI jobs.

Inputs:
    ``candidate_runs.tsv`` from ``make_candidate_panel.py`` and partition NPZ
    files produced by the Step12a Leiden sweep.

Outputs:
    Ignored label matrices, run tables, label-stat TSV files, and an
    ``exact_pairwise_label_manifest.tsv`` under the pairwise-ARI directory.

Role:
    Generating preparation script for Step12d. It converts partition labels to
    dense uint8 rows so chunk jobs can compute exact all-pairs ARI efficiently.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from partition_metrics import dense_codes, load_labels
from runtime_provenance import package_versions, threading_report


def parse_setting_ids() -> list[str]:
    return [x.strip() for x in os.environ["EXACT_PAIRWISE_SETTING_IDS"].split(",") if x.strip()]


def comb2(x: np.ndarray) -> np.ndarray:
    x64 = x.astype(np.int64, copy=False)
    return x64 * (x64 - 1) // 2


def validate_prepared_label_bundle(
    matrix_path: Path,
    runs_path: Path,
    stats_path: Path,
    expected_runs: pd.DataFrame,
) -> int | None:
    required = [matrix_path, runs_path, stats_path]
    if not all(path.exists() and path.stat().st_size > 0 for path in required):
        return None
    labels = np.load(matrix_path, mmap_mode="r")
    stats = pd.read_csv(stats_path, sep="\t")
    runs_written = pd.read_csv(runs_path, sep="\t")
    if labels.ndim != 2:
        raise SystemExit(f"Prepared label matrix {matrix_path} must be 2D, got {labels.shape}")
    if labels.shape[0] != len(expected_runs):
        raise SystemExit(f"{matrix_path} rows={labels.shape[0]} but expected {len(expected_runs)} runs")
    if len(stats) != len(expected_runs) or len(runs_written) != len(expected_runs):
        raise SystemExit(f"Prepared label bundle row count mismatch for {matrix_path}")
    if stats["run_id"].astype(str).tolist() != expected_runs["run_id"].astype(str).tolist():
        raise SystemExit(f"Prepared label stats run order mismatch for {matrix_path}")
    if runs_written["run_id"].astype(str).tolist() != expected_runs["run_id"].astype(str).tolist():
        raise SystemExit(f"Prepared label runs table order mismatch for {matrix_path}")
    if int(stats["n_cells"].min()) != int(stats["n_cells"].max()) or int(stats["n_cells"].iloc[0]) != labels.shape[1]:
        raise SystemExit(f"Prepared label stats n_cells mismatch for {matrix_path}")
    return int(labels.shape[1])


def main() -> None:
    outdir = Path(os.environ["OUTDIR"])
    labels_dir = outdir / "exact_pairwise_labels"
    summary_dir = Path(os.environ["SUMMARY_DIR"])
    labels_dir.mkdir(parents=True, exist_ok=True)
    summary_dir.mkdir(parents=True, exist_ok=True)

    runs_all = pd.read_csv(os.environ["CANDIDATE_RUNS_TSV"], sep="\t")
    setting_ids = parse_setting_ids()
    rows = []
    for setting_id in setting_ids:
        runs = runs_all[runs_all["setting_id"] == setting_id].sort_values("seed").reset_index(drop=True)
        if runs.empty:
            raise SystemExit(f"No runs for setting_id={setting_id}")

        matrix_path = labels_dir / f"labels_dense_uint8__{setting_id}.npy"
        runs_path = labels_dir / f"runs__{setting_id}.tsv"
        stats_path = labels_dir / f"label_stats__{setting_id}.tsv"
        n_cells_existing = None
        if os.environ.get("FORCE_RERUN", "0") != "1":
            n_cells_existing = validate_prepared_label_bundle(matrix_path, runs_path, stats_path, runs)
        if n_cells_existing is not None:
            print(f"[skip] prepared labels for {setting_id}", flush=True)
            rows.append(
                {
                    "setting_id": setting_id,
                    "n_runs": int(len(runs)),
                    "n_cells": n_cells_existing,
                    "labels_npy": str(matrix_path),
                    "runs_tsv": str(runs_path),
                    "label_stats_tsv": str(stats_path),
                    "threading_json": json.dumps(threading_report("step12d_prepare_exact_pairwise_inputs")),
                    "package_versions_json": json.dumps(package_versions(["numpy", "pandas"])),
                }
            )
            continue

        first = load_labels(runs["partition_npz"].iloc[0])
        n_runs = len(runs)
        n_cells = len(first)
        mat = np.lib.format.open_memmap(matrix_path, mode="w+", dtype=np.uint8, shape=(n_runs, n_cells))
        stat_rows = []
        for idx, row in enumerate(runs.itertuples(index=False)):
            raw = first if idx == 0 else load_labels(row.partition_npz)
            if len(raw) != n_cells:
                raise SystemExit(f"n_cells mismatch for {row.run_id}: {len(raw)} != {n_cells}")
            codes, values = dense_codes(raw)
            if len(values) > 255:
                raise SystemExit(f"Too many clusters for uint8 labels: {row.run_id} has {len(values)}")
            mat[idx, :] = codes.astype(np.uint8, copy=False)
            counts = np.bincount(codes, minlength=len(values))
            stat_rows.append(
                {
                    "setting_id": setting_id,
                    "run_index": idx,
                    "run_id": row.run_id,
                    "seed": int(row.seed),
                    "n_cells": n_cells,
                    "n_clusters": int(len(values)),
                    "row_comb2_sum": int(comb2(counts).sum()),
                }
            )
            if (idx + 1) % 100 == 0:
                print(f"[{setting_id}] packed {idx + 1}/{n_runs} label arrays", flush=True)
        mat.flush()
        stats = pd.DataFrame(stat_rows)
        stats.to_csv(stats_path, sep="\t", index=False)
        runs.to_csv(runs_path, sep="\t", index=False)
        rows.append(
            {
                "setting_id": setting_id,
                "n_runs": int(n_runs),
                "n_cells": int(n_cells),
                "labels_npy": str(matrix_path),
                "runs_tsv": str(runs_path),
                "label_stats_tsv": str(stats_path),
                "threading_json": json.dumps(threading_report("step12d_prepare_exact_pairwise_inputs")),
                "package_versions_json": json.dumps(package_versions(["numpy", "pandas"])),
            }
        )
        print(f"[done] prepared labels for {setting_id}: {matrix_path}", flush=True)

    manifest = pd.DataFrame(rows)
    manifest_path = labels_dir / "exact_pairwise_label_manifest.tsv"
    manifest.to_csv(manifest_path, sep="\t", index=False)
    print(manifest_path)


if __name__ == "__main__":
    main()
