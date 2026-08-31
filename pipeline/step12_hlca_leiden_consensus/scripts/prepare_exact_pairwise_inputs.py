#!/usr/bin/env python
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd

from partition_metrics import dense_codes, load_labels


def parse_setting_ids() -> list[str]:
    return [x.strip() for x in os.environ["EXACT_PAIRWISE_SETTING_IDS"].split(",") if x.strip()]


def comb2(x: np.ndarray) -> np.ndarray:
    x64 = x.astype(np.int64, copy=False)
    return x64 * (x64 - 1) // 2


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
        if (
            os.environ.get("FORCE_RERUN", "0") != "1"
            and matrix_path.exists()
            and runs_path.exists()
            and stats_path.exists()
            and matrix_path.stat().st_size > 0
        ):
            print(f"[skip] prepared labels for {setting_id}", flush=True)
            stats = pd.read_csv(stats_path, sep="\t")
            rows.append(
                {
                    "setting_id": setting_id,
                    "n_runs": int(len(runs)),
                    "n_cells": int(stats["n_cells"].iloc[0]),
                    "labels_npy": str(matrix_path),
                    "runs_tsv": str(runs_path),
                    "label_stats_tsv": str(stats_path),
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
            }
        )
        print(f"[done] prepared labels for {setting_id}: {matrix_path}", flush=True)

    manifest = pd.DataFrame(rows)
    manifest_path = labels_dir / "exact_pairwise_label_manifest.tsv"
    manifest.to_csv(manifest_path, sep="\t", index=False)
    print(manifest_path)


if __name__ == "__main__":
    main()
