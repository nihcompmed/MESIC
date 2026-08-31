#!/usr/bin/env python
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd


def parse_setting_ids() -> list[str]:
    return [x.strip() for x in os.environ["EXACT_PAIRWISE_SETTING_IDS"].split(",") if x.strip()]


def main() -> None:
    outdir = Path(os.environ["OUTDIR"])
    summary_dir = Path(os.environ["SUMMARY_DIR"])
    chunk_root = outdir / "exact_pairwise_chunks"
    label_manifest = pd.read_csv(outdir / "exact_pairwise_labels" / "exact_pairwise_label_manifest.tsv", sep="\t")
    settings = pd.read_csv(os.environ["CANDIDATE_SETTINGS_TSV"], sep="\t")
    manifest = pd.read_csv(summary_dir / "exact_pairwise_swarm_manifest.tsv", sep="\t")

    rows = []
    for setting_id in parse_setting_ids():
        expected = manifest[manifest["setting_id"] == setting_id].copy()
        if expected.empty:
            raise SystemExit(f"No exact-pairwise manifest rows for {setting_id}")
        arrays = []
        chunk_summaries = []
        missing = []
        for chunk in expected.itertuples(index=False):
            npz_path = chunk_root / setting_id / f"exact_pairwise_ari__{setting_id}__chunk{int(chunk.chunk_index):04d}.npz"
            tsv_path = chunk_root / setting_id / f"exact_pairwise_ari__{setting_id}__chunk{int(chunk.chunk_index):04d}.summary.tsv"
            if not npz_path.exists() or npz_path.stat().st_size == 0:
                missing.append(str(npz_path))
                continue
            with np.load(npz_path) as zf:
                arrays.append(np.asarray(zf["ari"], dtype=np.float64))
            if tsv_path.exists():
                chunk_summaries.append(pd.read_csv(tsv_path, sep="\t"))
        if missing:
            raise SystemExit(f"Missing {len(missing)} chunk outputs for {setting_id}; first: {missing[0]}")

        ari = np.concatenate(arrays)
        n_runs = int(label_manifest.loc[label_manifest["setting_id"] == setting_id, "n_runs"].iloc[0])
        expected_pairs = n_runs * (n_runs - 1) // 2
        if len(ari) != expected_pairs:
            raise SystemExit(f"{setting_id}: got {len(ari)} ARIs, expected {expected_pairs}")

        setting_info = settings[settings["setting_id"] == setting_id].iloc[0].to_dict()
        rows.append(
            {
                **setting_info,
                "setting_id": setting_id,
                "n_runs_exact_pairwise": n_runs,
                "n_pairwise_comparisons_exact": int(len(ari)),
                "median_pairwise_ari_exact_all_pairs": float(np.median(ari)),
                "mean_pairwise_ari_exact_all_pairs": float(np.mean(ari)),
                "p01_pairwise_ari_exact_all_pairs": float(np.quantile(ari, 0.01)),
                "p05_pairwise_ari_exact_all_pairs": float(np.quantile(ari, 0.05)),
                "p10_pairwise_ari_exact_all_pairs": float(np.quantile(ari, 0.10)),
                "p90_pairwise_ari_exact_all_pairs": float(np.quantile(ari, 0.90)),
                "p95_pairwise_ari_exact_all_pairs": float(np.quantile(ari, 0.95)),
                "p99_pairwise_ari_exact_all_pairs": float(np.quantile(ari, 0.99)),
                "min_pairwise_ari_exact_all_pairs": float(np.min(ari)),
                "max_pairwise_ari_exact_all_pairs": float(np.max(ari)),
                "frac_pairwise_ari_ge_0p95": float((ari >= 0.95).mean()),
                "frac_pairwise_ari_ge_0p90": float((ari >= 0.90).mean()),
            }
        )
        if chunk_summaries:
            chunk_df = pd.concat(chunk_summaries, ignore_index=True)
            chunk_df.to_csv(summary_dir / f"exact_pairwise_chunk_summary__{setting_id}.tsv", sep="\t", index=False)

    summary = pd.DataFrame(rows).sort_values("setting_id")
    out_path = summary_dir / "exact_pairwise_ari_summary.tsv"
    summary.to_csv(out_path, sep="\t", index=False)
    cols = [
        "setting_id",
        "n_runs_exact_pairwise",
        "n_pairwise_comparisons_exact",
        "n_clusters_min",
        "n_clusters_max",
        "median_pairwise_ari_exact_all_pairs",
        "p05_pairwise_ari_exact_all_pairs",
        "frac_pairwise_ari_ge_0p95",
    ]
    print(summary[[c for c in cols if c in summary.columns]].to_string(index=False))
    print(out_path)


if __name__ == "__main__":
    main()
