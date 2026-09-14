#!/usr/bin/env python
from __future__ import annotations

import json
import os
from pathlib import Path

import pandas as pd


def final_label_column(df: pd.DataFrame) -> str:
    preferred = f"{os.environ.get('FINAL_LABEL_PREFIX', 'spectral')}_final_label"
    for col in [preferred, "spectral_final_label", "leiden_final_label", "final_label"]:
        if col in df.columns:
            return col
    raise SystemExit(f"No final-label column found. Columns were: {list(df.columns)}")


def main() -> None:
    summary_dir = Path(os.environ["SUMMARY_DIR"])
    final_dir = Path(os.environ["FINAL_LABEL_DIR"])
    settings = pd.read_csv(os.environ["CONSENSUS_SETTINGS_TSV"], sep="\t")
    rows = []
    missing = []
    for setting_id in settings["setting_id"].astype(str):
        path = summary_dir / f"consensus_summary__{setting_id}.json"
        if not path.exists() or path.stat().st_size == 0:
            missing.append(str(path))
            continue
        rows.append(json.loads(path.read_text()))
    if missing:
        raise SystemExit(f"Missing {len(missing)} consensus summary files; first: {missing[0]}")
    out = pd.DataFrame(rows)
    out_path = summary_dir / "consensus_setting_summary.tsv"
    out.to_csv(out_path, sep="\t", index=False)

    final_rows = []
    paths = sorted(final_dir.glob("final_consensus_labels__*__threshold_*.tsv"))
    if not paths:
        paths = sorted(final_dir.glob("final_consensus_labels_threshold_*.tsv"))
    for path in paths:
        df = pd.read_csv(path, sep="\t")
        col = final_label_column(df)
        counts = df[col].astype(str).value_counts().rename_axis("label").reset_index(name="n_cells")
        counts["threshold_file"] = path.name
        counts["setting_id"] = df["setting_id"].iloc[0] if "setting_id" in df.columns else ""
        counts["fraction"] = counts["n_cells"] / len(df)
        final_rows.append(counts)
    if final_rows:
        final_counts = pd.concat(final_rows, ignore_index=True)
        final_counts.to_csv(summary_dir / "final_label_counts_by_threshold.tsv", sep="\t", index=False)

    display_cols = [
        "setting_id",
        "n_runs",
        "n_pairwise_comparisons",
        "medoid_seed",
        "median_pairwise_ari_exact",
        "p05_pairwise_ari_exact",
        "median_cell_consensus_confidence",
        "p05_cell_consensus_confidence",
        "n_uncertain_threshold_0p95",
        "frac_uncertain_threshold_0p95",
    ]
    print(out[[c for c in display_cols if c in out.columns]].to_string(index=False))
    if final_rows:
        print()
        print("Final label counts:")
        print(final_counts.to_string(index=False))
    print(out_path)


if __name__ == "__main__":
    main()
