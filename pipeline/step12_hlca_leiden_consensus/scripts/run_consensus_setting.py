#!/usr/bin/env python
"""Build one Step12e Leiden consensus label set.

Inputs:
    ``consensus_settings.tsv`` and ignored ``consensus_runs.tsv`` from
    ``make_consensus_inputs.py``, partition NPZ files from the Step12a sweep,
    and optional HLCA metadata supplied through ``METADATA_NPZ`` or
    ``Z49_METADATA_TSV`` for enriched row-level label export.

Outputs:
    Exact within-setting pairwise ARI values, medoid scores, cluster-ID mapping
    to the medoid partition, per-cell consensus confidence, thresholded final
    label TSV files, and a compact consensus summary JSON.

Role:
    Heavy generating script for the final Step12 consensus branch. It reuses a
    complete existing consensus summary/output bundle unless ``FORCE_RERUN=1``.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd

from partition_metrics import (
    ari_dense_uint8,
    comb2_sum,
    dense_codes,
    load_labels,
    match_to_reference,
    rank_cluster_names,
)
from runtime_provenance import package_versions, threading_report


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--setting-id", required=True)
    return parser.parse_args()


def threshold_tag(threshold: float) -> str:
    return f"{threshold:.2f}".replace(".", "p")


def existing_consensus_is_complete(summary_path: Path, setting_id: str, thresholds: list[float]) -> bool:
    if not summary_path.exists() or summary_path.stat().st_size == 0:
        return False
    summary = json.loads(summary_path.read_text())
    if summary.get("setting_id") != setting_id:
        raise SystemExit(f"Existing {summary_path} setting_id={summary.get('setting_id')!r}, expected {setting_id!r}")
    required_summary_paths = [
        "cell_confidence_tsv",
        "cluster_summary_tsv",
        "cluster_label_mapping_tsv",
    ]
    missing = []
    for key in required_summary_paths:
        raw = summary.get(key, "")
        if not raw or not Path(raw).exists() or Path(raw).stat().st_size == 0:
            missing.append(key)
    medoid_path = summary_path.parent / f"medoid_scores__{setting_id}.tsv"
    if not medoid_path.exists() or medoid_path.stat().st_size == 0:
        missing.append(str(medoid_path))
    ari_path = Path(os.environ["ARI_VECTOR_DIR"]) / f"within_method_pairwise_ari__{setting_id}.npz"
    if not ari_path.exists() or ari_path.stat().st_size == 0:
        missing.append(str(ari_path))
    for threshold in thresholds:
        key = f"final_labels_tsv_threshold_{threshold_tag(threshold)}"
        raw = summary.get(key, "")
        if not raw or not Path(raw).exists() or Path(raw).stat().st_size == 0:
            missing.append(key)
    if missing:
        print(f"[rerun_incomplete] {summary_path} has missing companions: {missing[0]}", flush=True)
        return False
    if "threading" not in summary or "package_versions" not in summary:
        print(f"[warn_existing_without_provenance] {summary_path} lacks runtime provenance", flush=True)
    return True


def read_metadata(n_cells: int) -> pd.DataFrame:
    base = pd.DataFrame({"cell_index": np.arange(n_cells, dtype=np.int32)})
    npz_path_raw = os.environ.get("METADATA_NPZ", "")
    if npz_path_raw:
        npz_path = Path(npz_path_raw)
        if npz_path.exists() and npz_path.stat().st_size > 0:
            wanted_npz = [
                "row_index",
                "cell_ids",
                "cell_type",
                "ann_level_1",
                "ann_level_2",
                "ann_level_3",
                "ann_level_4",
                "ann_level_5",
                "ann_finest_level",
                "reannotation_type",
                "scanvi_label",
                "disease",
                "lung_condition",
                "dataset",
                "donor_id",
                "assay",
                "tissue",
            ]
            cols = {}
            with np.load(npz_path, allow_pickle=True) as zf:
                for key in wanted_npz:
                    if key not in zf.files:
                        continue
                    values = np.asarray(zf[key])
                    if len(values) != n_cells:
                        print(f"[warn] metadata key {key} has {len(values)} rows but n_cells={n_cells}; skipping", flush=True)
                        continue
                    out_key = "cell_id" if key == "cell_ids" else key
                    cols[out_key] = values.astype(str) if key != "row_index" else values.astype(np.int64)
            if cols:
                return pd.concat([base, pd.DataFrame(cols)], axis=1)

    tsv_path_raw = os.environ.get("Z49_METADATA_TSV", "")
    if not tsv_path_raw:
        return base
    path = Path(tsv_path_raw)
    if not path.exists() or path.stat().st_size == 0:
        return base
    wanted = {
        "row_index",
        "cell_id",
        "cell_type",
        "ann_level_1",
        "ann_level_2",
        "ann_level_3",
        "ann_finest_level",
        "dataset",
        "donor_id",
        "disease",
        "lung_condition",
        "z49_umap_1",
        "z49_umap_2",
    }
    meta = pd.read_csv(path, sep="\t", usecols=lambda c: c in wanted)
    if len(meta) != n_cells:
        print(f"[warn] metadata rows={len(meta)} but n_cells={n_cells}; omitting metadata", flush=True)
        return base
    return pd.concat([base, meta.reset_index(drop=True)], axis=1)


def write_confidence_plots(cell_df: pd.DataFrame, setting_id: str, thresholds: list[float]) -> list[str]:
    coord_pairs = [
        ("newP_corefiltered_umap_1", "newP_corefiltered_umap_2", "new P core-filtered UMAP"),
        ("newP_z49_umap_1", "newP_z49_umap_2", "new P Z49 UMAP"),
        ("z49_umap_1", "z49_umap_2", "Z49 UMAP"),
        ("umap_1", "umap_2", "UMAP"),
    ]
    coord = next(((xcol, ycol, label) for xcol, ycol, label in coord_pairs if xcol in cell_df.columns and ycol in cell_df.columns), None)
    if coord is None:
        return []
    x_col, y_col, coord_label = coord
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"[warn] matplotlib unavailable; skipping plots: {exc}", flush=True)
        return []

    outputs = []
    figdir = Path(os.environ["FIGURE_DIR"])
    figdir.mkdir(parents=True, exist_ok=True)
    x = cell_df[x_col].to_numpy()
    y = cell_df[y_col].to_numpy()
    conf = cell_df["consensus_confidence"].to_numpy()
    order = np.argsort(conf)

    fig, ax = plt.subplots(figsize=(8.5, 7.0), dpi=180)
    sc = ax.scatter(x[order], y[order], c=conf[order], s=0.7, cmap="viridis", vmin=0, vmax=1, linewidths=0)
    ax.set_title(f"{setting_id}: per-cell consensus confidence")
    ax.set_xlabel(f"{coord_label} 1")
    ax.set_ylabel(f"{coord_label} 2")
    ax.set_aspect("equal", adjustable="box")
    cbar = fig.colorbar(sc, ax=ax, fraction=0.03, pad=0.02)
    cbar.set_label("consensus confidence")
    fig.tight_layout()
    for ext in ["png", "pdf"]:
        path = figdir / f"umap_consensus_confidence__{setting_id}.{ext}"
        fig.savefig(path, bbox_inches="tight")
        outputs.append(str(path))
    plt.close(fig)

    for threshold in thresholds:
        low = conf < threshold
        tag = f"{threshold:.2f}".replace(".", "p")
        fig, ax = plt.subplots(figsize=(8.5, 7.0), dpi=180)
        ax.scatter(x[~low], y[~low], c="#d8d8d8", s=0.45, linewidths=0)
        ax.scatter(x[low], y[low], c=conf[low], s=1.4, cmap="magma_r", vmin=0, vmax=1, linewidths=0)
        ax.set_title(f"{setting_id}: cells below confidence {threshold:.2f}")
        ax.set_xlabel(f"{coord_label} 1")
        ax.set_ylabel(f"{coord_label} 2")
        ax.set_aspect("equal", adjustable="box")
        fig.tight_layout()
        for ext in ["png", "pdf"]:
            path = figdir / f"umap_uncertain_cells__{setting_id}__threshold_{tag}.{ext}"
            fig.savefig(path, bbox_inches="tight")
            outputs.append(str(path))
        plt.close(fig)
    return outputs


def main() -> None:
    args = parse_args()
    summary_dir = Path(os.environ["SUMMARY_DIR"])
    confidence_dir = Path(os.environ["CELL_CONFIDENCE_DIR"])
    ari_dir = Path(os.environ["ARI_VECTOR_DIR"])
    for path in [summary_dir, confidence_dir, ari_dir, Path(os.environ["FIGURE_DIR"])]:
        path.mkdir(parents=True, exist_ok=True)

    summary_path = summary_dir / f"consensus_summary__{args.setting_id}.json"
    thresholds = [float(x) for x in os.environ["UNCERTAIN_THRESHOLDS"].split(",") if x.strip()]
    if os.environ.get("FORCE_RERUN", "0") != "1" and existing_consensus_is_complete(
        summary_path,
        args.setting_id,
        thresholds,
    ):
        print(f"[skip] {summary_path}", flush=True)
        return

    settings = pd.read_csv(os.environ["CONSENSUS_SETTINGS_TSV"], sep="\t")
    setting = settings[settings["setting_id"] == args.setting_id]
    if setting.empty:
        raise SystemExit(f"Unknown setting_id={args.setting_id}")
    setting_info = setting.iloc[0].to_dict()
    runs_all = pd.read_csv(os.environ["CONSENSUS_RUNS_TSV"], sep="\t")
    runs = runs_all[runs_all["setting_id"] == args.setting_id].sort_values("seed").reset_index(drop=True)

    started = time.perf_counter()
    labels = []
    original_values = []
    row_comb = []
    for idx, row in enumerate(runs.itertuples(index=False), start=1):
        raw = load_labels(row.partition_npz)
        codes, values = dense_codes(raw)
        labels.append(codes)
        original_values.append(values)
        row_comb.append(comb2_sum(np.bincount(codes, minlength=len(values))))
        if idx % 100 == 0:
            print(f"[{args.setting_id}] loaded {idx}/{len(runs)} label arrays", flush=True)
    load_seconds = time.perf_counter() - started

    n_runs = len(labels)
    n_cells = len(labels[0])
    n_pairs = n_runs * (n_runs - 1) // 2
    comb_n = n_cells * (n_cells - 1.0) / 2.0
    ari = np.empty(n_pairs, dtype=np.float64)
    mean_ari_sum = np.zeros(n_runs, dtype=np.float64)

    started = time.perf_counter()
    pos = 0
    for i in range(n_runs - 1):
        a = labels[i]
        for j in range(i + 1, n_runs):
            val = ari_dense_uint8(a, labels[j], row_comb[i], row_comb[j], comb_n)
            ari[pos] = val
            mean_ari_sum[i] += val
            mean_ari_sum[j] += val
            pos += 1
        if (i + 1) % 100 == 0:
            print(f"[{args.setting_id}] pairwise i={i + 1}/{n_runs - 1} pairs={pos}/{n_pairs}", flush=True)
    pairwise_seconds = time.perf_counter() - started
    mean_ari = mean_ari_sum / max(n_runs - 1, 1)
    medoid_idx = int(np.argmax(mean_ari))
    medoid = runs.iloc[medoid_idx]
    medoid_codes = labels[medoid_idx]
    medoid_original_values = original_values[medoid_idx]
    medoid_names, code_to_name, medoid_counts = rank_cluster_names(medoid_codes)
    n_clusters = int(len(medoid_counts))

    np.savez_compressed(
        ari_dir / f"within_method_pairwise_ari__{args.setting_id}.npz",
        ari=ari,
        mean_ari_per_run=mean_ari,
        medoid_idx=medoid_idx,
        medoid_seed=int(medoid.seed),
        n_runs=n_runs,
        n_cells=n_cells,
    )
    pd.DataFrame(
        {
            "setting_id": args.setting_id,
            "run_id": runs["run_id"],
            "seed": runs["seed"].astype(int),
            "mean_ari_to_other_runs": mean_ari,
            "is_medoid": np.arange(n_runs) == medoid_idx,
        }
    ).to_csv(summary_dir / f"medoid_scores__{args.setting_id}.tsv", sep="\t", index=False)

    votes = np.zeros((n_cells, n_clusters), dtype=np.uint16)
    mapping_rows = []
    started = time.perf_counter()
    for idx, row in enumerate(runs.itertuples(index=False)):
        matched = match_to_reference(medoid_codes, labels[idx])
        aligned = matched["aligned_ref_codes"]
        valid = aligned >= 0
        votes[np.arange(n_cells)[valid], aligned[valid]] += 1
        for query_code, ref_code in enumerate(matched["query_to_ref"]):
            query_original = int(original_values[idx][query_code])
            mapping_rows.append(
                {
                    "setting_id": args.setting_id,
                    "run_id": row.run_id,
                    "seed": int(row.seed),
                    "query_dense_code": int(query_code),
                    "query_original_label": query_original,
                    "matched_medoid_dense_code": int(ref_code),
                    "matched_medoid_cluster": code_to_name.get(int(ref_code), "unmatched"),
                }
            )
        if (idx + 1) % 100 == 0:
            print(f"[{args.setting_id}] aligned {idx + 1}/{n_runs} runs", flush=True)
    consensus_seconds = time.perf_counter() - started

    consensus_codes = votes.argmax(axis=1).astype(np.int16)
    consensus_conf = votes.max(axis=1).astype(np.float32) / float(n_runs)
    consensus_names = np.asarray([code_to_name[int(c)] for c in consensus_codes], dtype=object)
    meta = read_metadata(n_cells)
    cell_df = meta.copy()
    cell_df["setting_id"] = args.setting_id
    cell_df["consensus_cluster"] = consensus_names
    cell_df["consensus_dense_code"] = consensus_codes
    cell_df["consensus_confidence"] = consensus_conf
    cell_df["medoid_cluster"] = medoid_names
    cell_df["medoid_dense_code"] = medoid_codes.astype(np.int16)
    cell_df["medoid_original_label"] = medoid_original_values[medoid_codes].astype(np.int32)
    cell_df["n_runs"] = n_runs
    for c in range(n_clusters):
        cell_df[f"vote_{code_to_name[c]}"] = votes[:, c].astype(np.int32)

    cell_path = confidence_dir / f"cell_consensus_confidence__{args.setting_id}.tsv"
    map_path = summary_dir / f"cluster_label_mapping_to_medoid__{args.setting_id}.tsv"
    cell_df.to_csv(cell_path, sep="\t", index=False)
    pd.DataFrame(mapping_rows).to_csv(map_path, sep="\t", index=False)

    cluster_summary = (
        cell_df.groupby("consensus_cluster", sort=False)
        .agg(
            n_cells=("consensus_confidence", "size"),
            median_confidence=("consensus_confidence", "median"),
            mean_confidence=("consensus_confidence", "mean"),
            p01_confidence=("consensus_confidence", lambda x: float(np.quantile(x, 0.01))),
            p05_confidence=("consensus_confidence", lambda x: float(np.quantile(x, 0.05))),
            frac_lt_0p90=("consensus_confidence", lambda x: float((x < 0.90).mean())),
            frac_lt_0p95=("consensus_confidence", lambda x: float((x < 0.95).mean())),
        )
        .reset_index()
    )
    cluster_summary_path = summary_dir / f"consensus_confidence_by_cluster__{args.setting_id}.tsv"
    cluster_summary.to_csv(cluster_summary_path, sep="\t", index=False)

    final_counts = {}
    final_label_outputs = {}
    final_dir = Path(os.environ["FINAL_LABEL_DIR"])
    final_dir.mkdir(parents=True, exist_ok=True)
    for threshold in thresholds:
        final = np.where(consensus_conf >= threshold, consensus_names, "uncertain")
        final_counts[f"n_uncertain_threshold_{threshold:.2f}".replace(".", "p")] = int((final == "uncertain").sum())
        final_counts[f"frac_uncertain_threshold_{threshold:.2f}".replace(".", "p")] = float((final == "uncertain").mean())
        tag = threshold_tag(threshold)
        final_cols = [
            col
            for col in [
                "cell_index",
                "row_index",
                "cell_id",
                "cell_type",
                "ann_level_1",
                "ann_level_2",
                "ann_level_3",
                "ann_level_4",
                "ann_level_5",
                "ann_finest_level",
                "dataset",
                "donor_id",
                "disease",
                "lung_condition",
                "assay",
                "tissue",
            ]
            if col in cell_df.columns
        ]
        final_df = cell_df[final_cols].copy()
        final_df["leiden_consensus_cluster"] = consensus_names
        final_df["leiden_consensus_confidence"] = consensus_conf
        final_df["leiden_final_label"] = final
        final_df["medoid_cluster"] = medoid_names
        final_df["medoid_seed"] = int(medoid.seed)
        final_df["setting_id"] = args.setting_id
        final_path = final_dir / f"final_consensus_labels_threshold_{tag}.tsv"
        final_df.to_csv(final_path, sep="\t", index=False)
        final_label_outputs[f"final_labels_tsv_threshold_{tag}"] = str(final_path)

    plot_outputs = write_confidence_plots(cell_df, args.setting_id, thresholds)
    summary = {
        **setting_info,
        "setting_id": args.setting_id,
        "n_runs": int(n_runs),
        "n_cells": int(n_cells),
        "n_pairwise_comparisons": int(n_pairs),
        "load_seconds": float(load_seconds),
        "pairwise_seconds": float(pairwise_seconds),
        "consensus_seconds": float(consensus_seconds),
        "median_pairwise_ari_exact": float(np.median(ari)),
        "p05_pairwise_ari_exact": float(np.quantile(ari, 0.05)),
        "p95_pairwise_ari_exact": float(np.quantile(ari, 0.95)),
        "medoid_run_id": str(medoid.run_id),
        "medoid_seed": int(medoid.seed),
        "medoid_mean_ari_to_other_runs": float(mean_ari[medoid_idx]),
        "median_cell_consensus_confidence": float(np.median(consensus_conf)),
        "p05_cell_consensus_confidence": float(np.quantile(consensus_conf, 0.05)),
        "p01_cell_consensus_confidence": float(np.quantile(consensus_conf, 0.01)),
        "cell_confidence_tsv": str(cell_path),
        "cluster_summary_tsv": str(cluster_summary_path),
        "cluster_label_mapping_tsv": str(map_path),
        "plot_outputs": plot_outputs,
        "threading": threading_report("step12e_consensus"),
        "package_versions": package_versions(["numpy", "pandas", "scipy", "scikit-learn"]),
        **final_label_outputs,
        **final_counts,
    }
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(
        f"[done] {args.setting_id} medoid_seed={summary['medoid_seed']} "
        f"median_pairwise_ari={summary['median_pairwise_ari_exact']:.6f} "
        f"median_cell_conf={summary['median_cell_consensus_confidence']:.6f}",
        flush=True,
    )


if __name__ == "__main__":
    main()
