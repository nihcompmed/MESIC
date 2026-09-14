#!/usr/bin/env python
"""Collect optional per-fold Step07 benchmark outputs.

When Step07 is run through the optional swarm helper, each repeat/fold writes a
separate directory under `results/step07_gene_class_prediction/fold_runs/`.
This collector concatenates those fold-local files into the same benchmark
summary tables produced by the monolithic `run_gene_class_cv.py` wrapper:
fold metrics, per-class metrics, predictions, fold assignments, M-versus-P
paired summaries, repeated-run summaries, and collection metadata.

The collector does not fit classifiers, does not rebuild GENCODE labels, and
does not read raw external files. It only assembles generated Step07 fold
outputs.
"""
import json
import os
from pathlib import Path

import pandas as pd
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score

from run_gene_class_cv import GZIP_COMPRESSION, getenv, repo_path, resolve_runtime_paths, summarize


def read_many(paths):
    frames = []
    for path in sorted(paths):
        frames.append(pd.read_csv(path, sep="\t"))
    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True)


def main() -> None:
    root, _, outdir, _, _, _ = resolve_runtime_paths()
    fold_dir = outdir / "fold_runs"
    outdir.mkdir(parents=True, exist_ok=True)

    expected = getenv("N_SPLITS", 5, int) * getenv("N_REPEATS", 5, int)
    fold_metric_paths = sorted(fold_dir.glob("repeat*_fold*/fold_metrics.tsv"))
    print(f"Found fold metric files: {len(fold_metric_paths)} / expected {expected}")
    if len(fold_metric_paths) != expected:
        raise SystemExit("Missing fold outputs; wait for swarm to finish or inspect failed rows.")

    fold_metrics = read_many(fold_metric_paths)
    per_class = read_many(fold_dir.glob("repeat*_fold*/per_class_metrics.tsv"))
    predictions = read_many(fold_dir.glob("repeat*_fold*/predictions.tsv.gz"))
    fold_assignments = read_many(fold_dir.glob("repeat*_fold*/fold_assignments.tsv.gz"))
    first_label_counts = next(iter(sorted(fold_dir.glob("repeat*_fold*/label_counts.tsv"))), None)
    first_clean_labels = next(iter(sorted(fold_dir.glob("repeat*_fold*/clean_gencode_v50_pubmedbert_gene_labels.tsv"))), None)

    metric_cols = ["accuracy", "balanced_accuracy", "macro_f1", "weighted_f1", "mlogloss"]
    summary_by_condition = summarize(fold_metrics, ["feature", "classifier"], metric_cols)

    paired_rows = []
    for (classifier, repeat, fold), sub in fold_metrics.groupby(["classifier", "repeat", "fold"]):
        wide = sub.set_index("feature")
        if "M" not in wide.index or "P" not in wide.index:
            continue
        row = {"classifier": classifier, "repeat": repeat, "fold": fold}
        for metric in metric_cols:
            row[f"M_{metric}"] = float(wide.loc["M", metric])
            row[f"P_{metric}"] = float(wide.loc["P", metric])
            row[f"P_minus_M_{metric}"] = float(wide.loc["P", metric] - wide.loc["M", metric])
        paired_rows.append(row)
    paired = pd.DataFrame(paired_rows)
    paired_summary = summarize(
        paired,
        ["classifier"],
        [f"P_minus_M_{metric}" for metric in metric_cols],
    )

    repeat_prediction_metrics = []
    if len(predictions):
        for (feature, classifier, repeat), sub in predictions.groupby(["feature", "classifier", "repeat"]):
            repeat_prediction_metrics.append({
                "feature": feature,
                "classifier": classifier,
                "repeat": repeat,
                "n_test_pooled": int(len(sub)),
                "accuracy": float(accuracy_score(sub["true_label"], sub["pred_label"])),
                "balanced_accuracy": float(balanced_accuracy_score(sub["true_label"], sub["pred_label"])),
                "macro_f1": float(f1_score(sub["true_label"], sub["pred_label"], average="macro", zero_division=0)),
                "weighted_f1": float(f1_score(sub["true_label"], sub["pred_label"], average="weighted", zero_division=0)),
            })
    repeat_metrics = pd.DataFrame(repeat_prediction_metrics)
    repeat_summary = (
        summarize(repeat_metrics, ["feature", "classifier"], ["accuracy", "balanced_accuracy", "macro_f1", "weighted_f1"])
        if len(repeat_metrics)
        else pd.DataFrame()
    )

    fold_metrics.to_csv(outdir / "fold_metrics.tsv", sep="\t", index=False)
    per_class.to_csv(outdir / "per_class_metrics.tsv", sep="\t", index=False)
    if len(predictions):
        predictions.to_csv(outdir / "predictions.tsv.gz", sep="\t", index=False, compression=GZIP_COMPRESSION)
    if len(fold_assignments):
        fold_assignments.to_csv(outdir / "fold_assignments.tsv.gz", sep="\t", index=False, compression=GZIP_COMPRESSION)
    if first_label_counts is not None:
        pd.read_csv(first_label_counts, sep="\t").to_csv(outdir / "label_counts.tsv", sep="\t", index=False)
    if first_clean_labels is not None:
        pd.read_csv(first_clean_labels, sep="\t").to_csv(outdir / "clean_gencode_v50_pubmedbert_gene_labels.tsv", sep="\t", index=False)
    summary_by_condition.to_csv(outdir / "summary_by_condition_fold_mean.tsv", sep="\t", index=False)
    paired.to_csv(outdir / "paired_m_vs_p_by_fold.tsv", sep="\t", index=False)
    paired_summary.to_csv(outdir / "paired_m_vs_p_summary.tsv", sep="\t", index=False)
    if len(repeat_metrics):
        repeat_metrics.to_csv(outdir / "repeat_pooled_metrics.tsv", sep="\t", index=False)
        repeat_summary.to_csv(outdir / "summary_by_condition_repeat_pooled.tsv", sep="\t", index=False)

    metadata_paths = sorted(fold_dir.glob("repeat*_fold*/metadata.json"))
    metadata = {
        "n_expected_folds": expected,
        "n_collected_folds": len(fold_metric_paths),
        "fold_metadata_files": [repo_path(p, root) for p in metadata_paths],
    }
    with (outdir / "collection_metadata.json").open("w") as f:
        json.dump(metadata, f, indent=2)

    print("Wrote collected outputs to", outdir)
    print(summary_by_condition.to_string(index=False))
    print()
    print("Paired P-M summary:")
    print(paired_summary.to_string(index=False))


if __name__ == "__main__":
    main()
