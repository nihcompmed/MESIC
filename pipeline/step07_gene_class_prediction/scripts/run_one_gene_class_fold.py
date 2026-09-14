#!/usr/bin/env python
"""Run one repeat/fold partition of the Step07 gene-class benchmark.

This script is the per-fold companion to `run_gene_class_cv.py`. It reads the
same Step02 PubMedBERT `M` matrix, Step05 MESIC `P` matrix, and
Step07-generated GENCODE v50 label TSV, reconstructs the deterministic
repeated-stratified split for the requested repeat/fold, and writes fold-local
metrics, predictions, fold assignments, and label summaries under
`results/step07_gene_class_prediction/fold_runs/`.

It is intended for optional swarm/cluster execution. It does not construct
labels from the raw GENCODE GTF; that provenance step is handled by
`build_gencode_v50_gene_type_labels.py`.
"""
import argparse
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import f1_score
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.preprocessing import LabelEncoder

from run_gene_class_cv import (
    GZIP_COMPRESSION,
    align_by_gene,
    build_clean_gencode_labels,
    getenv,
    load_npz_matrix,
    make_classifier,
    metrics_row,
    per_class_rows,
    resolve_runtime_paths,
)


def parse_args():
    ap = argparse.ArgumentParser(description="Run one repeated-CV fold for PubMedBERT M vs P GENCODE v50 gene-class benchmark.")
    ap.add_argument("--repeat", type=int, required=True)
    ap.add_argument("--fold", type=int, required=True)
    return ap.parse_args()


def main() -> None:
    args = parse_args()
    _, _, outdir, m_npz, p_npz, labels_tsv = resolve_runtime_paths()
    fold_out = outdir / "fold_runs" / f"repeat{args.repeat:02d}_fold{args.fold:02d}"
    fold_out.mkdir(parents=True, exist_ok=True)

    n_splits = getenv("N_SPLITS", 5, int)
    n_repeats = getenv("N_REPEATS", 5, int)
    seed = getenv("SEED", 20260717, int)
    top_n = getenv("TOP_N_CLASSES", 0, int)
    min_class_count = getenv("MIN_CLASS_COUNT", 20, int)
    n_jobs = getenv("N_JOBS", 1, int)
    save_predictions = bool(getenv("SAVE_PREDICTIONS", 1, int))
    save_probabilities = bool(getenv("SAVE_PROBABILITIES", 0, int))
    classifiers = [x.strip() for x in getenv("CLASSIFIERS", "LR,RF,XGB", str).split(",") if x.strip()]
    features = [x.strip() for x in getenv("FEATURES", "M,P", str).split(",") if x.strip()]

    if not (1 <= args.repeat <= n_repeats):
        raise ValueError(f"repeat must be in 1..{n_repeats}; got {args.repeat}")
    if not (1 <= args.fold <= n_splits):
        raise ValueError(f"fold must be in 1..{n_splits}; got {args.fold}")

    m_genes, m_matrix, m_key = load_npz_matrix(m_npz, ("raw_embeddings", "embeddings"))
    p_genes, p_matrix, p_key = load_npz_matrix(p_npz, ("P", "Z"))

    labels = build_clean_gencode_labels(labels_tsv, m_genes, top_n, min_class_count)
    genes = labels["gene"].astype(str).to_numpy()
    y = labels["gene_type"].astype(str).to_numpy()
    min_observed_class_count = int(labels["gene_type"].value_counts().min())
    if min_observed_class_count < n_splits:
        raise ValueError(
            f"Smallest retained class has {min_observed_class_count} genes, "
            f"which is smaller than N_SPLITS={n_splits}. Increase MIN_CLASS_COUNT "
            "or reduce N_SPLITS."
        )

    X_by_feature = {
        "M": align_by_gene(m_genes, m_matrix, genes),
        "P": align_by_gene(p_genes, p_matrix, genes),
    }
    unknown_features = sorted(set(features) - set(X_by_feature))
    if unknown_features:
        raise ValueError(f"Unknown feature names: {unknown_features}")

    label_encoder = LabelEncoder().fit(y)
    y_encoded = label_encoder.transform(y)
    label_order = list(label_encoder.classes_)

    splitter = RepeatedStratifiedKFold(
        n_splits=n_splits,
        n_repeats=n_repeats,
        random_state=seed,
    )

    target_split_i = (args.repeat - 1) * n_splits + args.fold
    train_idx = test_idx = None
    for split_i, (tr, te) in enumerate(splitter.split(np.zeros(len(y)), y), start=1):
        if split_i == target_split_i:
            train_idx, test_idx = tr, te
            break
    if train_idx is None or test_idx is None:
        raise RuntimeError(f"Could not find repeat={args.repeat} fold={args.fold}")

    fold_assignments = pd.DataFrame(
        [{"repeat": args.repeat, "fold": args.fold, "gene": genes[i], "gene_type": y[i], "split": "train"} for i in train_idx]
        + [{"repeat": args.repeat, "fold": args.fold, "gene": genes[i], "gene_type": y[i], "split": "test"} for i in test_idx]
    )

    fold_metrics = []
    per_class = []
    predictions = []

    total_jobs = len(features) * len(classifiers)
    job_i = 0
    for feature in features:
        X = X_by_feature[feature]
        for clf_name in classifiers:
            job_i += 1
            clf_seed = seed + target_split_i * 100 + classifiers.index(clf_name)
            clf = make_classifier(clf_name, clf_seed, n_jobs)
            t0 = time.time()
            if clf_name == "XGB":
                clf.fit(X[train_idx], y_encoded[train_idx])
                pred_encoded = clf.predict(X[test_idx]).astype(int)
                pred = label_encoder.inverse_transform(pred_encoded)
                proba = clf.predict_proba(X[test_idx])
            else:
                clf.fit(X[train_idx], y[train_idx])
                pred = clf.predict(X[test_idx])
                proba = clf.predict_proba(X[test_idx]) if hasattr(clf, "predict_proba") else None
            elapsed = time.time() - t0
            macro_f1 = f1_score(y[test_idx], pred, average="macro", zero_division=0)
            print(
                f"[{job_i}/{total_jobs}] repeat={args.repeat} fold={args.fold} feature={feature} "
                f"classifier={clf_name} macro_f1={macro_f1:.4f} elapsed_sec={elapsed:.1f}",
                flush=True,
            )

            fold_metrics.append(metrics_row(
                y_true=y[test_idx],
                y_pred=pred,
                y_proba=proba,
                labels_encoded=y_encoded[test_idx],
                split_name="test",
                feature=feature,
                classifier=clf_name,
                repeat=args.repeat,
                fold=args.fold,
                elapsed=elapsed,
            ))
            per_class.extend(per_class_rows(
                y_true=y[test_idx],
                y_pred=pred,
                label_order=label_order,
                feature=feature,
                classifier=clf_name,
                repeat=args.repeat,
                fold=args.fold,
            ))
            if save_predictions:
                pred_df = pd.DataFrame({
                    "feature": feature,
                    "classifier": clf_name,
                    "repeat": args.repeat,
                    "fold": args.fold,
                    "gene": genes[test_idx],
                    "true_label": y[test_idx],
                    "pred_label": pred,
                    "correct": pred == y[test_idx],
                })
                if save_probabilities and proba is not None:
                    for class_i, class_name in enumerate(label_order):
                        pred_df[f"prob_{class_name}"] = proba[:, class_i]
                predictions.append(pred_df)

    pd.DataFrame(fold_metrics).to_csv(fold_out / "fold_metrics.tsv", sep="\t", index=False)
    pd.DataFrame(per_class).to_csv(fold_out / "per_class_metrics.tsv", sep="\t", index=False)
    fold_assignments.to_csv(fold_out / "fold_assignments.tsv.gz", sep="\t", index=False, compression=GZIP_COMPRESSION)
    if save_predictions and predictions:
        pd.concat(predictions, ignore_index=True).to_csv(
            fold_out / "predictions.tsv.gz",
            sep="\t",
            index=False,
            compression=GZIP_COMPRESSION,
        )

    labels.to_csv(fold_out / "clean_gencode_v50_pubmedbert_gene_labels.tsv", sep="\t", index=False)
    labels["gene_type"].value_counts().rename_axis("gene_type").reset_index(name="n_genes").to_csv(
        fold_out / "label_counts.tsv",
        sep="\t",
        index=False,
    )
    with (fold_out / "metadata.json").open("w") as f:
        json.dump({
            "repeat": args.repeat,
            "fold": args.fold,
            "target_split_i": target_split_i,
            "n_train": int(len(train_idx)),
            "n_test": int(len(test_idx)),
            "m_key": m_key,
            "p_key": p_key,
            "classes": label_order,
            "features": features,
            "classifiers": classifiers,
            "top_n_classes": top_n,
            "min_class_count": min_class_count,
            "label_selection_rule": labels.attrs.get("label_selection_rule"),
        }, f, indent=2)

    print(f"Wrote fold outputs to {fold_out}")


if __name__ == "__main__":
    main()
