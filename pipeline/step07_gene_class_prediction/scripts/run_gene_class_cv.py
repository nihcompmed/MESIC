#!/usr/bin/env python
"""Run the Step07 GENCODE gene-class prediction benchmark.

This script compares two fixed gene-level feature matrices for the same MESIC
gene universe: the Step02 PubMedBERT summary embedding matrix `M` and the
Step05 selected MESIC basis scores `P`. It reads the Step07-generated GENCODE
v50 / Ensembl 116 gene-type label table by default, filters to non-missing
classes with at least 20 genes, and runs repeated stratified cross-validation
for the requested feature/classifier combinations.

Default reported benchmark design:

    features = M,P
    classifiers = LR,RF,XGB
    n_splits = 5
    n_repeats = 5
    seed = 20260717
    min_class_count = 20

Inputs are generated upstream Step02/Step05 outputs plus the Step07-generated
GENCODE label TSV. The label TSV itself is generated from the raw public
versioned `gencode.v50.annotation.gtf.gz` file by
`build_gencode_v50_gene_type_labels.py`.
"""
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    f1_score,
    log_loss,
    precision_recall_fscore_support,
)
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import LabelEncoder, StandardScaler

SCRIPT_DIR = Path(__file__).resolve().parent
STEP_DIR = SCRIPT_DIR.parent
ROOT = STEP_DIR.parents[1]
STEP02_NPZ = (
    "results/step02_pubmedbert_embedding/"
    "genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz"
)
STEP05_NPZ = (
    "results/step05_selected_basis/"
    "genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz"
)
STEP07_OUTDIR = "results/step07_gene_class_prediction"
DEFAULT_LABELS_TSV = Path(
    "results/step07_gene_class_prediction/label_input/"
    "mesic_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv"
)
GZIP_COMPRESSION = {"method": "gzip", "mtime": 0}


def getenv(name: str, default=None, cast=str):
    value = os.environ.get(name)
    if value is None or value == "":
        return default
    return cast(value)


def path_env(name: str) -> Path:
    value = os.environ.get(name)
    if not value:
        raise SystemExit(f"Missing environment variable: {name}")
    return Path(value)


def env_path(name: str, default: Path) -> Path:
    value = os.environ.get(name)
    if value:
        return Path(value)
    return default


def resolve_runtime_paths():
    root = env_path("MESIC_ROOT", ROOT)
    step_dir = env_path("STEP07_DIR", root / "pipeline" / "step07_gene_class_prediction")
    outdir = env_path(
        "OUTDIR",
        Path(os.environ.get("GENE_CLASS_OUTBASE", root / STEP07_OUTDIR)),
    )
    m_npz = env_path(
        "PUBMEDBERT_M_NPZ",
        Path(os.environ.get(
            "PUBMEDBERT_NPZ",
            root / STEP02_NPZ,
        )),
    )
    p_npz = env_path(
        "PUBMEDBERT_P_NPZ",
        Path(os.environ.get(
            "SELECTED_BASIS_NPZ",
            root / STEP05_NPZ,
        )),
    )
    labels_tsv = env_path(
        "GENCODE_LABELS_TSV",
        root / DEFAULT_LABELS_TSV,
    )
    return root, step_dir, outdir, m_npz, p_npz, labels_tsv


def repo_path(path: Path, root: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(root.resolve()).as_posix()
    except ValueError:
        return str(path)


def load_npz_matrix(path: Path, preferred_keys: tuple[str, ...]):
    with np.load(path, allow_pickle=False) as z:
        genes = np.asarray(z["genes"]).astype(str)
        key = next((k for k in preferred_keys if k in z.files), None)
        if key is None:
            raise KeyError(f"{path} has none of keys {preferred_keys}; keys={z.files}")
        matrix = np.asarray(z[key], dtype=np.float32)
    if len(genes) != matrix.shape[0]:
        raise ValueError(f"gene/matrix row mismatch in {path}: {len(genes)} vs {matrix.shape[0]}")
    if len(genes) != len(set(genes)):
        raise ValueError(f"duplicated genes in {path}")
    return genes, matrix, key


def build_clean_gencode_labels(
    gencode_label_path: Path,
    pubmedbert_genes: np.ndarray,
    top_n: int,
    min_class_count: int,
) -> pd.DataFrame:
    gene_set = set(np.asarray(pubmedbert_genes).astype(str))
    df = pd.read_csv(gencode_label_path, sep="\t")
    if "gencode_v50_gene_type" in df.columns:
        label_col = "gencode_v50_gene_type"
    elif "gene_type" in df.columns:
        label_col = "gene_type"
    else:
        raise ValueError(f"{gencode_label_path} must contain gencode_v50_gene_type or gene_type")
    if "gene" not in df.columns:
        raise ValueError(f"{gencode_label_path} must contain gene")

    df = df[df["gene"].astype(str).isin(gene_set)].dropna(subset=[label_col]).copy()
    df["gene_type"] = df[label_col].astype(str)
    df = df[~df["gene_type"].str.startswith("MISSING_")].copy()
    class_counts = df["gene_type"].value_counts()
    if min_class_count > 0:
        top_classes = class_counts[class_counts >= min_class_count].index.tolist()
        selection_rule = f"all GENCODE gene_type classes with at least {min_class_count} genes"
    elif top_n > 0:
        top_classes = class_counts.head(top_n).index.tolist()
        selection_rule = f"top {top_n} GENCODE gene_type classes by gene count"
    else:
        top_classes = class_counts.index.tolist()
        selection_rule = "all non-missing GENCODE gene_type classes"
    top_df = df[df["gene_type"].isin(top_classes)].copy()
    gene_classes = (
        top_df.groupby("gene")["gene_type"]
        .apply(lambda x: sorted(set(map(str, x))))
        .to_dict()
    )
    rows = [
        {"gene": gene, "gene_type": classes[0]}
        for gene, classes in gene_classes.items()
        if len(classes) == 1
    ]
    labels = pd.DataFrame(rows).sort_values(["gene_type", "gene"]).reset_index(drop=True)
    labels.attrs["top_classes"] = top_classes
    labels.attrs["label_selection_rule"] = selection_rule
    labels.attrs["min_class_count"] = min_class_count
    labels.attrs["top_n_classes"] = top_n
    labels.attrs["n_pubmedbert_genes_with_gencode_label"] = int(df["gene"].nunique())
    labels.attrs["n_ambiguous_removed"] = int(sum(len(v) > 1 for v in gene_classes.values()))
    return labels


def align_by_gene(genes_all: np.ndarray, matrix: np.ndarray, genes_wanted: np.ndarray) -> np.ndarray:
    index = {g: i for i, g in enumerate(np.asarray(genes_all).astype(str))}
    missing = [g for g in genes_wanted if g not in index]
    if missing:
        raise ValueError(f"{len(missing)} genes missing from feature matrix; first={missing[:10]}")
    idx = np.array([index[g] for g in genes_wanted], dtype=np.int64)
    return np.asarray(matrix[idx], dtype=np.float32)


def make_classifier(name: str, seed: int, n_jobs: int):
    if name == "LR":
        return Pipeline([
            ("scale", StandardScaler()),
            ("clf", LogisticRegression(
                max_iter=getenv("LR_MAX_ITER", 5000, int),
                solver="lbfgs",
                random_state=seed,
            )),
        ])
    if name == "RF":
        return RandomForestClassifier(
            n_estimators=getenv("RF_N_ESTIMATORS", 500, int),
            max_features="sqrt",
            random_state=seed,
            n_jobs=n_jobs,
        )
    if name == "XGB":
        from xgboost import XGBClassifier
        return XGBClassifier(
            objective="multi:softprob",
            n_estimators=getenv("XGB_N_ESTIMATORS", 500, int),
            max_depth=getenv("XGB_MAX_DEPTH", 4, int),
            learning_rate=getenv("XGB_LEARNING_RATE", 0.05, float),
            subsample=getenv("XGB_SUBSAMPLE", 0.9, float),
            colsample_bytree=getenv("XGB_COLSAMPLE_BYTREE", 0.9, float),
            eval_metric="mlogloss",
            tree_method="hist",
            random_state=seed,
            n_jobs=n_jobs,
        )
    raise ValueError(name)


def metrics_row(y_true, y_pred, y_proba, labels_encoded, split_name: str, feature: str, classifier: str, repeat: int, fold: int, elapsed: float):
    row = {
        "feature": feature,
        "classifier": classifier,
        "repeat": repeat,
        "fold": fold,
        "split": split_name,
        "n_test": int(len(y_true)),
        "accuracy": float(accuracy_score(y_true, y_pred)),
        "balanced_accuracy": float(balanced_accuracy_score(y_true, y_pred)),
        "macro_f1": float(f1_score(y_true, y_pred, average="macro", zero_division=0)),
        "weighted_f1": float(f1_score(y_true, y_pred, average="weighted", zero_division=0)),
        "fit_predict_seconds": float(elapsed),
    }
    if y_proba is not None:
        row["mlogloss"] = float(log_loss(labels_encoded, y_proba, labels=np.arange(y_proba.shape[1])))
    else:
        row["mlogloss"] = np.nan
    return row


def per_class_rows(y_true, y_pred, label_order, feature: str, classifier: str, repeat: int, fold: int):
    precision, recall, f1, support = precision_recall_fscore_support(
        y_true,
        y_pred,
        labels=label_order,
        zero_division=0,
    )
    return [
        {
            "feature": feature,
            "classifier": classifier,
            "repeat": repeat,
            "fold": fold,
            "class": label,
            "support": int(sup),
            "precision": float(p),
            "recall": float(r),
            "f1": float(f),
        }
        for label, p, r, f, sup in zip(label_order, precision, recall, f1, support)
    ]


def summarize(df: pd.DataFrame, group_cols: list[str], metric_cols: list[str]) -> pd.DataFrame:
    agg = df.groupby(group_cols)[metric_cols].agg(["mean", "std", "median", "min", "max"]).reset_index()
    agg.columns = ["_".join([c for c in col if c]) if isinstance(col, tuple) else col for col in agg.columns]
    return agg


def main() -> None:
    root, step_dir, outdir, m_npz, p_npz, labels_tsv = resolve_runtime_paths()
    outdir.mkdir(parents=True, exist_ok=True)

    n_splits = getenv("N_SPLITS", 5, int)
    n_repeats = getenv("N_REPEATS", 5, int)
    seed = getenv("SEED", 20260717, int)
    top_n = getenv("TOP_N_CLASSES", 0, int)
    min_class_count = getenv("MIN_CLASS_COUNT", 20, int)
    n_jobs = getenv("N_JOBS", 1, int)
    save_predictions = bool(getenv("SAVE_PREDICTIONS", 1, int))
    save_probabilities = bool(getenv("SAVE_PROBABILITIES", 0, int))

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

    label_encoder = LabelEncoder().fit(y)
    y_encoded = label_encoder.transform(y)
    label_order = list(label_encoder.classes_)

    labels.to_csv(outdir / "clean_gencode_v50_pubmedbert_gene_labels.tsv", sep="\t", index=False)
    labels["gene_type"].value_counts().rename_axis("gene_type").reset_index(name="n_genes").to_csv(
        outdir / "label_counts.tsv",
        sep="\t",
        index=False,
    )

    splitter = RepeatedStratifiedKFold(
        n_splits=n_splits,
        n_repeats=n_repeats,
        random_state=seed,
    )

    fold_metrics = []
    per_class = []
    predictions = []
    fold_assignments = []

    classifiers = [x.strip() for x in getenv("CLASSIFIERS", "LR,RF,XGB", str).split(",") if x.strip()]
    features = [x.strip() for x in getenv("FEATURES", "M,P", str).split(",") if x.strip()]
    unknown_features = sorted(set(features) - set(X_by_feature))
    if unknown_features:
        raise ValueError(f"Unknown feature names: {unknown_features}")
    total_jobs = n_splits * n_repeats * len(classifiers) * len(features)
    job_i = 0

    for split_i, (train_idx, test_idx) in enumerate(splitter.split(np.zeros(len(y)), y), start=1):
        repeat = (split_i - 1) // n_splits + 1
        fold = (split_i - 1) % n_splits + 1
        fold_assignments.extend([
            {"repeat": repeat, "fold": fold, "gene": genes[i], "gene_type": y[i], "split": "train"}
            for i in train_idx
        ])
        fold_assignments.extend([
            {"repeat": repeat, "fold": fold, "gene": genes[i], "gene_type": y[i], "split": "test"}
            for i in test_idx
        ])

        for feature in features:
            X = X_by_feature[feature]
            for clf_name in classifiers:
                job_i += 1
                clf_seed = seed + split_i * 100 + classifiers.index(clf_name)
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
                print(
                    f"[{job_i}/{total_jobs}] repeat={repeat} fold={fold} feature={feature} "
                    f"classifier={clf_name} macro_f1={f1_score(y[test_idx], pred, average='macro', zero_division=0):.4f} "
                    f"elapsed_sec={elapsed:.1f}",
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
                    repeat=repeat,
                    fold=fold,
                    elapsed=elapsed,
                ))
                per_class.extend(per_class_rows(
                    y_true=y[test_idx],
                    y_pred=pred,
                    label_order=label_order,
                    feature=feature,
                    classifier=clf_name,
                    repeat=repeat,
                    fold=fold,
                ))
                if save_predictions:
                    pred_df = pd.DataFrame({
                        "feature": feature,
                        "classifier": clf_name,
                        "repeat": repeat,
                        "fold": fold,
                        "gene": genes[test_idx],
                        "true_label": y[test_idx],
                        "pred_label": pred,
                        "correct": pred == y[test_idx],
                    })
                    if save_probabilities and proba is not None:
                        for class_i, class_name in enumerate(label_order):
                            pred_df[f"prob_{class_name}"] = proba[:, class_i]
                    predictions.append(pred_df)

    fold_metrics_df = pd.DataFrame(fold_metrics)
    per_class_df = pd.DataFrame(per_class)
    fold_assignments_df = pd.DataFrame(fold_assignments)

    metric_cols = ["accuracy", "balanced_accuracy", "macro_f1", "weighted_f1", "mlogloss"]
    summary_by_condition = summarize(fold_metrics_df, ["feature", "classifier"], metric_cols)

    paired_rows = []
    for (classifier, repeat, fold), sub in fold_metrics_df.groupby(["classifier", "repeat", "fold"]):
        wide = sub.set_index("feature")
        if "M" not in wide.index or "P" not in wide.index:
            continue
        row = {"classifier": classifier, "repeat": repeat, "fold": fold}
        for metric in metric_cols:
            row[f"M_{metric}"] = float(wide.loc["M", metric])
            row[f"P_{metric}"] = float(wide.loc["P", metric])
            row[f"P_minus_M_{metric}"] = float(wide.loc["P", metric] - wide.loc["M", metric])
        paired_rows.append(row)
    paired_df = pd.DataFrame(paired_rows)
    paired_summary = summarize(
        paired_df,
        ["classifier"],
        [f"P_minus_M_{metric}" for metric in metric_cols],
    )

    repeat_prediction_metrics = []
    if save_predictions and predictions:
        pred_all = pd.concat(predictions, ignore_index=True)
        for (feature, classifier, repeat), sub in pred_all.groupby(["feature", "classifier", "repeat"]):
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
        pred_all.to_csv(outdir / "predictions.tsv.gz", sep="\t", index=False, compression=GZIP_COMPRESSION)
    repeat_metrics_df = pd.DataFrame(repeat_prediction_metrics)
    if len(repeat_metrics_df):
        repeat_summary = summarize(
            repeat_metrics_df,
            ["feature", "classifier"],
            ["accuracy", "balanced_accuracy", "macro_f1", "weighted_f1"],
        )
    else:
        repeat_summary = pd.DataFrame()

    fold_metrics_df.to_csv(outdir / "fold_metrics.tsv", sep="\t", index=False)
    per_class_df.to_csv(outdir / "per_class_metrics.tsv", sep="\t", index=False)
    fold_assignments_df.to_csv(outdir / "fold_assignments.tsv.gz", sep="\t", index=False, compression=GZIP_COMPRESSION)
    summary_by_condition.to_csv(outdir / "summary_by_condition_fold_mean.tsv", sep="\t", index=False)
    paired_df.to_csv(outdir / "paired_m_vs_p_by_fold.tsv", sep="\t", index=False)
    paired_summary.to_csv(outdir / "paired_m_vs_p_summary.tsv", sep="\t", index=False)
    if len(repeat_summary):
        repeat_metrics_df.to_csv(outdir / "repeat_pooled_metrics.tsv", sep="\t", index=False)
        repeat_summary.to_csv(outdir / "summary_by_condition_repeat_pooled.tsv", sep="\t", index=False)

    metadata = {
        "task": "PubMedBERT M vs selected MESIC P GENCODE v50 gene-class prediction",
        "repository_step": "step07_gene_class_prediction",
        "step07_dir": repo_path(step_dir, root),
        "pubmedbert_m_npz": repo_path(m_npz, root),
        "pubmedbert_p_npz": repo_path(p_npz, root),
        "gencode_labels_tsv": repo_path(labels_tsv, root),
        "m_key": m_key,
        "p_key": p_key,
        "n_pubmedbert_genes_m": int(len(m_genes)),
        "n_pubmedbert_genes_p": int(len(p_genes)),
        "n_clean_labeled_genes": int(len(labels)),
        "n_classes": int(len(label_order)),
        "classes": label_order,
        "top_n_classes": top_n,
        "min_class_count": min_class_count,
        "n_splits": n_splits,
        "n_repeats": n_repeats,
        "seed": seed,
        "classifiers": classifiers,
        "features": features,
        "classifier_settings": {
            "LR": {"standardize": True, "max_iter": getenv("LR_MAX_ITER", 5000, int), "solver": "lbfgs"},
            "RF": {"n_estimators": getenv("RF_N_ESTIMATORS", 500, int), "max_features": "sqrt"},
            "XGB": {
                "n_estimators": getenv("XGB_N_ESTIMATORS", 500, int),
                "max_depth": getenv("XGB_MAX_DEPTH", 4, int),
                "learning_rate": getenv("XGB_LEARNING_RATE", 0.05, float),
                "subsample": getenv("XGB_SUBSAMPLE", 0.9, float),
                "colsample_bytree": getenv("XGB_COLSAMPLE_BYTREE", 0.9, float),
                "tree_method": "hist",
            },
        },
        "label_construction": {
            "source": (
                "Step07-generated GENCODE v50 / Ensembl 116 exact-symbol "
                "labels generated from the raw versioned external "
                "gencode.v50.annotation.gtf.gz file and revalidated against "
                "the Step05 selected basis gene order"
            ),
            "rule": labels.attrs.get("label_selection_rule"),
            "n_pubmedbert_genes_with_gencode_label": labels.attrs.get("n_pubmedbert_genes_with_gencode_label"),
            "n_ambiguous_removed": labels.attrs.get("n_ambiguous_removed"),
        },
    }
    with (outdir / "metadata.json").open("w") as f:
        json.dump(metadata, f, indent=2)

    print()
    print("Wrote outputs to", outdir)
    print(summary_by_condition.to_string(index=False))
    print()
    print("Paired P-M summary:")
    print(paired_summary.to_string(index=False))


if __name__ == "__main__":
    main()
