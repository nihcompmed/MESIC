#!/usr/bin/env python
"""Validate generated Step07 gene-class prediction outputs.

This is a file-contract and consistency check, not a rerun of the classifiers.
It checks that the generated Step07 benchmark tables match the documented
existing-result design: PubMedBERT `M` versus selected MESIC `P`, GENCODE v50 /
Ensembl 116 labels, 5 repeats of 5-fold stratified cross-validation, LR/RF/XGB
classifiers, and the 13 retained classes with at least 20 genes.

The checker validates the Step07 generated GENCODE label table against the
Step05 selected-basis gene order and validates generated result tables under
`results/step07_gene_class_prediction/`. By default it checks the full reported
benchmark invariants. With `--skip-expected`, retained for the smoke-test
wrapper, it performs generic consistency checks using the generated metadata.

It does not read `results/step07_gene_class_prediction/expected_outputs.json`;
`results/` is generated local output and is not part of the reviewer upload
contract.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
from collections import Counter
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTDIR = ROOT / "results" / "step07_gene_class_prediction"
DEFAULT_LABELS_TSV = (
    ROOT
    / "results"
    / "step07_gene_class_prediction"
    / "label_input"
    / "mesic_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv"
)
DEFAULT_STEP05_NPZ = (
    ROOT
    / "results"
    / "step05_selected_basis"
    / "genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz"
)
FORBIDDEN_PATH_TOKENS = ["/data/", "/Users/", "GeneSPARbiowulf", "redopipeline", "seed077"]

EXPECTED_FEATURES = ["M", "P"]
EXPECTED_CLASSIFIERS = ["LR", "RF", "XGB"]
EXPECTED_N_SPLITS = 5
EXPECTED_N_REPEATS = 5
EXPECTED_SEED = 20260717
EXPECTED_MIN_CLASS_COUNT = 20
EXPECTED_TOP_N_CLASSES = 0
EXPECTED_N_GENES = 21788
EXPECTED_N_CLEAN_LABELED_GENES = 21674
EXPECTED_N_CLASSES = 13
EXPECTED_N_FOLD_METRIC_ROWS = 150
EXPECTED_N_PER_CLASS_ROWS = 1950
EXPECTED_N_PAIRED_BY_FOLD_ROWS = 75
EXPECTED_N_REPEAT_POOLED_ROWS = 30
EXPECTED_N_FOLD_ASSIGNMENT_ROWS = 541850
EXPECTED_N_PREDICTION_ROWS = 650220
EXPECTED_LABEL_COUNTS = {
    "protein_coding": 18482,
    "miRNA": 1838,
    "snoRNA": 396,
    "lncRNA": 278,
    "unprocessed_pseudogene": 254,
    "transcribed_unprocessed_pseudogene": 99,
    "IG_V_gene": 72,
    "TR_J_gene": 66,
    "TR_V_gene": 60,
    "snRNA": 49,
    "processed_pseudogene": 40,
    "rRNA": 20,
    "unitary_pseudogene": 20,
}
EXPECTED_FOLD_ASSIGNMENT_HEADER = ["repeat", "fold", "gene", "gene_type", "split"]
EXPECTED_PREDICTION_HEADER = [
    "feature",
    "classifier",
    "repeat",
    "fold",
    "gene",
    "true_label",
    "pred_label",
    "correct",
]
BASE_OUTPUTS = [
    "clean_gencode_v50_pubmedbert_gene_labels.tsv",
    "fold_assignments.tsv.gz",
    "fold_metrics.tsv",
    "label_counts.tsv",
    "metadata.json",
    "paired_m_vs_p_by_fold.tsv",
    "paired_m_vs_p_summary.tsv",
    "per_class_metrics.tsv",
    "summary_by_condition_fold_mean.tsv",
]
FULL_BENCHMARK_OUTPUTS = [
    "predictions.tsv.gz",
    "repeat_pooled_metrics.tsv",
    "summary_by_condition_repeat_pooled.tsv",
]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_gzip_tsv_header(path: Path) -> list[str]:
    with gzip.open(path, "rt", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        return next(reader)


def count_gzip_data_rows(path: Path) -> int:
    with gzip.open(path, "rt") as handle:
        return max(sum(1 for _ in handle) - 1, 0)


def check_text_has_no_forbidden_tokens(path: Path) -> None:
    text = path.read_text(errors="replace")
    bad = [token for token in FORBIDDEN_PATH_TOKENS if token in text]
    if bad:
        raise SystemExit(f"{path} contains forbidden path/version tokens: {bad}")


def require_columns(path: Path, rows: list[dict[str, str]], columns: list[str]) -> None:
    observed = list(rows[0]) if rows else []
    missing = [column for column in columns if column not in observed]
    if missing:
        raise SystemExit(f"{path} is missing columns: {missing}")


def check_required_outputs(outdir: Path, exact_reported_run: bool) -> None:
    required = BASE_OUTPUTS + (FULL_BENCHMARK_OUTPUTS if exact_reported_run else [])
    missing = [name for name in required if not (outdir / name).exists()]
    if missing:
        raise SystemExit(f"Missing generated Step07 outputs: {missing}")
    for name in required:
        path = outdir / name
        if path.suffix in {".json", ".tsv", ".txt", ".md"}:
            check_text_has_no_forbidden_tokens(path)


def check_labels_match_basis(labels_tsv: Path, step05_npz: Path) -> None:
    if not labels_tsv.exists():
        raise SystemExit(f"Missing Step07 label TSV: {labels_tsv}")
    if not step05_npz.exists():
        raise SystemExit(f"Missing Step05 selected basis NPZ: {step05_npz}")
    labels = read_tsv(labels_tsv)
    label_genes = [row["gene"] for row in labels]
    if len(label_genes) != EXPECTED_N_GENES:
        raise SystemExit(f"Step07 label TSV row count changed: {len(label_genes)}")
    with np.load(step05_npz, allow_pickle=False) as npz:
        basis_genes = np.asarray(npz["genes"]).astype(str).tolist()
    if label_genes != basis_genes:
        raise SystemExit("Step07 label table gene order does not match Step05 basis")


def check_metadata(metadata: dict, exact_reported_run: bool) -> None:
    if metadata.get("repository_step") != "step07_gene_class_prediction":
        raise SystemExit("Step07 metadata has the wrong repository_step")
    for key in ["features", "classifiers"]:
        if not isinstance(metadata.get(key), list) or not metadata[key]:
            raise SystemExit(f"Step07 metadata {key!r} must be a non-empty list")
    for key in ["n_splits", "n_repeats", "seed", "min_class_count", "n_clean_labeled_genes", "n_classes"]:
        if int(metadata.get(key, 0)) <= 0:
            raise SystemExit(f"Step07 metadata {key!r} must be positive")
    if not exact_reported_run:
        return

    expected = {
        "repository_step": "step07_gene_class_prediction",
        "features": EXPECTED_FEATURES,
        "classifiers": EXPECTED_CLASSIFIERS,
        "n_splits": EXPECTED_N_SPLITS,
        "n_repeats": EXPECTED_N_REPEATS,
        "seed": EXPECTED_SEED,
        "top_n_classes": EXPECTED_TOP_N_CLASSES,
        "min_class_count": EXPECTED_MIN_CLASS_COUNT,
        "n_clean_labeled_genes": EXPECTED_N_CLEAN_LABELED_GENES,
        "n_classes": EXPECTED_N_CLASSES,
    }
    for key, value in expected.items():
        if metadata.get(key) != value:
            raise SystemExit(f"Step07 metadata {key!r} mismatch: {metadata.get(key)!r} != {value!r}")


def check_summary_tables(outdir: Path, exact_reported_run: bool) -> None:
    metadata = json.loads((outdir / "metadata.json").read_text())
    fold_metrics = read_tsv(outdir / "fold_metrics.tsv")
    per_class = read_tsv(outdir / "per_class_metrics.tsv")
    paired_by_fold = read_tsv(outdir / "paired_m_vs_p_by_fold.tsv")
    paired_summary = read_tsv(outdir / "paired_m_vs_p_summary.tsv")
    label_counts = read_tsv(outdir / "label_counts.tsv")
    summary = read_tsv(outdir / "summary_by_condition_fold_mean.tsv")
    clean_labels = read_tsv(outdir / "clean_gencode_v50_pubmedbert_gene_labels.tsv")

    check_metadata(metadata, exact_reported_run)
    require_columns(
        outdir / "fold_metrics.tsv",
        fold_metrics,
        [
            "feature",
            "classifier",
            "repeat",
            "fold",
            "split",
            "n_test",
            "accuracy",
            "balanced_accuracy",
            "macro_f1",
            "weighted_f1",
            "mlogloss",
        ],
    )
    require_columns(
        outdir / "per_class_metrics.tsv",
        per_class,
        ["feature", "classifier", "repeat", "fold", "class", "support", "precision", "recall", "f1"],
    )

    features = list(metadata["features"])
    classifiers = list(metadata["classifiers"])
    n_splits = int(metadata["n_splits"])
    n_repeats = int(metadata["n_repeats"])
    n_classes = int(metadata["n_classes"])
    n_clean_labeled = int(metadata["n_clean_labeled_genes"])
    expected_fold_rows = n_splits * n_repeats * len(features) * len(classifiers)
    expected_per_class_rows = expected_fold_rows * n_classes
    expected_pair_rows = n_splits * n_repeats * len(classifiers) if {"M", "P"}.issubset(features) else 0
    expected_condition_rows = len(features) * len(classifiers)

    if exact_reported_run and len(fold_metrics) != EXPECTED_N_FOLD_METRIC_ROWS:
        raise SystemExit("Step07 fold_metrics row count mismatch")
    if len(fold_metrics) != expected_fold_rows:
        raise SystemExit("Step07 fold_metrics row count does not match metadata design")
    if exact_reported_run and len(per_class) != EXPECTED_N_PER_CLASS_ROWS:
        raise SystemExit("Step07 per_class_metrics row count mismatch")
    if len(per_class) != expected_per_class_rows:
        raise SystemExit("Step07 per_class_metrics row count does not match metadata design")
    if exact_reported_run and len(paired_by_fold) != EXPECTED_N_PAIRED_BY_FOLD_ROWS:
        raise SystemExit("Step07 paired_m_vs_p_by_fold row count mismatch")
    if len(paired_by_fold) != expected_pair_rows:
        raise SystemExit("Step07 paired_m_vs_p_by_fold row count does not match metadata design")
    if len(paired_summary) != (len(classifiers) if expected_pair_rows else 0):
        raise SystemExit("Step07 paired_m_vs_p_summary row count mismatch")
    if len(summary) != expected_condition_rows:
        raise SystemExit("Step07 summary_by_condition_fold_mean row count mismatch")
    if exact_reported_run and len(clean_labels) != EXPECTED_N_CLEAN_LABELED_GENES:
        raise SystemExit("Step07 clean label row count mismatch")
    if len(clean_labels) != n_clean_labeled:
        raise SystemExit("Step07 clean label row count does not match metadata")

    repeat_path = outdir / "repeat_pooled_metrics.tsv"
    repeat_summary_path = outdir / "summary_by_condition_repeat_pooled.tsv"
    if repeat_path.exists():
        repeat_metrics = read_tsv(repeat_path)
        expected_repeat_rows = n_repeats * len(features) * len(classifiers)
        if exact_reported_run and len(repeat_metrics) != EXPECTED_N_REPEAT_POOLED_ROWS:
            raise SystemExit("Step07 repeat_pooled_metrics row count mismatch")
        if len(repeat_metrics) != expected_repeat_rows:
            raise SystemExit("Step07 repeat_pooled_metrics row count does not match metadata design")
    if repeat_summary_path.exists():
        repeat_summary = read_tsv(repeat_summary_path)
        if len(repeat_summary) != expected_condition_rows:
            raise SystemExit("Step07 summary_by_condition_repeat_pooled row count mismatch")

    counts = Counter({row["gene_type"]: int(row["n_genes"]) for row in label_counts})
    if exact_reported_run and counts != Counter(EXPECTED_LABEL_COUNTS):
        raise SystemExit("Step07 label_counts.tsv values changed")
    if sum(counts.values()) != n_clean_labeled:
        raise SystemExit("Step07 label_counts total does not match clean labeled gene count")
    if len(counts) != n_classes:
        raise SystemExit("Step07 label_counts class count changed")


def check_gzip_outputs(outdir: Path, exact_reported_run: bool) -> None:
    metadata = json.loads((outdir / "metadata.json").read_text())
    n_clean_labeled = int(metadata["n_clean_labeled_genes"])
    n_splits = int(metadata["n_splits"])
    n_repeats = int(metadata["n_repeats"])
    n_features = len(metadata["features"])
    n_classifiers = len(metadata["classifiers"])
    expected_fold_assignment_rows = n_clean_labeled * n_splits * n_repeats
    expected_prediction_rows = n_clean_labeled * n_repeats * n_features * n_classifiers

    if read_gzip_tsv_header(outdir / "fold_assignments.tsv.gz") != EXPECTED_FOLD_ASSIGNMENT_HEADER:
        raise SystemExit("Step07 fold_assignments.tsv.gz header changed")
    if exact_reported_run and count_gzip_data_rows(outdir / "fold_assignments.tsv.gz") != EXPECTED_N_FOLD_ASSIGNMENT_ROWS:
        raise SystemExit("Step07 fold_assignments.tsv.gz row count mismatch")
    if count_gzip_data_rows(outdir / "fold_assignments.tsv.gz") != expected_fold_assignment_rows:
        raise SystemExit("Step07 fold_assignments.tsv.gz row count does not match metadata design")

    pred_path = outdir / "predictions.tsv.gz"
    if pred_path.exists():
        if read_gzip_tsv_header(pred_path) != EXPECTED_PREDICTION_HEADER:
            raise SystemExit("Step07 predictions.tsv.gz header changed")
        if exact_reported_run and count_gzip_data_rows(pred_path) != EXPECTED_N_PREDICTION_ROWS:
            raise SystemExit("Step07 predictions.tsv.gz row count mismatch")
        if count_gzip_data_rows(pred_path) != expected_prediction_rows:
            raise SystemExit("Step07 predictions.tsv.gz row count does not match metadata design")


def main() -> None:
    ap = argparse.ArgumentParser(description="Check Step07 gene-class prediction outputs.")
    ap.add_argument("--outdir", default=str(DEFAULT_OUTDIR))
    ap.add_argument("--labels-tsv", default=str(DEFAULT_LABELS_TSV))
    ap.add_argument("--step05-npz", default=str(DEFAULT_STEP05_NPZ))
    ap.add_argument(
        "--skip-expected",
        action="store_true",
        help=(
            "Run generic metadata-based checks for smoke or non-reported designs. "
            "The checker never reads expected_outputs.json."
        ),
    )
    args = ap.parse_args()

    outdir = Path(args.outdir)
    exact_reported_run = not args.skip_expected
    check_labels_match_basis(Path(args.labels_tsv), Path(args.step05_npz))
    check_required_outputs(outdir, exact_reported_run)
    check_summary_tables(outdir, exact_reported_run)
    check_gzip_outputs(outdir, exact_reported_run)

    metadata = json.loads((outdir / "metadata.json").read_text())
    print(
        json.dumps(
            {
                "status": "ok",
                "outdir": str(outdir),
                "n_clean_labeled_genes": metadata["n_clean_labeled_genes"],
                "n_classes": metadata["n_classes"],
                "features": metadata["features"],
                "classifiers": metadata["classifiers"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
