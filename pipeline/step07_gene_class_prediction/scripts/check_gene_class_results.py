#!/usr/bin/env python
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTDIR = ROOT / "results" / "step07_gene_class_prediction"
DEFAULT_LABELS_TSV = (
    ROOT
    / "pipeline"
    / "step07_gene_class_prediction"
    / "input_data"
    / "genespar_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv"
)
DEFAULT_STEP05_NPZ = (
    ROOT
    / "results"
    / "step05_selected_basis"
    / "genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz"
)
FORBIDDEN_PATH_TOKENS = ["/data/", "/Users/", "GeneSPARbiowulf", "seed077"]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_gzip_payload(path: Path) -> str:
    digest = hashlib.sha256()
    with gzip.open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_gzip_tsv_header(path: Path) -> list[str]:
    with gzip.open(path, "rt", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        return next(reader)


def count_gzip_lines(path: Path) -> int:
    n = 0
    with gzip.open(path, "rt") as handle:
        for _ in handle:
            n += 1
    return n


def check_text_has_no_forbidden_tokens(path: Path) -> None:
    text = path.read_text(errors="replace")
    bad = [token for token in FORBIDDEN_PATH_TOKENS if token in text]
    if bad:
        raise SystemExit(f"{path} contains forbidden path/version tokens: {bad}")


def check_expected_files(expected: dict) -> None:
    for relative_path, facts in expected["tracked_outputs"].items():
        path = ROOT / relative_path
        if not path.exists():
            raise SystemExit(f"Missing Step07 tracked output: {relative_path}")
        if path.stat().st_size != facts["bytes"]:
            raise SystemExit(f"Size mismatch for {relative_path}")
        if sha256_file(path) != facts["sha256"]:
            raise SystemExit(f"SHA256 mismatch for {relative_path}")
        if path.suffix == ".gz":
            payload_sha = sha256_gzip_payload(path)
            if payload_sha != facts["uncompressed_sha256"]:
                raise SystemExit(f"Uncompressed SHA256 mismatch for {relative_path}")
            if count_gzip_lines(path) != facts["rows_including_header"]:
                raise SystemExit(f"Gzip row count mismatch for {relative_path}")
        elif path.suffix in {".json", ".tsv", ".txt", ".md"}:
            check_text_has_no_forbidden_tokens(path)

    for relative_path, facts in expected["tracked_inputs"].items():
        path = ROOT / relative_path
        if not path.exists():
            raise SystemExit(f"Missing Step07 tracked input: {relative_path}")
        if path.stat().st_size != facts["bytes"]:
            raise SystemExit(f"Size mismatch for {relative_path}")
        if sha256_file(path) != facts["sha256"]:
            raise SystemExit(f"SHA256 mismatch for {relative_path}")
        if path.suffix in {".json", ".tsv", ".md"}:
            check_text_has_no_forbidden_tokens(path)


def check_labels_match_basis(labels_tsv: Path, step05_npz: Path) -> None:
    labels = read_tsv(labels_tsv)
    label_genes = [row["gene"] for row in labels]
    with np.load(step05_npz, allow_pickle=False) as npz:
        basis_genes = np.asarray(npz["genes"]).astype(str).tolist()
    if label_genes != basis_genes:
        raise SystemExit("Step07 label table gene order does not match Step05 basis")


def check_summary_tables(outdir: Path, expected: dict | None) -> None:
    metadata = json.loads((outdir / "metadata.json").read_text())
    fold_metrics = read_tsv(outdir / "fold_metrics.tsv")
    per_class = read_tsv(outdir / "per_class_metrics.tsv")
    paired = read_tsv(outdir / "paired_m_vs_p_summary.tsv")
    label_counts = read_tsv(outdir / "label_counts.tsv")
    summary = read_tsv(outdir / "summary_by_condition_fold_mean.tsv")

    design = {
        "features": metadata["features"],
        "classifiers": metadata["classifiers"],
        "n_splits": int(metadata["n_splits"]),
        "n_repeats": int(metadata["n_repeats"]),
        "seed": int(metadata["seed"]),
    }
    if expected is not None:
        design = expected["design"]

    if metadata["repository_step"] != "step07_gene_class_prediction":
        raise SystemExit("Step07 metadata has the wrong repository_step")
    if metadata["features"] != design["features"]:
        raise SystemExit("Step07 metadata feature list changed")
    if metadata["classifiers"] != design["classifiers"]:
        raise SystemExit("Step07 metadata classifier list changed")
    if int(metadata["n_splits"]) != design["n_splits"]:
        raise SystemExit("Step07 n_splits changed")
    if int(metadata["n_repeats"]) != design["n_repeats"]:
        raise SystemExit("Step07 n_repeats changed")
    if int(metadata["seed"]) != design["seed"]:
        raise SystemExit("Step07 seed changed")

    expected_fold_rows = (
        design["n_splits"]
        * design["n_repeats"]
        * len(design["features"])
        * len(design["classifiers"])
    )
    if len(fold_metrics) != expected_fold_rows:
        raise SystemExit(f"fold_metrics row mismatch: {len(fold_metrics)} != {expected_fold_rows}")
    if len(summary) != len(design["features"]) * len(design["classifiers"]):
        raise SystemExit("summary_by_condition_fold_mean row count mismatch")
    if len(paired) != len(design["classifiers"]):
        raise SystemExit("paired_m_vs_p_summary row count mismatch")
    expected_per_class_rows = (
        expected["invariants"]["n_per_class_metric_rows"]
        if expected is not None
        else expected_fold_rows * int(metadata["n_classes"])
    )
    if len(per_class) != expected_per_class_rows:
        raise SystemExit("per_class_metrics row count mismatch")

    counts = Counter()
    for row in label_counts:
        counts[row["gene_type"]] = int(row["n_genes"])
    if sum(counts.values()) != int(metadata["n_clean_labeled_genes"]):
        raise SystemExit("label_counts total does not match clean labeled gene count")
    if len(counts) != int(metadata["n_classes"]):
        raise SystemExit("label_counts class count changed")
    if expected is not None and counts != Counter(expected["label_counts"]):
        raise SystemExit("label_counts.tsv values changed")

    repeat_summary_path = outdir / "summary_by_condition_repeat_pooled.tsv"
    if repeat_summary_path.exists():
        repeat_summary = read_tsv(repeat_summary_path)
        if len(repeat_summary) != len(design["features"]) * len(design["classifiers"]):
            raise SystemExit("summary_by_condition_repeat_pooled row count mismatch")


def check_gzip_headers(outdir: Path, expected: dict) -> None:
    fold_header = read_gzip_tsv_header(outdir / "fold_assignments.tsv.gz")
    pred_header = read_gzip_tsv_header(outdir / "predictions.tsv.gz")
    if fold_header != expected["gzip_headers"]["fold_assignments"]:
        raise SystemExit("fold_assignments.tsv.gz header changed")
    if pred_header != expected["gzip_headers"]["predictions"]:
        raise SystemExit("predictions.tsv.gz header changed")


def main() -> None:
    ap = argparse.ArgumentParser(description="Check Step07 gene-class prediction outputs.")
    ap.add_argument("--outdir", default=str(DEFAULT_OUTDIR))
    ap.add_argument("--labels-tsv", default=str(DEFAULT_LABELS_TSV))
    ap.add_argument("--step05-npz", default=str(DEFAULT_STEP05_NPZ))
    ap.add_argument("--skip-expected", action="store_true")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    expected_path = outdir / "expected_outputs.json"
    expected = None
    if not args.skip_expected:
        expected = json.loads(expected_path.read_text())

    if expected is not None:
        check_expected_files(expected)
    check_labels_match_basis(Path(args.labels_tsv), Path(args.step05_npz))
    check_summary_tables(outdir, expected)
    if expected is not None:
        check_gzip_headers(outdir, expected)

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
