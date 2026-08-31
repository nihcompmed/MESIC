from __future__ import annotations

import csv
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
STEP07_RESULTS = ROOT / "results" / "step07_gene_class_prediction"
EXPECTED_OUTPUTS = STEP07_RESULTS / "expected_outputs.json"
LABELS_TSV = (
    ROOT
    / "pipeline"
    / "step07_gene_class_prediction"
    / "input_data"
    / "genespar_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv"
)
STEP05_NPZ = (
    ROOT
    / "results"
    / "step05_selected_basis"
    / "genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz"
)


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


def count_gzip_lines(path: Path) -> int:
    with gzip.open(path, "rt") as handle:
        return sum(1 for _ in handle)


def test_step07_expected_files_match_tracked_outputs() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for collection in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[collection].items():
            path = ROOT / relative_path
            assert path.exists(), f"Missing {relative_path}"
            assert path.stat().st_size == facts["bytes"]
            assert sha256_file(path) == facts["sha256"]
            if path.suffix == ".gz":
                assert sha256_gzip_payload(path) == facts["uncompressed_sha256"]
                assert count_gzip_lines(path) == facts["rows_including_header"]


def test_step07_label_table_matches_step05_gene_order() -> None:
    label_rows = read_tsv(LABELS_TSV)
    label_genes = [row["gene"] for row in label_rows]
    with np.load(STEP05_NPZ, allow_pickle=False) as npz:
        basis_genes = np.asarray(npz["genes"]).astype(str).tolist()
    assert label_genes == basis_genes


def test_step07_design_and_row_counts_are_consistent() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    metadata = json.loads((STEP07_RESULTS / "metadata.json").read_text())
    design = expected["design"]
    invariants = expected["invariants"]

    assert metadata["repository_step"] == "step07_gene_class_prediction"
    assert metadata["features"] == design["features"]
    assert metadata["classifiers"] == design["classifiers"]
    assert metadata["n_splits"] == design["n_splits"]
    assert metadata["n_repeats"] == design["n_repeats"]
    assert metadata["seed"] == design["seed"]
    assert metadata["n_clean_labeled_genes"] == invariants["n_clean_labeled_genes"]
    assert metadata["n_classes"] == invariants["n_classes"]

    expected_fold_rows = (
        design["n_splits"]
        * design["n_repeats"]
        * len(design["features"])
        * len(design["classifiers"])
    )
    assert len(read_tsv(STEP07_RESULTS / "fold_metrics.tsv")) == expected_fold_rows
    assert len(read_tsv(STEP07_RESULTS / "per_class_metrics.tsv")) == invariants["n_per_class_metric_rows"]
    assert len(read_tsv(STEP07_RESULTS / "paired_m_vs_p_by_fold.tsv")) == invariants["n_paired_by_fold_rows"]
    assert len(read_tsv(STEP07_RESULTS / "repeat_pooled_metrics.tsv")) == invariants["n_repeat_pooled_metric_rows"]


def test_step07_label_counts_match_expected_classes() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    observed = Counter()
    for row in read_tsv(STEP07_RESULTS / "label_counts.tsv"):
        observed[row["gene_type"]] = int(row["n_genes"])
    assert observed == Counter(expected["label_counts"])
    assert sum(observed.values()) == expected["invariants"]["n_clean_labeled_genes"]


def test_step07_tracked_text_outputs_do_not_contain_old_paths_or_old_basis() -> None:
    forbidden = ["/data/", "/Users/", "GeneSPARbiowulf", "seed077"]
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    paths = list(expected["tracked_inputs"]) + list(expected["tracked_outputs"]) + [
        "pipeline/step07_gene_class_prediction/README.md",
    ]
    for relative_path in paths:
        path = ROOT / relative_path
        if path.suffix in {".json", ".tsv", ".txt", ".md"}:
            text = path.read_text(errors="replace")
            assert not any(token in text for token in forbidden), path
