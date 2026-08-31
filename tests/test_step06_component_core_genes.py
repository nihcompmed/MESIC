from __future__ import annotations

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
STEP06_RESULTS = ROOT / "results" / "step06_component_core_genes"
EXPECTED_OUTPUTS = STEP06_RESULTS / "expected_outputs.json"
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


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_gmt(path: Path) -> list[list[str]]:
    with path.open() as handle:
        return [line.rstrip("\n").split("\t") for line in handle if line.strip()]


def test_step06_expected_tracked_outputs_match_files() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for relative_path, facts in expected["tracked_outputs"].items():
        path = ROOT / relative_path
        assert path.exists(), f"Missing tracked Step06 output: {relative_path}"
        assert path.stat().st_size == facts["bytes"]
        assert sha256_file(path) == facts["sha256"]


def test_step06_metadata_and_counts_match_selected_seed021() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    metadata = json.loads((STEP06_RESULTS / "step06_component_core_genes_metadata.json").read_text())
    invariants = expected["core_invariants"]

    assert metadata["fit_tag"] == expected["selected_fit"]["fit_tag"]
    assert metadata["n_genes"] == invariants["n_genes"]
    assert metadata["n_components"] == invariants["n_components"]
    assert metadata["n_core_gene_rows"] == invariants["n_core_gene_rows"]
    assert metadata["n_unique_core_genes"] == invariants["n_unique_core_genes"]
    assert metadata["n_genes_in_multiple_component_cores"] == invariants["n_genes_in_multiple_component_cores"]
    assert metadata["component_core_count_median"] == invariants["component_core_count_median"]
    assert metadata["component_retained_energy_median"] == invariants["component_retained_energy_median"]
    assert metadata["component_summary_validation"] == "matched"


def test_step06_component_gene_sets_are_internally_consistent() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    invariants = expected["core_invariants"]
    simple_rows = read_tsv(STEP06_RESULTS / "selected_component_iterpr_gene_sets_simple.tsv")
    summary_rows = read_tsv(STEP06_RESULTS / "selected_component_core_gene_summary.tsv")
    long_rows = read_tsv(STEP06_RESULTS / "selected_component_core_genes_long.tsv")
    preview_rows = read_tsv(STEP06_RESULTS / "selected_component_core_genes_top20_preview.tsv")
    gmt_rows = read_gmt(STEP06_RESULTS / "selected_component_iterpr_gene_sets_simple.gmt")

    assert len(simple_rows) == invariants["n_components"]
    assert len(summary_rows) == invariants["n_components"]
    assert len(gmt_rows) == invariants["n_components"]
    assert len(long_rows) == invariants["n_core_gene_rows"]
    assert len(preview_rows) == invariants["n_preview_rows"]

    simple_counts = [int(row["iterpr_gene_count"]) for row in simple_rows]
    assert sum(simple_counts) == invariants["n_core_gene_rows"]
    assert min(simple_counts) == invariants["component_core_count_min"]
    assert int(np.median(simple_counts)) == invariants["component_core_count_median"]
    assert max(simple_counts) == invariants["component_core_count_max"]

    for simple_row, summary_row, gmt_row in zip(simple_rows, summary_rows, gmt_rows):
        component_code = f"C{int(simple_row['component_1based']):02d}"
        simple_genes = simple_row["gene_symbols"].split(",") if simple_row["gene_symbols"] else []
        assert summary_row["component_code"] == component_code
        assert gmt_row[0] == component_code
        assert len(simple_genes) == int(simple_row["iterpr_gene_count"])
        assert gmt_row[2:] == simple_genes

    gene_counter = Counter(row["gene_symbol"] for row in long_rows)
    assert len(gene_counter) == invariants["n_unique_core_genes"]
    assert sum(count > 1 for count in gene_counter.values()) == invariants["n_genes_in_multiple_component_cores"]
    assert max(gene_counter.values()) == invariants["max_components_per_gene"]


def test_step06_background_matches_step05_basis_gene_order() -> None:
    background = (STEP06_RESULTS / "selected_n21788_modeled_gene_background.txt").read_text().splitlines()
    with np.load(STEP05_NPZ, allow_pickle=False) as npz:
        genes = np.asarray(npz["genes"]).astype(str).tolist()
    assert background == genes


def test_step06_tracked_text_outputs_do_not_contain_old_paths() -> None:
    forbidden = ["/data/", "/Users/", "redopipeline", "GeneSPARbiowulf"]
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for relative_path in expected["tracked_outputs"]:
        path = ROOT / relative_path
        if path.suffix in {".json", ".tsv", ".txt", ".gmt", ".md"}:
            text = path.read_text(errors="replace")
            assert not any(token in text for token in forbidden), path
