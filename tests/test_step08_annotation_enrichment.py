from __future__ import annotations

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STEP08_RESULTS = ROOT / "results" / "step08_annotation_enrichment"
EXPECTED_OUTPUTS = STEP08_RESULTS / "expected_outputs.json"
STEP06_CORE_SIMPLE = ROOT / "results" / "step06_component_core_genes" / "selected_component_iterpr_gene_sets_simple.tsv"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def line_count(path: Path) -> int:
    with path.open("rb") as handle:
        return sum(1 for _ in handle)


def test_step08_expected_files_match_tracked_inputs_and_outputs() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for collection in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[collection].items():
            path = ROOT / relative_path
            assert path.exists(), f"Missing {relative_path}"
            assert path.stat().st_size == facts["bytes"]
            assert sha256_file(path) == facts["sha256"]
            if "rows_including_header" in facts:
                assert line_count(path) == facts["rows_including_header"]


def test_step08_metadata_matches_expected_parameters_and_invariants() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    metadata = json.loads((STEP08_RESULTS / "run_metadata.json").read_text())
    wrapper = json.loads((STEP08_RESULTS / "step08_wrapper_metadata.json").read_text())

    assert wrapper["step"] == "step08_annotation_enrichment"
    for key, value in expected["parameters"].items():
        assert metadata[key] == value
    for key in [
        "n_background_genes",
        "n_components",
        "n_core_gene_rows",
        "n_unique_core_genes",
        "n_gene_sets_input",
        "n_gene_sets_tested_after_background_and_size_filter",
        "n_unresolved_components",
    ]:
        assert metadata[key] == expected["invariants"][key]


def test_step08_component_tables_cover_step06_components() -> None:
    core = {int(row["component_1based"]): row for row in read_tsv(STEP06_CORE_SIMPLE)}
    labels = {int(row["component_1based"]): row for row in read_tsv(STEP08_RESULTS / "component_label_summary.tsv")}
    card = {int(row["component_1based"]): row for row in read_tsv(STEP08_RESULTS / "component_card_display_table.tsv")}
    coverage = {
        int(row["component_1based"]): row
        for row in read_tsv(STEP08_RESULTS / "component_go_reactome_rnacentral_theme_coverage_summary.tsv")
    }

    expected_components = set(range(1, 51))
    assert set(core) == expected_components
    assert set(labels) == expected_components
    assert set(card) == expected_components
    assert set(coverage) == expected_components

    for component in expected_components:
        assert int(labels[component]["core_gene_count"]) == int(core[component]["iterpr_gene_count"])
        assert int(card[component]["core_gene_count"]) == int(core[component]["iterpr_gene_count"])
        assert int(coverage[component]["core_gene_count"]) == int(core[component]["iterpr_gene_count"])


def test_step08_phrase_audit_classification_counts_are_expected() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    observed = Counter(
        row["summary_text_signal_class"]
        for row in read_tsv(STEP08_RESULTS / "resolved_component_summary_text_phrase_classification.tsv")
    )
    assert dict(sorted(observed.items())) == expected["invariants"]["phrase_classification_counts"]
    assert sum(observed.values()) == expected["invariants"]["n_resolved_phrase_classification_rows"]


def test_step08_public_text_outputs_do_not_contain_old_paths_or_old_step_names() -> None:
    forbidden = [
        "/data/",
        "/Users/",
        "GeneSPARbiowulf",
        "seed077",
        "step07_wrapper_metadata",
        "07_annotation_enrichment",
        "top_step07",
        "step07_annotation",
    ]
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    paths = list(expected["tracked_inputs"]) + list(expected["tracked_outputs"]) + [
        "pipeline/step08_annotation_enrichment/README.md",
        "results/step08_annotation_enrichment/expected_outputs.json",
    ]
    for relative_path in paths:
        path = ROOT / relative_path
        if path.suffix in {".json", ".tsv", ".txt", ".md"}:
            text = path.read_text(errors="replace")
            assert not any(token in text for token in forbidden), path
