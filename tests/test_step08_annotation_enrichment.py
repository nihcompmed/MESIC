from __future__ import annotations

import ast
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP08_DIR = ROOT / "pipeline" / "step08_annotation_enrichment"
STEP08_RESULTS = ROOT / "results" / "step08_annotation_enrichment"
STEP06_CORE_SIMPLE = (
    ROOT
    / "results/step06_component_core_genes/"
    "selected_component_iterpr_gene_sets_simple.tsv"
)

GMT_FACTS = {
    "supplemental_data/step08_annotation_gene_sets/data/go/go_bp_human_from_gaf.gmt": {
        "rows": 8098,
        "sha256": "a7d42e7a48340ddbd5c7373e7ae3828039f181dbdbfa7f9d06731d95dfd8f82e",
    },
    "supplemental_data/step08_annotation_gene_sets/data/go/go_cc_human_from_gaf.gmt": {
        "rows": 1244,
        "sha256": "808aad756405607f2e61238d65932738e52bfc967ecc49fb9c9c61575543eabf",
    },
    "supplemental_data/step08_annotation_gene_sets/data/go/go_mf_human_from_gaf.gmt": {
        "rows": 2179,
        "sha256": "95403ef026c8118326c5fcd2465475d96b641d3836cac1b627b887f51750f1b1",
    },
    "supplemental_data/step08_annotation_gene_sets/data/reactome/ReactomePathways.gmt": {
        "rows": 2868,
        "sha256": "89983d5c1f0af11c52edfeee7323eb425580ac6281d387a528562ab1787ce56b",
    },
    "supplemental_data/step08_annotation_gene_sets/data/rnacentral/rnacentral_hgnc_joined_rna_gene_sets.gmt": {
        "rows": 10,
        "sha256": "aa0b4015ccbe587cb9b080a654c49e92d7c1ebf647a13ffd12bc6a6cfc8bca4d",
    },
}

SUPPLEMENTAL_PROVENANCE_FACTS = {
    "supplemental_data/step08_annotation_gene_sets/data/rnacentral/rnacentral_hgnc_joined_rna_gene_sets_audit.tsv": {
        "rows": 11,
        "sha256": "461c9025068030c75aa58d13a1d4d6b23d1205389041fd2e06b4cc4899681e3b",
    },
}

EXPECTED_PARAMETERS = {
    "min_overlap": 2,
    "min_term_size": 5,
    "max_term_size": 500,
    "source_max_term_size": {"RNAcentral": 2500},
    "q_threshold": 0.05,
    "filter_q": "component",
    "cluster_jaccard": 0.5,
    "cluster_overlap_coeff": 0.7,
    "max_themes_per_component": 0,
}

EXPECTED_INVARIANTS = {
    "n_background_genes": 21788,
    "n_components": 50,
    "n_core_gene_rows": 4412,
    "n_unique_core_genes": 4165,
    "n_gene_sets_input": 14399,
    "n_gene_sets_tested_after_background_and_size_filter": 13029,
    "n_unresolved_components": 8,
}

EXPECTED_ROWS = {
    "component_annotation_coverage.tsv": 50,
    "component_card_display_table.tsv": 50,
    "component_card_theme_gene_summary_texts_long.tsv": 4536,
    "component_gene_theme_ledger.tsv": 4536,
    "component_go_reactome_rnacentral_theme_coverage_summary.tsv": 50,
    "component_label_summary.tsv": 50,
    "component_summary_text_phrase_audit.tsv": 50,
    "component_summary_text_phrase_enrichment.tsv": 1005,
    "component_theme_enrichment_all_terms.tsv": 1981,
    "component_theme_summary.tsv": 118,
    "resolved_component_summary_text_phrase_classification.tsv": 42,
    "unresolved_component_diagnostics.tsv": 8,
}

EXPECTED_PHRASE_CLASS_COUNTS = {
    "boilerplate_or_name_template": 8,
    "mid_way": 6,
    "real_bio_word": 28,
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def line_count(path: Path) -> int:
    with path.open("rb") as handle:
        return sum(1 for _ in handle)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def require_generated_step08_results() -> None:
    required = [
        STEP08_RESULTS / "run_metadata.json",
        STEP08_RESULTS / "step08_wrapper_metadata.json",
        *[STEP08_RESULTS / name for name in EXPECTED_ROWS],
    ]
    missing = [path for path in required if not path.exists()]
    if missing:
        pytest.skip("Step08 generated outputs are local-only and not present.")


def test_step08_supplemental_gene_set_package_is_checksum_locked() -> None:
    checksum_text = (
        ROOT / "supplemental_data/step08_annotation_gene_sets/checksums.sha256"
    ).read_text()
    for relative_path, facts in {
        **GMT_FACTS,
        **SUPPLEMENTAL_PROVENANCE_FACTS,
    }.items():
        path = ROOT / relative_path
        assert path.exists(), relative_path
        assert line_count(path) == facts["rows"]
        assert sha256_file(path) == facts["sha256"]
        assert f"{facts['sha256']}  {Path(relative_path).relative_to('supplemental_data/step08_annotation_gene_sets')}" in checksum_text


def test_step08_scripts_have_reviewer_facing_docstrings() -> None:
    scripts = sorted((STEP08_DIR / "scripts").glob("*.py"))
    assert scripts
    for script in scripts:
        module = ast.parse(script.read_text())
        docstring = ast.get_docstring(module)
        assert docstring, f"{script.name} is missing a module docstring"
        assert len(docstring.split()) >= 12, f"{script.name} docstring is too terse"


def test_step08_code_uses_supplemental_gene_sets_and_step01_text_input() -> None:
    run_script = (STEP08_DIR / "scripts/run_go_reactome_rnacentral_enrichment.py").read_text()
    export_script = (STEP08_DIR / "scripts/build_component_card_theme_gene_summary_texts.py").read_text()
    figure3_export_script = (
        STEP08_DIR / "scripts/export_figure3_component_cards_9x5_plotting_table.py"
    ).read_text()
    checker_script = (STEP08_DIR / "scripts/check_step08_enrichment.py").read_text()
    wrapper = (STEP08_DIR / "run_annotation_enrichment.sh").read_text()

    assert "supplemental_data/step08_annotation_gene_sets/data" in run_script
    assert "STEP_DIR / \"external_gene_sets\"" not in run_script
    assert "data/frozen_inputs" not in export_script
    assert "results/step01_ncbi_summary_pubmedbert_input" in export_script
    assert "component_card_display_table.tsv" in figure3_export_script
    assert "figure_plotting/data/figure3_component_annotation_cards_9x5.tsv" in figure3_export_script
    assert "EXPECTED_OUTPUTS" not in checker_script
    assert "build_component_card_theme_gene_summary_texts.py" in wrapper
    assert "export_figure3_component_cards_9x5_plotting_table.py" in wrapper
    assert wrapper.index("build_component_card_theme_gene_summary_texts.py") < wrapper.index(
        "check_step08_enrichment.py"
    )
    assert wrapper.index("check_step08_enrichment.py") < wrapper.index(
        "export_figure3_component_cards_9x5_plotting_table.py"
    )


def test_step08_readme_states_input_output_contract() -> None:
    readme = (STEP08_DIR / "README.md").read_text()
    required_phrases = [
        "Step08 does not use Step07 outputs",
        "Input Contract",
        "supplemental_data/step08_annotation_gene_sets/data/go/go_bp_human_from_gaf.gmt",
        "results/step06_component_core_genes/selected_component_core_genes_long.tsv",
        "results/step01_ncbi_summary_pubmedbert_input",
        "Figure 3 Plotting-Table Export",
        "figure_plotting/data/figure3_component_annotation_cards_9x5.tsv",
        "does not read `expected_outputs.json`",
        "All files under `results/step08_annotation_enrichment/` are generated local outputs",
    ]
    for phrase in required_phrases:
        assert phrase in readme


def test_step08_pipeline_no_longer_requires_in_pipeline_external_gene_sets() -> None:
    assert not (STEP08_DIR / "external_gene_sets").exists()


def test_step08_generated_outputs_match_expected_shape_when_present() -> None:
    require_generated_step08_results()
    metadata = json.loads((STEP08_RESULTS / "run_metadata.json").read_text())
    wrapper = json.loads((STEP08_RESULTS / "step08_wrapper_metadata.json").read_text())

    assert wrapper["step"] == "step08_annotation_enrichment"
    for key, value in EXPECTED_PARAMETERS.items():
        assert metadata[key] == value
    for key, value in EXPECTED_INVARIANTS.items():
        assert metadata[key] == value

    for name, expected_rows in EXPECTED_ROWS.items():
        assert len(read_tsv(STEP08_RESULTS / name)) == expected_rows


def test_step08_component_tables_cover_step06_components_when_present() -> None:
    require_generated_step08_results()
    if not STEP06_CORE_SIMPLE.exists():
        pytest.skip("Step06 generated outputs are local-only and not present.")

    core = {int(row["component_1based"]): row for row in read_tsv(STEP06_CORE_SIMPLE)}
    labels = {
        int(row["component_1based"]): row
        for row in read_tsv(STEP08_RESULTS / "component_label_summary.tsv")
    }
    card = {
        int(row["component_1based"]): row
        for row in read_tsv(STEP08_RESULTS / "component_card_display_table.tsv")
    }
    coverage = {
        int(row["component_1based"]): row
        for row in read_tsv(
            STEP08_RESULTS
            / "component_go_reactome_rnacentral_theme_coverage_summary.tsv"
        )
    }

    expected_components = set(range(1, 51))
    assert set(core) == expected_components
    assert set(labels) == expected_components
    assert set(card) == expected_components
    assert set(coverage) == expected_components

    for component in expected_components:
        assert int(labels[component]["core_gene_count"]) == int(
            core[component]["iterpr_gene_count"]
        )
        assert int(card[component]["core_gene_count"]) == int(
            core[component]["iterpr_gene_count"]
        )
        assert int(coverage[component]["core_gene_count"]) == int(
            core[component]["iterpr_gene_count"]
        )


def test_step08_phrase_audit_classification_counts_when_present() -> None:
    require_generated_step08_results()
    observed = Counter(
        row["summary_text_signal_class"]
        for row in read_tsv(
            STEP08_RESULTS / "resolved_component_summary_text_phrase_classification.tsv"
        )
    )
    assert dict(sorted(observed.items())) == EXPECTED_PHRASE_CLASS_COUNTS
