#!/usr/bin/env python
"""Validate Step08 annotation-enrichment outputs and input contracts.

This checker is designed for reviewer-facing reproducibility. It does not rely
on a pre-existing `results/step08_annotation_enrichment/expected_outputs.json`
file, because `results/` is treated as generated local output. Instead, the
contract is encoded here and in the Step08 README:

  * Step06 supplies component cores and the modeled 21,788-gene background.
  * Step01 supplies cleaned NCBI summary text for the phrase audit/export.
  * Supplemental Data supplies frozen GO, Reactome, and RNAcentral GMT snapshots.

Run this after `run_annotation_enrichment.sh`; it verifies required inputs,
frozen GMT checksums, expected table shapes, key metadata parameters, and phrase
audit class counts.
"""

from __future__ import annotations

import hashlib
import json
import os
from collections import Counter
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
OUTDIR = Path(
    os.environ.get(
        "ANNOTATION_ENRICHMENT_OUTBASE",
        ROOT / "results/step08_annotation_enrichment",
    )
)

STEP01_SUMMARY_TSV = (
    ROOT
    / "results/step01_ncbi_summary_pubmedbert_input/"
    "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv"
)
STEP06_CORE_SIMPLE = (
    ROOT
    / "results/step06_component_core_genes/"
    "selected_component_iterpr_gene_sets_simple.tsv"
)
STEP06_CORE_LONG = (
    ROOT
    / "results/step06_component_core_genes/selected_component_core_genes_long.tsv"
)
STEP06_BACKGROUND = (
    ROOT
    / "results/step06_component_core_genes/"
    "selected_n21788_modeled_gene_background.txt"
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


def count_lines(path: Path) -> int:
    with path.open("rb") as handle:
        return sum(1 for _ in handle)


def read_tsv(name: str) -> pd.DataFrame:
    path = OUTDIR / name
    if not path.exists():
        raise SystemExit(f"Missing required Step08 output: {path}")
    return pd.read_csv(path, sep="\t")


def require_path(path: Path, label: str) -> None:
    if not path.exists():
        raise SystemExit(f"Missing Step08 {label}: {path}")


def require_components(df: pd.DataFrame, name: str) -> None:
    if "component_1based" not in df.columns:
        raise SystemExit(f"{name} is missing component_1based")
    observed = sorted(df["component_1based"].astype(int).unique().tolist())
    expected = list(range(1, 51))
    if observed != expected:
        raise SystemExit(f"{name} does not cover all 50 components: {observed}")


def check_inputs() -> None:
    for label, path in [
        ("Step01 summary TSV", STEP01_SUMMARY_TSV),
        ("Step06 simple core TSV", STEP06_CORE_SIMPLE),
        ("Step06 long core TSV", STEP06_CORE_LONG),
        ("Step06 modeled-gene background", STEP06_BACKGROUND),
    ]:
        require_path(path, label)

    for relative_path, facts in GMT_FACTS.items():
        path = ROOT / relative_path
        require_path(path, "Supplemental Data GMT")
        observed_sha = sha256_file(path)
        if observed_sha != facts["sha256"]:
            raise SystemExit(
                f"{relative_path} SHA256 mismatch: {observed_sha} != {facts['sha256']}"
            )
        observed_rows = count_lines(path)
        if observed_rows != facts["rows"]:
            raise SystemExit(
                f"{relative_path} row count changed: {observed_rows} != {facts['rows']}"
            )


def check_metadata() -> tuple[dict, dict]:
    metadata_path = OUTDIR / "run_metadata.json"
    wrapper_path = OUTDIR / "step08_wrapper_metadata.json"
    require_path(metadata_path, "run metadata")
    require_path(wrapper_path, "wrapper metadata")
    metadata = json.loads(metadata_path.read_text())
    wrapper = json.loads(wrapper_path.read_text())

    if wrapper.get("step") != "step08_annotation_enrichment":
        raise SystemExit("step08_wrapper_metadata.json has the wrong step value")
    for key, expected in EXPECTED_PARAMETERS.items():
        observed = metadata.get(key)
        if observed != expected:
            raise SystemExit(f"run_metadata {key} changed: {observed} != {expected}")
    for key, expected in EXPECTED_INVARIANTS.items():
        observed = int(metadata.get(key, -1))
        if observed != expected:
            raise SystemExit(f"run_metadata {key} changed: {observed} != {expected}")
    return metadata, wrapper


def check_output_tables(metadata: dict) -> dict[str, pd.DataFrame]:
    tables = {name: read_tsv(name) for name in EXPECTED_ROWS}
    for name, expected_rows in EXPECTED_ROWS.items():
        observed_rows = len(tables[name])
        if observed_rows != expected_rows:
            raise SystemExit(f"{name} has {observed_rows} rows, expected {expected_rows}")

    for name in [
        "component_annotation_coverage.tsv",
        "component_card_display_table.tsv",
        "component_go_reactome_rnacentral_theme_coverage_summary.tsv",
        "component_label_summary.tsv",
        "component_summary_text_phrase_audit.tsv",
    ]:
        require_components(tables[name], name)

    card = tables["component_card_display_table.tsv"]
    unresolved_from_card = int((card["status"].astype(str) == "Unresolved").sum())
    if unresolved_from_card != int(metadata["n_unresolved_components"]):
        raise SystemExit(
            "Card unresolved count does not match metadata: "
            f"{unresolved_from_card} vs {metadata['n_unresolved_components']}"
        )
    return tables


def check_phrase_classification(tables: dict[str, pd.DataFrame]) -> None:
    resolved = tables["resolved_component_summary_text_phrase_classification.tsv"]
    observed = Counter(resolved["summary_text_signal_class"].astype(str))
    if dict(sorted(observed.items())) != EXPECTED_PHRASE_CLASS_COUNTS:
        raise SystemExit(
            "Resolved phrase-classification counts changed: "
            f"{dict(sorted(observed.items()))} != {EXPECTED_PHRASE_CLASS_COUNTS}"
        )


def main() -> None:
    check_inputs()
    metadata, wrapper = check_metadata()
    tables = check_output_tables(metadata)
    check_phrase_classification(tables)

    report = {
        "status": "ok",
        "outdir": str(OUTDIR),
        "gene_set_dir": str(ROOT / "supplemental_data/step08_annotation_gene_sets/data"),
        "n_components": int(metadata["n_components"]),
        "n_core_gene_rows": int(metadata["n_core_gene_rows"]),
        "n_unique_core_genes": int(metadata["n_unique_core_genes"]),
        "n_gene_sets_input": int(metadata["n_gene_sets_input"]),
        "n_gene_sets_tested_after_filter": int(
            metadata["n_gene_sets_tested_after_background_and_size_filter"]
        ),
        "n_theme_rows": int(len(tables["component_theme_summary.tsv"])),
        "n_gene_theme_ledger_rows": int(len(tables["component_gene_theme_ledger.tsv"])),
        "n_unresolved_components": int(metadata["n_unresolved_components"]),
        "wrapper_gmt_inputs_recorded": len(wrapper.get("gmt_inputs", [])),
    }
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
