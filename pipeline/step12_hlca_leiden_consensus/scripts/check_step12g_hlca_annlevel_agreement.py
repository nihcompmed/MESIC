#!/usr/bin/env python3
"""Validate the Step12g HLCA annotation-level agreement contract.

By default this checker validates the source-tree contract: Step12g must be
documented as a downstream generated-output step that reads Step12 final labels
and Step09-prepared HLCA annotation metadata, not `data/frozen_inputs` and not
any legacy standalone annotation-agreement expected-output manifest.

After Step12g has been run, pass `--check-generated` to validate the generated
agreement table and run summary against the historical manuscript invariants.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[3]
STEP_DIR = ROOT / "pipeline" / "step12_hlca_leiden_consensus"
RESULTS = ROOT / "results" / "step12_hlca_leiden_consensus" / "annlevel_agreement"
README = STEP_DIR / "README.md"
DETAIL_README = STEP_DIR / "README_step12g_hlca_annlevel_agreement.md"
COMPUTE_SCRIPT = STEP_DIR / "scripts" / "compute_hlca_annlevel_agreement.py"
CHECK_SCRIPT = STEP_DIR / "scripts" / "check_step12g_hlca_annlevel_agreement.py"
METRICS_TSV = RESULTS / "hlca_annotation_level_agreement_with_leiden_consensus95_confident_cells.tsv"
RUN_SUMMARY = RESULTS / "run_summary.json"

EXPECTED_COUNTS = {
    "n_label_rows": 121894,
    "n_annotation_rows": 121894,
    "n_joined_rows": 121894,
    "n_confident_cells": 117928,
    "n_uncertain_cells": 3966,
}

EXPECTED_METRIC_INVARIANTS = {
    "ann_level_1": {
        "n_cells_compared": 117928,
        "coverage_percent": 100.0,
        "n_labels_same_cell_including_blank": 4,
        "ARI_same_cells_blank_as_category": 0.5125869682585449,
        "AMI_same_cells_blank_as_category": 0.6157297812386239,
        "V_measure_same_cells_blank_as_category": 0.6157480959904875,
    },
    "ann_level_2": {
        "n_cells_compared": 117928,
        "coverage_percent": 100.0,
        "n_labels_same_cell_including_blank": 11,
        "ARI_same_cells_blank_as_category": 0.7137019143766761,
        "AMI_same_cells_blank_as_category": 0.7213521377141143,
        "V_measure_same_cells_blank_as_category": 0.7213887468807577,
    },
    "ann_level_3": {
        "n_cells_compared": 117928,
        "coverage_percent": 99.39963367478461,
        "n_labels_same_cell_including_blank": 25,
        "ARI_same_cells_blank_as_category": 0.561103121016644,
        "AMI_same_cells_blank_as_category": 0.666540775518146,
        "V_measure_same_cells_blank_as_category": 0.6666276450303293,
    },
    "ann_level_4": {
        "n_cells_compared": 117928,
        "coverage_percent": 72.9919951156638,
        "n_labels_same_cell_including_blank": 38,
        "ARI_same_cells_blank_as_category": 0.35300291693320984,
        "AMI_same_cells_blank_as_category": 0.5677958718655118,
        "V_measure_same_cells_blank_as_category": 0.5679608832255614,
    },
    "ann_level_5": {
        "n_cells_compared": 117928,
        "coverage_percent": 21.466488026592497,
        "n_labels_same_cell_including_blank": 15,
        "ARI_same_cells_blank_as_category": 0.060455729830428614,
        "AMI_same_cells_blank_as_category": 0.2980481423680875,
        "V_measure_same_cells_blank_as_category": 0.2982266690814489,
    },
}


def normalize(text: str) -> str:
    return " ".join(text.split())


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def require_equal(observed: Any, expected: Any, label: str) -> None:
    if observed != expected:
        raise SystemExit("%s: observed %r, expected %r" % (label, observed, expected))


def require_close(observed: float, expected: float, label: str, tolerance: float = 1e-12) -> None:
    if abs(observed - expected) > tolerance:
        raise SystemExit("%s: observed %.17g, expected %.17g" % (label, observed, expected))


def require_file(path: Path, label: str) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit("Missing or empty %s: %s" % (label, path))


def require_snippets(path: Path, snippets: list[str]) -> None:
    text = path.read_text(errors="replace")
    normalized = normalize(text)
    for snippet in snippets:
        if normalize(snippet) not in normalized:
            raise SystemExit("Missing documented contract text in %s: %r" % (path.relative_to(ROOT), snippet))


def row_by_annotation(rows: list[dict[str, str]], annotation: str) -> dict[str, str]:
    for row in rows:
        if row["HLCA_annotation"] == annotation:
            return row
    raise SystemExit("Missing annotation row: %s" % annotation)


def check_source_tree() -> None:
    require_snippets(
        README,
        [
            "Step12g: Annotation-Level Agreement",
            "run_step12g_annlevel_agreement.sh",
            "results/step12_hlca_leiden_consensus/annlevel_agreement/",
        ],
    )
    require_snippets(
        DETAIL_README,
        [
            "Default reviewer-facing inputs",
            "final_consensus_labels_threshold_0p95.tsv",
            "banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz",
            "joins labels to annotations by `cell_index`",
            "reads only metadata arrays",
            "It does not read any legacy standalone annotation-agreement expected-output manifest",
        ],
    )
    require_snippets(
        COMPUTE_SCRIPT,
        [
            "Default reviewer-facing inputs",
            "The Step12 final-label table is joined to the annotation metadata by `cell_index`",
            "this script reads only `cell_ids` and `ann_level_1` through `ann_level_5`",
            "it does not load or use the CSR expression matrix arrays",
            "not the default reviewer-facing path",
        ],
    )

    compute_text = COMPUTE_SCRIPT.read_text(errors="replace")
    check_text = CHECK_SCRIPT.read_text(errors="replace")
    readme_text = README.read_text(errors="replace") + "\n" + DETAIL_README.read_text(errors="replace")
    forbidden_pairs = [
        "DEFAULT_LABELS_TSV = ROOT / \"data\"",
        "DEFAULT_ANNOTATIONS_TSV = ROOT / \"data\"",
        "EXPECTED" + "_OUTPUTS =",
    ]
    for token in forbidden_pairs:
        if token in compute_text or token in check_text:
            raise SystemExit("Forbidden Step12g source contract token: %s" % token)
    historical_data_token = "data" + "/frozen_inputs"
    if historical_data_token in readme_text and "not the default" not in readme_text:
        raise SystemExit("Step12g README mentions historical frozen inputs without marking them non-default")

    for path in [README, DETAIL_README, COMPUTE_SCRIPT, CHECK_SCRIPT, STEP_DIR / "run_step12g_annlevel_agreement.sh"]:
        text = path.read_text(errors="replace")
        for token in ["/" + "Users/", "GeneSPAR" + "biowulf", "redo" + "pipeline", "D" + "ROSS"]:
            if token in text:
                raise SystemExit("Forbidden public token %r in %s" % (token, path.relative_to(ROOT)))


def check_generated_outputs() -> None:
    require_file(METRICS_TSV, "Step12g metrics TSV")
    rows = read_tsv(METRICS_TSV)
    require_equal(len(rows), 5, "agreement metric row count")
    for annotation, expected_row in EXPECTED_METRIC_INVARIANTS.items():
        row = row_by_annotation(rows, annotation)
        for key, expected_value in expected_row.items():
            observed = row[key]
            if isinstance(expected_value, int):
                require_equal(int(observed), expected_value, "%s %s" % (annotation, key))
            else:
                require_close(float(observed), float(expected_value), "%s %s" % (annotation, key))

    require_file(RUN_SUMMARY, "Step12g run summary JSON")
    summary = json.loads(RUN_SUMMARY.read_text())
    require_equal(summary["step"], "step12g_hlca_annlevel_agreement", "summary step")
    require_equal(summary["counts"], EXPECTED_COUNTS, "summary counts")
    params = summary["parameters"]
    require_equal(params["annotation_levels"], [f"ann_level_{level}" for level in range(1, 6)], "annotation levels")
    require_equal(params["uncertain_label"], "uncertain", "uncertain label")
    require_equal(params["blank_category"], "__blank__", "blank category")
    require_equal(params["ami_average_method"], "arithmetic", "AMI average method")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check-generated",
        action="store_true",
        help="Also validate generated Step12g outputs under results/.",
    )
    parser.add_argument(
        "--source-tree-only",
        action="store_true",
        help="Accepted for consistency with other step checkers; this is the default behavior.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    check_source_tree()
    if args.check_generated:
        check_generated_outputs()
    print("Step12g HLCA annotation-level agreement checks passed.")


if __name__ == "__main__":
    main()
