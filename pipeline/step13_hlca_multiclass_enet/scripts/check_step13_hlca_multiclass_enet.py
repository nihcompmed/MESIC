#!/usr/bin/env python3
"""Validate the Step13 HLCA multiclass elastic-net reproducibility contract.

Inputs:
    The default mode reads Step13 source files, compact Step09/Step12 upstream
    summaries, and generated Step13 compact result tables. ``--check-generated``
    also checks ignored held-out prediction TSVs when they are present locally.
    ``--check-exact-manifest`` verifies the historical checksum manifest if the
    compact result bundle is available.

Outputs:
    A pass message or ``SystemExit`` describing the first failed contract
    check. This validator does not fit logistic-regression models, rerun
    cross-validation, or render figures.

Role:
    Lightweight validation script for the Step13 source-tree contract and the
    generated Step13 output bundle.
"""

from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import json
import subprocess
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[3]
STEP_DIR = ROOT / "pipeline" / "step13_hlca_multiclass_enet"
RESULTS = ROOT / "results" / "step13_hlca_multiclass_enet"
EXPECTED_OUTPUTS = RESULTS / "expected_outputs.json"
STEP09_SUMMARY = (
    ROOT
    / "results"
    / "step09_expression_projection"
    / "hlca_banovich_kropski"
    / "hlca_banovich_kropski_seed021_corefiltered_projection_summary.json"
)
STEP12_CONSENSUS_SUMMARY = (
    ROOT
    / "results"
    / "step12_hlca_leiden_consensus"
    / "consensus"
    / "summary"
    / "consensus_summary__leiden_nn40_r0p275_exact6.json"
)
STEP12_LABEL_COUNTS = (
    ROOT
    / "results"
    / "step12_hlca_leiden_consensus"
    / "consensus"
    / "summary"
    / "final_label_counts_by_threshold.tsv"
)

SELECTIONS = [
    "max_balanced_accuracy",
    "one_se_sparse",
    "within_0p5pp_sparse",
    "within_1pp_sparse",
]
RANKINGS = {
    "positive_centered_coefficient",
    "negative_centered_coefficient",
    "typical_support_vs_global",
    "positive_specific_high_score_margin",
    "negative_specific_low_score_margin",
    "strict_typical_support_vs_nearest_competitor",
}
EXPECTED_LABEL_COUNTS_0P95 = {
    "C1": 39728,
    "C2": 26839,
    "C3": 23677,
    "C4": 17730,
    "C5": 6794,
    "C6": 3160,
    "uncertain": 3966,
}

SOURCE_TEXT_FILES = [
    STEP_DIR / "README.md",
    STEP_DIR / "run_step13_hlca_multiclass_enet.sh",
    STEP_DIR / "plot_step13_hlca_multiclass_enet_panel.sh",
    STEP_DIR / "scripts" / "run_hlca_multiclass_enet_lr.py",
    STEP_DIR / "scripts" / "make_hlca_enet_multinomial_panelAB_shortnames.py",
    STEP_DIR / "scripts" / "check_step13_hlca_multiclass_enet.py",
    STEP_DIR / "scripts" / "export_figure6_hlca_enet_weights.py",
]

CORE_OUTPUTS = [
    RESULTS / "multiclass_enet_run_summary.json",
    RESULTS / "multiclass_enet_cv_grid.tsv",
    RESULTS / "multiclass_enet_selected_models.tsv",
    RESULTS / "multiclass_enet_heldout_test_metrics.tsv",
    RESULTS / "multiclass_enet_component_coefficients_long.tsv",
    RESULTS / "multiclass_enet_top10_components.tsv",
    RESULTS / "multiclass_enet_interpretation_summary.md",
    RESULTS / "multiclass_enet_citation_supported_interpretation.md",
]


def relative(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


def normalize(text: str) -> str:
    return " ".join(text.split())


def read_json(path: Path) -> dict[str, Any]:
    require_file(path)
    return json.loads(path.read_text())


def read_tsv(path: Path) -> list[dict[str, str]]:
    require_file(path)
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def line_count(path: Path) -> int:
    with path.open("rb") as handle:
        return sum(1 for _ in handle)


def require_file(path: Path) -> None:
    if not path.exists():
        raise SystemExit("Missing required file: %s" % relative(path))
    if path.is_file() and path.stat().st_size == 0:
        raise SystemExit("Empty required file: %s" % relative(path))


def require_equal(observed: Any, expected: Any, label: str) -> None:
    if observed != expected:
        raise SystemExit("%s: observed %r, expected %r" % (label, observed, expected))


def require_close(observed: float, expected: float, label: str, tolerance: float = 1e-10) -> None:
    if abs(observed - expected) > tolerance:
        raise SystemExit("%s: observed %.17g, expected %.17g" % (label, observed, expected))


def require_columns(rows: list[dict[str, str]], required: set[str], label: str) -> None:
    observed = set(rows[0]) if rows else set()
    missing = sorted(required.difference(observed))
    if missing:
        raise SystemExit("%s missing required columns: %r" % (label, missing))


def require_text(path: Path, snippets: list[str]) -> None:
    require_file(path)
    text = path.read_text(errors="replace")
    normalized_text = normalize(text)
    for snippet in snippets:
        if normalize(snippet) not in normalized_text:
            raise SystemExit("Missing required text in %s: %r" % (relative(path), snippet))


def require_module_docstring(path: Path, snippets: list[str]) -> None:
    require_file(path)
    parsed = ast.parse(path.read_text())
    docstring = ast.get_docstring(parsed) or ""
    for snippet in snippets:
        if snippet not in docstring:
            raise SystemExit("Missing module-docstring text in %s: %r" % (relative(path), snippet))


def check_source_tree() -> None:
    for path in SOURCE_TEXT_FILES:
        require_file(path)

    require_module_docstring(
        STEP_DIR / "scripts" / "run_hlca_multiclass_enet_lr.py",
        [
            "Fit the Step13 HLCA multiclass elastic-net interpretation model.",
            "Step09 Banovich/Kropski HLCA projection NPZ",
            "Step12 0.95 final Leiden",
            "Analysis-generating step",
            "--reuse-cv-grid",
        ],
    )
    require_module_docstring(
        STEP_DIR / "scripts" / "make_hlca_enet_multinomial_panelAB_shortnames.py",
        [
            "Render a legacy Step13/Step15 HLCA elastic-net support panel.",
            "display helper",
            "It does not fit the Step13 model",
            "export_figure6_hlca_enet_weights.py",
        ],
    )
    require_module_docstring(
        STEP_DIR / "scripts" / "export_figure6_hlca_enet_weights.py",
        [
            "Export and validate the Figure 6 component-weight input from Step13.",
            "figure6_hlca_enet_component_weights_3x2.ipynb",
            "squares each ``raw_coefficient``",
            "keeps the top five rows",
            "100 * raw_coefficient^2 / sum(raw_coefficient^2)",
            "This script does not read Step15 manuscript-support",
        ],
    )
    require_module_docstring(
        STEP_DIR / "scripts" / "check_step13_hlca_multiclass_enet.py",
        [
            "Validate the Step13 HLCA multiclass elastic-net reproducibility contract.",
            "This validator does not fit logistic-regression models",
            "Lightweight validation script",
        ],
    )

    require_text(
        STEP_DIR / "README.md",
        [
            "Step13 starts from two generated upstream analysis outputs",
            "Step09 Banovich/Kropski HLCA projection NPZ",
            "Step12 0.95 final Leiden consensus-label table",
            "does not read Step15 manuscript-support files",
            "multinomial logistic regression with `solver=saga`",
            "primary interpretation branch is `within_0p5pp_sparse`",
            "python pipeline/step13_hlca_multiclass_enet/scripts/export_figure6_hlca_enet_weights.py",
            "Figure 6 is derived from Step13 as follows",
            "relative_weight_percent = 100 * coefficient_energy / sum(coefficient_energy)",
            "Reviewer Validation",
            "Figure 6 Handoff",
        ],
    )
    require_text(
        STEP_DIR / "run_step13_hlca_multiclass_enet.sh",
        [
            "OMP_NUM_THREADS",
            "MKL_NUM_THREADS",
            "OPENBLAS_NUM_THREADS",
            "run_hlca_multiclass_enet_lr.py",
        ],
    )
    require_text(
        STEP_DIR / "plot_step13_hlca_multiclass_enet_panel.sh",
        ["make_hlca_enet_multinomial_panelAB_shortnames.py"],
    )

    model_text = (STEP_DIR / "scripts" / "run_hlca_multiclass_enet_lr.py").read_text(errors="replace")
    if "step15" in model_text.lower():
        raise SystemExit("The Step13 model script must not read Step15 support files.")

    forbidden = [
        "/Users/",
        "GeneSPARbiowulf",
        "redopipeline",
        "seed077",
        "BioBasis",
        "Step 8 HLCA projection",
        "Step 11 final labels",
        "New-P core-filtered",
    ]
    for path in [item for item in SOURCE_TEXT_FILES if item.name != "check_step13_hlca_multiclass_enet.py"]:
        text = path.read_text(errors="replace")
        for token in forbidden:
            if token in text:
                raise SystemExit("Forbidden public token %r in %s" % (token, relative(path)))


def check_upstream_handoff() -> None:
    step09 = read_json(STEP09_SUMMARY)
    require_equal(step09["step"], "step09_expression_projection", "Step09 summary step")
    require_equal(int(step09["n_cells"]), 121894, "Step09 HLCA n_cells")
    require_equal(int(step09["retained_n_components"]), 49, "Step09 retained components")
    require_equal(step09["dropped_component_1based"], [25], "Step09 dropped components")
    require_equal(step09["generated_npz"]["arrays"]["X_leiden"]["shape"], [121894, 49], "Step09 X_leiden shape")
    require_equal(step09["generated_npz"]["arrays"]["X_leiden"]["dtype"], "float32", "Step09 X_leiden dtype")

    step12 = read_json(STEP12_CONSENSUS_SUMMARY)
    require_equal(step12["setting_id"], "leiden_nn40_r0p275_exact6", "Step12 setting")
    require_equal(int(step12["n_neighbors"]), 40, "Step12 n_neighbors")
    require_close(float(step12["resolution"]), 0.275, "Step12 resolution")
    require_equal(int(step12["k"]), 6, "Step12 k")
    require_equal(int(step12["n_runs"]), 983, "Step12 selected seeds")
    require_equal(int(step12["n_cells"]), 121894, "Step12 n_cells")
    require_equal(int(step12["medoid_seed"]), 493, "Step12 medoid_seed")
    require_equal(int(step12["n_uncertain_threshold_0p95"]), 3966, "Step12 n_uncertain_threshold_0p95")

    label_rows = read_tsv(STEP12_LABEL_COUNTS)
    counts = {
        row["label"]: int(row["n_cells"])
        for row in label_rows
        if row["threshold_file"] == "final_consensus_labels_threshold_0p95.tsv"
    }
    require_equal(counts, EXPECTED_LABEL_COUNTS_0P95, "Step12 0.95 final-label counts")


def check_output_schemas_and_invariants() -> None:
    for path in CORE_OUTPUTS:
        require_file(path)
    for selection in SELECTIONS:
        for suffix in [
            "centered_coefficients_wide.tsv",
            "component_coefficients_long.tsv",
            "heldout_classification_report.tsv",
            "heldout_confusion_matrix.tsv",
        ]:
            require_file(RESULTS / f"multiclass_enet_{selection}_{suffix}")

    summary = read_json(RESULTS / "multiclass_enet_run_summary.json")
    require_equal(summary["feature_key"], "X_leiden", "feature_key")
    require_equal(summary["label_col"], "leiden_final_label", "label_col")
    require_equal(summary["excluded_labels"], ["uncertain"], "excluded_labels")
    require_equal(summary["labels_C"], [f"C{i}" for i in range(1, 7)], "labels_C")
    require_equal(summary["labels_L"], [f"L{i}" for i in range(1, 7)], "labels_L")
    require_equal(int(summary["n_cells_confident"]), 117928, "n_cells_confident")
    require_equal(int(summary["n_cells_train_for_cv"]), 94342, "n_cells_train_for_cv")
    require_equal(int(summary["n_cells_heldout_test"]), 23586, "n_cells_heldout_test")
    require_equal(int(summary["n_features"]), 49, "n_features")
    require_equal(int(summary["cv_folds"]), 4, "cv_folds")
    require_close(float(summary["test_size"]), 0.2, "test_size")
    require_equal(int(summary["random_state"]), 20260824, "random_state")
    require_equal(summary["primary_selection"], "within_0p5pp_sparse", "primary_selection")
    require_equal(len(summary["c_values"]), 18, "C grid length")
    require_equal(summary["l1_ratios"], [0.9, 1.0], "l1_ratio grid")

    cv_rows = read_tsv(RESULTS / "multiclass_enet_cv_grid.tsv")
    require_equal(len(cv_rows), 36, "CV grid rows")
    require_columns(
        cv_rows,
        {
            "C",
            "l1_ratio",
            "mean_cv_balanced_accuracy",
            "se_cv_balanced_accuracy",
            "mean_n_nonzero_coefficients",
            "fold1_balanced_accuracy",
            "fold4_balanced_accuracy",
        },
        "CV grid",
    )

    selected = {row["selection"]: row for row in read_tsv(RESULTS / "multiclass_enet_selected_models.tsv")}
    require_equal(sorted(selected), sorted(SELECTIONS), "selected model names")
    primary = selected["within_0p5pp_sparse"]
    require_close(float(primary["C"]), 0.007, "primary C")
    require_close(float(primary["l1_ratio"]), 1.0, "primary l1_ratio")
    require_close(
        float(primary["mean_cv_balanced_accuracy"]),
        0.9848085414941908,
        "primary mean CV balanced accuracy",
    )
    require_close(float(primary["delta_from_best_mean_cv_balanced_accuracy"]), 0.004415982137451757, "primary delta")

    heldout = {row["selection"]: row for row in read_tsv(RESULTS / "multiclass_enet_heldout_test_metrics.tsv")}
    require_equal(sorted(heldout), sorted(SELECTIONS), "held-out metric selections")
    primary_test = heldout["within_0p5pp_sparse"]
    require_close(float(primary_test["test_balanced_accuracy"]), 0.9850758358513524, "primary test balanced accuracy")
    require_close(float(primary_test["test_macro_f1"]), 0.971248333484642, "primary test macro F1")
    require_equal(
        int(primary_test["final_all_fit_n_nonzero_coefficients"]),
        114,
        "primary final all-fit nonzero coefficients",
    )

    coefficients = read_tsv(RESULTS / "multiclass_enet_component_coefficients_long.tsv")
    require_equal(len(coefficients), 4 * 6 * 49, "combined coefficient rows")
    require_columns(
        coefficients,
        {
            "selection",
            "cluster_C",
            "cluster_L",
            "feature_col_index",
            "component_1based",
            "component_code",
            "raw_coefficient",
            "centered_coefficient",
            "class_minus_global_mean_component_score",
            "typical_support_vs_global",
            "strict_typical_support_vs_nearest_competitor",
        },
        "combined coefficient table",
    )
    components = sorted({int(row["component_1based"]) for row in coefficients})
    require_equal(len(components), 49, "coefficient retained component count")
    if 25 in components:
        raise SystemExit("Step13 coefficient tables must not include dropped HLCA component C25.")

    for selection in SELECTIONS:
        rows = read_tsv(RESULTS / f"multiclass_enet_{selection}_component_coefficients_long.tsv")
        require_equal(len(rows), 6 * 49, "%s coefficient rows" % selection)

    top_rows = read_tsv(RESULTS / "multiclass_enet_top10_components.tsv")
    require_equal(len(top_rows), 4 * 6 * 6 * 10, "top10 component rows")
    require_equal({row["ranking"] for row in top_rows}, RANKINGS, "top10 ranking names")


def check_generated_predictions() -> None:
    for selection in SELECTIONS:
        path = RESULTS / f"multiclass_enet_{selection}_heldout_predictions.tsv"
        rows = read_tsv(path)
        require_equal(len(rows), 23586, "%s held-out prediction rows" % selection)
        require_columns(
            rows,
            {
                "cell_id",
                "true_cluster_C",
                "true_cluster_L",
                "predicted_cluster_C",
                "predicted_cluster_L",
                "prob_L1",
                "prob_L6",
            },
            "%s held-out predictions" % selection,
        )


def check_gitignore() -> None:
    if not (ROOT / ".git").exists():
        return
    for relative_path in [
        "results/step13_hlca_multiclass_enet/multiclass_enet_within_0p5pp_sparse_heldout_predictions.tsv",
        "results/step13_hlca_multiclass_enet/figures/fig_hlca_enet_multinomial_beta2_contribution_panelB_shortnames_notitle.png",
    ]:
        result = subprocess.run(["git", "check-ignore", "--quiet", relative_path], cwd=ROOT, check=False)
        if result.returncode != 0:
            raise SystemExit("%s is not ignored by Git" % relative_path)


def check_exact_manifest() -> None:
    manifest = read_json(EXPECTED_OUTPUTS)
    for collection in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in manifest[collection].items():
            path = ROOT / relative_path
            require_file(path)
            require_equal(path.stat().st_size, facts["bytes"], "%s bytes" % relative_path)
            require_equal(sha256_file(path), facts["sha256"], "%s sha256" % relative_path)
            if "rows_including_header" in facts:
                require_equal(line_count(path), facts["rows_including_header"], "%s line count" % relative_path)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument(
        "--source-tree-only",
        action="store_true",
        help="Check README/script contract text without requiring generated result tables.",
    )
    parser.add_argument(
        "--check-generated",
        action="store_true",
        help="Also require ignored held-out prediction TSVs generated by a full Step13 run.",
    )
    parser.add_argument(
        "--check-exact-manifest",
        action="store_true",
        help="Check the historical expected_outputs.json bytes and sha256 values.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    check_source_tree()
    if not args.source_tree_only:
        check_upstream_handoff()
        check_output_schemas_and_invariants()
        check_gitignore()
    if args.check_generated:
        check_generated_predictions()
    if args.check_exact_manifest:
        check_exact_manifest()
    print("Step13 HLCA multiclass elastic-net contract OK")


if __name__ == "__main__":
    main()
