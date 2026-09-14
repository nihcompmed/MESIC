#!/usr/bin/env python3
"""Validate the Step10 cardiomyocyte outlier reproducibility contract.

The default mode checks both the source-tree documentation and the generated
Step10 output tables produced by the local scripts. Use `--source-tree-only` on
a fresh checkout before Step10 has been run; that mode checks README/script
consistency without requiring any files under `results/`.

This checker intentionally does not read
`results/step10_cardiomyocyte_outliers/expected_outputs.json`. That file is a
legacy manifest from an earlier policy where compact outputs were committed.
The reviewer-facing contract is the Step10 README, the script docstrings, the
upstream generated inputs from Steps08/09, and the generated outputs that Step10
writes when run.
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[3]
STEP_DIR = ROOT / "pipeline" / "step10_cardiomyocyte_outliers"
RESULTS = ROOT / "results" / "step10_cardiomyocyte_outliers"
MAHALANOBIS_DIR = RESULTS / "global_ledoitwolf_mahalanobis_drop_zero_core"
ROW_ITERPR_DIR = MAHALANOBIS_DIR / "global_top1pct_row_iterpr_zprime"
ELASTICNET_DIR = RESULTS / "outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core"
FIGURE_DIR = RESULTS / "figures"


SOURCE_TEXT_FILES = [
    STEP_DIR / "README.md",
    STEP_DIR / "run_step10_cardiomyocyte_outliers.sh",
    STEP_DIR / "run_step10_mahalanobis.sh",
    STEP_DIR / "run_step10_outlier_elasticnet.sh",
    STEP_DIR / "plot_step10_cardiomyocyte_outliers.sh",
    STEP_DIR / "scripts" / "compute_cardiomyocyte_mahalanobis.py",
    STEP_DIR / "scripts" / "sweep_outlier_elasticnet.py",
    STEP_DIR / "scripts" / "plot_cardiomyocyte_outlier_summary.py",
]

MAHALANOBIS_OUTPUTS = [
    RESULTS / "component_core_gene_heart_overlap.tsv",
    MAHALANOBIS_DIR / "global_mahalanobis_ranked.tsv",
    MAHALANOBIS_DIR / "global_top1pct_cells.tsv",
    MAHALANOBIS_DIR / "global_top1pct_label_enrichment.tsv",
    MAHALANOBIS_DIR / "global_mahalanobis_summary.tsv",
    MAHALANOBIS_DIR / "run_metadata.json",
    ROW_ITERPR_DIR / "seed021_drop_zero_core_global_top1pct_row_iterpr_cells.tsv",
    ROW_ITERPR_DIR / "seed021_drop_zero_core_global_top1pct_row_iterpr_components_long.tsv",
    ROW_ITERPR_DIR / "seed021_drop_zero_core_global_top1pct_all_row_iterpr_component_frequency.tsv",
    ROW_ITERPR_DIR / "seed021_drop_zero_core_global_top1pct_hcm_only_row_iterpr_component_frequency.tsv",
    ROW_ITERPR_DIR / "run_metadata.json",
]

ELASTICNET_OUTPUTS = [
    ELASTICNET_DIR / "enet_saga_cv_fold_metrics.tsv",
    ELASTICNET_DIR / "enet_saga_cv_coefficients_long.tsv",
    ELASTICNET_DIR / "enet_saga_cv_sweep_summary.tsv",
    ELASTICNET_DIR / "enet_saga_cv_selection_candidates.tsv",
    ELASTICNET_DIR / "enet_saga_selected_model_summary.tsv",
    ELASTICNET_DIR / "enet_saga_selected_final_coefficients.tsv",
    ELASTICNET_DIR / "enet_saga_selected_top25_coefficients.tsv",
    ELASTICNET_DIR / "enet_saga_selected_cv_coefficient_summary.tsv",
    ELASTICNET_DIR / "run_metadata.json",
]

FIGURE_OUTPUTS = [
    FIGURE_DIR / "cardiomyocyte_seed021_outlier_enet_summary.png",
    FIGURE_DIR / "cardiomyocyte_seed021_outlier_enet_summary.pdf",
    FIGURE_DIR / "cardiomyocyte_seed021_outlier_enet_summary_figure_audit.tsv",
]


def relative(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text())


def require_file(path: Path, label: str | None = None) -> None:
    if not path.exists():
        raise SystemExit("Missing required file: %s" % (label or relative(path)))
    if path.is_file() and path.stat().st_size == 0:
        raise SystemExit("Empty required file: %s" % (label or relative(path)))


def require_equal(observed: Any, expected: Any, label: str) -> None:
    if observed != expected:
        raise SystemExit("%s: observed %r, expected %r" % (label, observed, expected))


def require_close(observed: float, expected: float, label: str, tolerance: float = 1e-10) -> None:
    if abs(observed - expected) > tolerance:
        raise SystemExit("%s: observed %.17g, expected %.17g" % (label, observed, expected))


def require_text(path: Path, snippets: list[str]) -> None:
    require_file(path)
    text = path.read_text(errors="replace")
    normalized_text = " ".join(text.split())
    for snippet in snippets:
        normalized_snippet = " ".join(snippet.split())
        if snippet not in text and normalized_snippet not in normalized_text:
            raise SystemExit("Missing required text in %s: %r" % (relative(path), snippet))


def check_source_tree() -> None:
    for path in SOURCE_TEXT_FILES:
        require_file(path)

    require_text(
        STEP_DIR / "README.md",
        [
            "Step10 reads the standardized `X_leiden` array",
            "C25 is a Step10 downstream-analysis decision, not a Step09 projection decision",
            "96 elastic-net hyperparameter settings and 480 cross-validation model fits",
            "There is no Slurm, sbatch, or swarm submission for Step10",
            "generated outputs, not required source files for a fresh GitHub checkout",
            "It does not read\n`results/step10_cardiomyocyte_outliers/expected_outputs.json`",
        ],
    )
    require_text(
        STEP_DIR / "scripts" / "compute_cardiomyocyte_mahalanobis.py",
        [
            "The primary input is the Step09 cardiomyocyte projection NPZ",
            "Step10 reads its standardized `X_leiden` array",
            "this script does not read the H5AD expression\nmatrix",
            "Disease and other\nmetadata labels are used only after the outlier labels are fixed",
            "C25, leaving 49 standardized component scores",
        ],
    )
    require_text(
        STEP_DIR / "scripts" / "sweep_outlier_elasticnet.py",
        [
            "The response variable is `global_top_0p01`",
            "For the manuscript run, this\ndrops C25 and leaves 49 predictors",
            "96 hyperparameter settings and 480 fits",
            "Disease, SubCluster, and other metadata labels are not used as\nmodel predictors",
            "Selection rule",
        ],
    )
    require_text(
        STEP_DIR / "scripts" / "plot_cardiomyocyte_outlier_summary.py",
        [
            "This is a display helper, not a statistical-analysis step",
            "The script does not recompute MESIC projections",
            "Component labels\nare shortened only for display",
        ],
    )

    wrappers = {
        "run_step10_cardiomyocyte_outliers.sh": [
            "scripts/compute_cardiomyocyte_mahalanobis.py",
            "scripts/sweep_outlier_elasticnet.py",
        ],
        "run_step10_mahalanobis.sh": ["scripts/compute_cardiomyocyte_mahalanobis.py"],
        "run_step10_outlier_elasticnet.sh": ["scripts/sweep_outlier_elasticnet.py"],
        "plot_step10_cardiomyocyte_outliers.sh": ["scripts/plot_cardiomyocyte_outlier_summary.py"],
    }
    for wrapper, snippets in wrappers.items():
        require_text(STEP_DIR / wrapper, snippets)

    forbidden = [
        "/Users/",
        "GeneSPARbiowulf",
        "redopipeline",
        "seed077",
        "drop C36",
        "DROPPED_COMPONENT_1BASED = 36",
        "Tracked Step08",
        "Tracked Step09",
    ]
    for path in SOURCE_TEXT_FILES:
        text = path.read_text(errors="replace")
        for token in forbidden:
            if token in text:
                raise SystemExit("Forbidden public token %r in %s" % (token, relative(path)))


def check_mahalanobis_outputs() -> None:
    for path in MAHALANOBIS_OUTPUTS:
        require_file(path)

    metadata = read_json(MAHALANOBIS_DIR / "run_metadata.json")
    require_equal(metadata["covariance_method"], "LedoitWolf", "Mahalanobis covariance method")
    require_equal(int(metadata["n_cells"]), 15846, "Mahalanobis n_cells")
    require_equal(int(metadata["n_dim_full"]), 50, "Mahalanobis n_dim_full")
    require_equal(int(metadata["n_dim_used"]), 49, "Mahalanobis n_dim_used")
    require_equal(metadata["drop_components_1based"], [25], "Mahalanobis dropped components")
    require_equal(len(metadata["keep_components_1based"]), 49, "Mahalanobis kept component count")
    require_equal(25 in metadata["keep_components_1based"], False, "Mahalanobis C25 excluded")
    require_equal(float(metadata["top_fraction"]), 0.01, "Mahalanobis top fraction")
    require_equal(int(metadata["top_n"]), 159, "Mahalanobis top_n")
    require_close(
        float(metadata["ledoitwolf_shrinkage"]),
        0.0005331134902989796,
        "Mahalanobis Ledoit-Wolf shrinkage",
    )

    ranked_rows = read_tsv(MAHALANOBIS_DIR / "global_mahalanobis_ranked.tsv")
    require_equal(len(ranked_rows), 15846, "all-cell Mahalanobis ranked rows")
    require_equal(ranked_rows[0]["cell_id"], "TGATCTTGTTATCTTC-1-44", "top-ranked cell ID")
    require_equal(ranked_rows[0]["global_mahalanobis_rank"], "1", "top-ranked cell rank")

    top_rows = read_tsv(MAHALANOBIS_DIR / "global_top1pct_cells.tsv")
    require_equal(len(top_rows), 159, "top-1pct cell rows")
    require_equal(top_rows[0]["cell_id"], "TGATCTTGTTATCTTC-1-44", "top-1pct first cell ID")

    enrich = read_tsv(MAHALANOBIS_DIR / "global_top1pct_label_enrichment.tsv")
    cmx1 = next(row for row in enrich if row["label_type"] == "SubCluster" and row["label"] == "CM-X1")
    hcm = next(row for row in enrich if row["label_type"] == "disease" and row["label"] == "HCM")
    require_equal(int(cmx1["top_label_n"]), 117, "CM-X1 top-1pct count")
    require_equal(int(hcm["top_label_n"]), 104, "HCM top-1pct count")

    row_iterpr_metadata = read_json(ROW_ITERPR_DIR / "run_metadata.json")
    require_equal(int(row_iterpr_metadata["n_top1pct_cells"]), 159, "row-interpretation top cells")
    require_equal(int(row_iterpr_metadata["n_hcm_top1pct_cells"]), 104, "row-interpretation HCM top cells")


def check_elasticnet_outputs() -> None:
    for path in ELASTICNET_OUTPUTS:
        require_file(path)

    metadata = read_json(ELASTICNET_DIR / "run_metadata.json")
    require_equal(int(metadata["n_cells"]), 15846, "elastic-net n_cells")
    require_equal(int(metadata["n_features"]), 49, "elastic-net n_features")
    require_equal(int(metadata["n_positive_top1_outliers"]), 159, "elastic-net positives")
    require_equal(metadata["dropped_components_1based"], [25], "elastic-net dropped components")
    require_equal(metadata["response"], "global_top_0p01 from Step10 Ledoit-Wolf Mahalanobis analysis", "elastic-net response")
    require_equal(int(metadata["selected_config_id"]), 65, "elastic-net selected config")
    require_close(float(metadata["selected_C"]), 0.075, "elastic-net selected C")
    require_close(float(metadata["selected_l1_ratio"]), 0.9, "elastic-net selected l1_ratio")

    fold_metrics = read_tsv(ELASTICNET_DIR / "enet_saga_cv_fold_metrics.tsv")
    sweep_summary = read_tsv(ELASTICNET_DIR / "enet_saga_cv_sweep_summary.tsv")
    candidates = read_tsv(ELASTICNET_DIR / "enet_saga_cv_selection_candidates.tsv")
    cv_coefficients = read_tsv(ELASTICNET_DIR / "enet_saga_cv_coefficients_long.tsv")
    require_equal(len(fold_metrics), 480, "elastic-net fold metric rows")
    require_equal(len(sweep_summary), 96, "elastic-net sweep summary rows")
    require_equal(len(candidates), 41, "elastic-net selected candidate rows")
    require_equal(len(cv_coefficients), 23520, "elastic-net CV coefficient rows")

    selected_rows = read_tsv(ELASTICNET_DIR / "enet_saga_selected_model_summary.tsv")
    require_equal(len(selected_rows), 1, "selected model summary rows")
    selected = selected_rows[0]
    require_equal(int(selected["config_id"]), 65, "selected summary config")
    require_close(float(selected["C"]), 0.075, "selected summary C")
    require_close(float(selected["l1_ratio"]), 0.9, "selected summary l1_ratio")
    require_equal(selected["all_folds_converged"], "True", "selected all folds converged")
    require_close(float(selected["mean_val_roc_auc"]), 0.9467160874953432, "selected mean AUROC")
    require_close(
        float(selected["mean_val_average_precision"]),
        0.4453957647903918,
        "selected mean average precision",
    )
    require_equal(int(selected["final_n_nonzero_abs_gt_1e_8"]), 30, "selected final nonzero coefficients")

    coef_rows = read_tsv(ELASTICNET_DIR / "enet_saga_selected_final_coefficients.tsv")
    require_equal(len(coef_rows), 49, "selected final coefficient rows")
    require_equal(int(coef_rows[0]["component_1based"]), 11, "top absolute coefficient component")
    require_equal(coef_rows[0]["signed_direction_for_outlier"], "lower signed component score increases outlier probability", "top coefficient direction")

    top25 = read_tsv(ELASTICNET_DIR / "enet_saga_selected_top25_coefficients.tsv")
    cv_summary = read_tsv(ELASTICNET_DIR / "enet_saga_selected_cv_coefficient_summary.tsv")
    require_equal(len(top25), 25, "selected top25 coefficient rows")
    require_equal(len(cv_summary), 49, "selected CV coefficient summary rows")


def check_figures() -> None:
    for path in FIGURE_OUTPUTS:
        require_file(path)
    audit_rows = read_tsv(FIGURE_DIR / "cardiomyocyte_seed021_outlier_enet_summary_figure_audit.tsv")
    require_equal(len(audit_rows), 5, "Step10 figure audit rows")


def check_ranked_table_is_ignored() -> None:
    if not (ROOT / ".git").exists():
        return
    relative_ranked = relative(MAHALANOBIS_DIR / "global_mahalanobis_ranked.tsv")
    result = subprocess.run(["git", "check-ignore", "--quiet", relative_ranked], cwd=ROOT, check=False)
    require_equal(result.returncode, 0, "all-cell Mahalanobis ranked table is git-ignored")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source-tree-only",
        action="store_true",
        help="Check Step10 README/docstrings/wrappers without requiring generated result files.",
    )
    parser.add_argument(
        "--check-figures",
        action="store_true",
        help="Also require and validate optional Step10 display figure outputs.",
    )
    parser.add_argument(
        "--check-generated-rank-ledger",
        action="store_true",
        help="Check that the generated all-cell Mahalanobis ranked table is git-ignored.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    check_source_tree()
    if not args.source_tree_only:
        check_mahalanobis_outputs()
        check_elasticnet_outputs()
    if args.check_figures:
        check_figures()
    if args.check_generated_rank_ledger:
        check_ranked_table_is_ignored()
    print("Step10 cardiomyocyte outlier checks passed.")


if __name__ == "__main__":
    main()
