from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP10 = ROOT / "pipeline" / "step10_cardiomyocyte_outliers"
STEP10_RESULTS = ROOT / "results" / "step10_cardiomyocyte_outliers"
MAHALANOBIS_DIR = STEP10_RESULTS / "global_ledoitwolf_mahalanobis_drop_zero_core"
ROW_ITERPR_DIR = MAHALANOBIS_DIR / "global_top1pct_row_iterpr_zprime"
ELASTICNET_DIR = STEP10_RESULTS / "outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core"


SOURCE_TEXT_FILES = [
    STEP10 / "README.md",
    STEP10 / "run_step10_cardiomyocyte_outliers.sh",
    STEP10 / "run_step10_mahalanobis.sh",
    STEP10 / "run_step10_outlier_elasticnet.sh",
    STEP10 / "plot_step10_cardiomyocyte_outliers.sh",
    STEP10 / "scripts" / "compute_cardiomyocyte_mahalanobis.py",
    STEP10 / "scripts" / "sweep_outlier_elasticnet.py",
    STEP10 / "scripts" / "plot_cardiomyocyte_outlier_summary.py",
]


GENERATED_OUTPUT_SENTINELS = [
    MAHALANOBIS_DIR / "run_metadata.json",
    MAHALANOBIS_DIR / "global_mahalanobis_ranked.tsv",
    MAHALANOBIS_DIR / "global_top1pct_cells.tsv",
    MAHALANOBIS_DIR / "global_top1pct_label_enrichment.tsv",
    ROW_ITERPR_DIR / "run_metadata.json",
    ELASTICNET_DIR / "run_metadata.json",
    ELASTICNET_DIR / "enet_saga_selected_model_summary.tsv",
    ELASTICNET_DIR / "enet_saga_selected_final_coefficients.tsv",
]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def require_generated_outputs() -> None:
    missing = [str(path.relative_to(ROOT)) for path in GENERATED_OUTPUT_SENTINELS if not path.exists()]
    if missing:
        pytest.skip("Step10 generated outputs are absent in this checkout: %s" % ", ".join(missing))


def normalize(text: str) -> str:
    return " ".join(text.split())


def assert_contains(path: Path, snippets: list[str]) -> None:
    text = path.read_text(errors="replace")
    normalized_text = normalize(text)
    for snippet in snippets:
        assert normalize(snippet) in normalized_text, f"Missing {snippet!r} in {path.relative_to(ROOT)}"


def test_step10_source_contract_is_documented_without_committed_results() -> None:
    assert_contains(
        STEP10 / "README.md",
        [
            "Step10 reads the standardized `X_leiden` array",
            "C25 is a Step10 downstream-analysis decision, not a Step09 projection decision",
            "96 elastic-net hyperparameter settings and 480 cross-validation model fits",
            "generated outputs, not required source files for a fresh GitHub checkout",
            "It does not read `results/step10_cardiomyocyte_outliers/expected_outputs.json`",
        ],
    )
    readme = (STEP10 / "README.md").read_text(errors="replace")
    assert "Tracked Step08" not in readme
    assert "Tracked Step09" not in readme

    assert_contains(
        STEP10 / "scripts" / "compute_cardiomyocyte_mahalanobis.py",
        [
            "Step10 reads its standardized `X_leiden` array",
            "this script does not read the H5AD expression matrix",
            "Disease and other metadata labels are used only after the outlier labels are fixed",
        ],
    )
    assert_contains(
        STEP10 / "scripts" / "sweep_outlier_elasticnet.py",
        [
            "The response variable is `global_top_0p01`",
            "96 hyperparameter settings and 480 fits",
            "Disease, SubCluster, and other metadata labels are not used as model predictors",
            "Selection rule",
        ],
    )
    assert_contains(
        STEP10 / "scripts" / "plot_cardiomyocyte_outlier_summary.py",
        [
            "This is a display helper, not a statistical-analysis step",
            "The script does not recompute MESIC projections",
        ],
    )


def test_step10_checker_source_tree_only_passes_without_results() -> None:
    result = subprocess.run(
        [
            sys.executable,
            "pipeline/step10_cardiomyocyte_outliers/scripts/check_step10_cardiomyocyte_outliers.py",
            "--source-tree-only",
        ],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout


def test_step10_generated_ranked_ledger_is_ignored() -> None:
    ranked = "results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_mahalanobis_ranked.tsv"
    if (ROOT / ".git").exists():
        result = subprocess.run(["git", "check-ignore", "--quiet", ranked], cwd=ROOT, check=False)
        assert result.returncode == 0, f"{ranked} is not ignored by Git"


def test_step10_mahalanobis_invariants_when_generated_outputs_exist() -> None:
    require_generated_outputs()
    meta = json.loads((MAHALANOBIS_DIR / "run_metadata.json").read_text())
    assert meta["n_cells"] == 15846
    assert meta["n_dim_full"] == 50
    assert meta["n_dim_used"] == 49
    assert meta["drop_components_1based"] == [25]
    assert meta["top_n"] == 159
    assert meta["covariance_method"] == "LedoitWolf"
    assert abs(meta["ledoitwolf_shrinkage"] - 0.0005331134902989796) < 1e-12

    ranked = read_tsv(MAHALANOBIS_DIR / "global_mahalanobis_ranked.tsv")
    assert len(ranked) == 15846
    assert ranked[0]["cell_id"] == "TGATCTTGTTATCTTC-1-44"
    assert ranked[0]["global_mahalanobis_rank"] == "1"

    top_rows = read_tsv(MAHALANOBIS_DIR / "global_top1pct_cells.tsv")
    assert len(top_rows) == 159

    enrich = read_tsv(MAHALANOBIS_DIR / "global_top1pct_label_enrichment.tsv")
    hcm = next(row for row in enrich if row["label_type"] == "disease" and row["label"] == "HCM")
    cmx1 = next(row for row in enrich if row["label_type"] == "SubCluster" and row["label"] == "CM-X1")
    assert int(hcm["top_label_n"]) == 104
    assert int(cmx1["top_label_n"]) == 117


def test_step10_elasticnet_invariants_when_generated_outputs_exist() -> None:
    require_generated_outputs()
    meta = json.loads((ELASTICNET_DIR / "run_metadata.json").read_text())
    assert meta["n_cells"] == 15846
    assert meta["n_features"] == 49
    assert meta["n_positive_top1_outliers"] == 159
    assert meta["dropped_components_1based"] == [25]
    assert meta["selected_config_id"] == 65
    assert meta["selected_C"] == 0.075
    assert meta["selected_l1_ratio"] == 0.9

    fold_metrics = read_tsv(ELASTICNET_DIR / "enet_saga_cv_fold_metrics.tsv")
    sweep = read_tsv(ELASTICNET_DIR / "enet_saga_cv_sweep_summary.tsv")
    cv_coefficients = read_tsv(ELASTICNET_DIR / "enet_saga_cv_coefficients_long.tsv")
    assert len(fold_metrics) == 480
    assert len(sweep) == 96
    assert len(cv_coefficients) == 23520

    selected = read_tsv(ELASTICNET_DIR / "enet_saga_selected_model_summary.tsv")[0]
    assert int(selected["config_id"]) == 65
    assert float(selected["C"]) == 0.075
    assert float(selected["l1_ratio"]) == 0.9
    assert selected["all_folds_converged"] == "True"
    assert abs(float(selected["mean_val_roc_auc"]) - 0.9467160874953432) < 1e-12
    assert abs(float(selected["mean_val_average_precision"]) - 0.4453957647903918) < 1e-12
    assert int(selected["final_n_nonzero_abs_gt_1e_8"]) == 30

    coefficients = read_tsv(ELASTICNET_DIR / "enet_saga_selected_final_coefficients.tsv")
    assert len(coefficients) == 49
    assert int(coefficients[0]["component_1based"]) == 11


def test_step10_public_source_text_has_no_old_local_or_method_names() -> None:
    forbidden = [
        "/Users/",
        "GeneSPARbiowulf",
        "redopipeline",
        "seed077",
        "drop C36",
        "DROPPED_COMPONENT_1BASED = 36",
        "DROSS",
    ]
    for path in SOURCE_TEXT_FILES:
        text = path.read_text(errors="replace")
        assert not any(token in text for token in forbidden), path.relative_to(ROOT)
