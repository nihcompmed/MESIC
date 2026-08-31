from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STEP10_RESULTS = ROOT / "results" / "step10_cardiomyocyte_outliers"
EXPECTED_OUTPUTS = STEP10_RESULTS / "expected_outputs.json"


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


def test_step10_expected_files_match_manifest() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for collection in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[collection].items():
            path = ROOT / relative_path
            assert path.exists(), f"Missing {relative_path}"
            assert path.stat().st_size == facts["bytes"]
            assert sha256_file(path) == facts["sha256"]
            if "rows_including_header" in facts:
                assert line_count(path) == facts["rows_including_header"]


def test_step10_mahalanobis_invariants() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    meta = json.loads((STEP10_RESULTS / "global_ledoitwolf_mahalanobis_drop_zero_core/run_metadata.json").read_text())
    invariants = expected["mahalanobis_invariants"]
    assert meta["n_cells"] == 15846
    assert meta["n_dim_full"] == 50
    assert meta["n_dim_used"] == 49
    assert meta["drop_components_1based"] == [25]
    assert meta["top_n"] == 159
    assert meta["covariance_method"] == "LedoitWolf"
    assert abs(meta["ledoitwolf_shrinkage"] - invariants["ledoitwolf_shrinkage"]) < 1e-12

    top_rows = read_tsv(STEP10_RESULTS / "global_ledoitwolf_mahalanobis_drop_zero_core/global_top1pct_cells.tsv")
    assert len(top_rows) == 159
    assert top_rows[0]["cell_id"] == expected["top1_first_cell_id"]
    assert top_rows[0]["global_mahalanobis_rank"] == "1"

    enrich = read_tsv(STEP10_RESULTS / "global_ledoitwolf_mahalanobis_drop_zero_core/global_top1pct_label_enrichment.tsv")
    hcm = next(row for row in enrich if row["label_type"] == "disease" and row["label"] == "HCM")
    cmx1 = next(row for row in enrich if row["label_type"] == "SubCluster" and row["label"] == "CM-X1")
    assert int(hcm["top_label_n"]) == 104
    assert int(cmx1["top_label_n"]) == 117


def test_step10_elasticnet_invariants() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    selected = read_tsv(
        STEP10_RESULTS
        / "outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_selected_model_summary.tsv"
    )[0]
    invariants = expected["elasticnet_invariants"]
    assert int(selected["config_id"]) == 65
    assert float(selected["C"]) == 0.075
    assert float(selected["l1_ratio"]) == 0.9
    assert selected["all_folds_converged"] == "True"
    assert abs(float(selected["mean_val_roc_auc"]) - invariants["mean_val_roc_auc"]) < 1e-12
    assert abs(float(selected["mean_val_average_precision"]) - invariants["mean_val_average_precision"]) < 1e-12
    assert int(selected["final_n_nonzero_abs_gt_1e_8"]) == 30

    coefficients = read_tsv(
        STEP10_RESULTS
        / "outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_selected_final_coefficients.tsv"
    )
    assert len(coefficients) == 49
    assert int(coefficients[0]["component_1based"]) == expected["top_coefficient_component_1based"] == 11


def test_step10_generated_ranked_ledger_is_ignored() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    assert expected["upload_policy"]["track_all_cell_ranked_ledger"] is False
    ranked = "results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_mahalanobis_ranked.tsv"
    assert ranked in expected["generated_outputs_not_tracked"]
    if (ROOT / ".git").exists():
        result = subprocess.run(["git", "check-ignore", "--quiet", ranked], cwd=ROOT, check=False)
        assert result.returncode == 0, f"{ranked} is not ignored by Git"


def test_step10_checker_passes_for_tracked_bundle() -> None:
    result = subprocess.run(
        [
            sys.executable,
            "pipeline/step10_cardiomyocyte_outliers/scripts/check_step10_cardiomyocyte_outliers.py",
        ],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout


def test_step10_public_text_outputs_do_not_contain_local_paths_or_old_artifacts() -> None:
    forbidden = [
        "/Users/",
        "/data/",
        "GeneSPARbiowulf",
        "redopipeline",
        "seed077",
        "drop C36",
        "DROPPED_COMPONENT_1BASED = 36",
    ]
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    paths = set(expected["tracked_inputs"]) | set(expected["tracked_outputs"]) | {
        "results/step10_cardiomyocyte_outliers/expected_outputs.json"
    }
    paths.discard("pipeline/step10_cardiomyocyte_outliers/scripts/check_step10_cardiomyocyte_outliers.py")
    for relative_path in paths:
        path = ROOT / relative_path
        if path.suffix in {".json", ".tsv", ".txt", ".md", ".sh", ".py"}:
            text = path.read_text(errors="replace")
            assert not any(token in text for token in forbidden), path
