from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP13_RESULTS = ROOT / "results" / "step13_hlca_multiclass_enet"
EXPECTED_OUTPUTS = STEP13_RESULTS / "expected_outputs.json"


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


def test_step13_expected_files_match_manifest() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for collection in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[collection].items():
            path = ROOT / relative_path
            assert path.exists(), f"Missing {relative_path}"
            assert path.stat().st_size == facts["bytes"]
            assert sha256_file(path) == facts["sha256"]
            if "rows_including_header" in facts:
                assert line_count(path) == facts["rows_including_header"]


def test_step13_model_invariants() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    invariants = expected["model_invariants"]
    summary = json.loads((STEP13_RESULTS / "multiclass_enet_run_summary.json").read_text())

    for key in [
        "feature_key",
        "label_col",
        "excluded_labels",
        "labels_C",
        "labels_L",
        "n_cells_confident",
        "n_cells_train_for_cv",
        "n_cells_heldout_test",
        "n_features",
        "cv_folds",
        "primary_selection",
    ]:
        assert summary[key] == invariants[key]
    assert summary["test_size"] == pytest.approx(invariants["test_size"])
    assert len(summary["c_values"]) == 18
    assert len(summary["c_values"]) * len(summary["l1_ratios"]) == invariants["n_cv_grid_rows"]

    cv_rows = read_tsv(STEP13_RESULTS / "multiclass_enet_cv_grid.tsv")
    assert len(cv_rows) == invariants["n_cv_grid_rows"]


def test_step13_selected_models_match_final_branch() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    invariants = expected["model_invariants"]
    selected = {row["selection"]: row for row in read_tsv(STEP13_RESULTS / "multiclass_enet_selected_models.tsv")}
    heldout = {row["selection"]: row for row in read_tsv(STEP13_RESULTS / "multiclass_enet_heldout_test_metrics.tsv")}

    primary = selected[invariants["primary_selection"]]
    primary_test = heldout[invariants["primary_selection"]]
    assert float(primary["C"]) == pytest.approx(invariants["selected_C"])
    assert float(primary["l1_ratio"]) == pytest.approx(invariants["selected_l1_ratio"])
    assert float(primary_test["test_balanced_accuracy"]) == pytest.approx(
        invariants["selected_test_balanced_accuracy"]
    )
    assert float(primary_test["test_macro_f1"]) == pytest.approx(invariants["selected_test_macro_f1"])
    assert int(primary_test["final_all_fit_n_nonzero_coefficients"]) == invariants[
        "selected_final_all_fit_n_nonzero_coefficients"
    ]

    max_model = heldout["max_balanced_accuracy"]
    assert float(max_model["C"]) == pytest.approx(invariants["max_balanced_accuracy_C"])
    assert float(max_model["l1_ratio"]) == pytest.approx(invariants["max_balanced_accuracy_l1_ratio"])
    assert float(max_model["test_balanced_accuracy"]) == pytest.approx(
        invariants["max_balanced_accuracy_test_balanced_accuracy"]
    )


def test_step13_generated_large_outputs_are_ignored() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    assert expected["upload_policy"]["track_heldout_predictions"] is False
    assert expected["upload_policy"]["track_rendered_figures"] is False
    if (ROOT / ".git").exists():
        for relative_path in expected["gitignored_paths_to_verify"]:
            result = subprocess.run(["git", "check-ignore", "--quiet", relative_path], cwd=ROOT, check=False)
            assert result.returncode == 0, f"{relative_path} is not ignored by Git"


def test_step13_manifest_excludes_later_step_support_as_analysis_inputs() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for relative_path in expected["tracked_inputs"]:
        assert not relative_path.startswith("results/step15_"), relative_path


def test_step13_scripts_compile() -> None:
    scripts = [
        "pipeline/step13_hlca_multiclass_enet/scripts/run_hlca_multiclass_enet_lr.py",
        "pipeline/step13_hlca_multiclass_enet/scripts/make_hlca_enet_multinomial_panelAB_shortnames.py",
        "pipeline/step13_hlca_multiclass_enet/scripts/check_step13_hlca_multiclass_enet.py",
        "pipeline/step13_hlca_multiclass_enet/scripts/export_figure6_hlca_enet_weights.py",
    ]
    result = subprocess.run([sys.executable, "-m", "py_compile", *scripts], cwd=ROOT, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_step13_checker_passes_source_tree_and_generated_contract() -> None:
    result = subprocess.run(
        ["bash", "pipeline/step13_hlca_multiclass_enet/run_step13_check.sh"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout
    assert "Step13 HLCA multiclass elastic-net contract OK" in result.stdout


def test_step13_public_text_outputs_do_not_contain_stale_paths_or_artifacts() -> None:
    forbidden = ["/Users/", "/data/", "GeneSPARbiowulf", "redopipeline", "seed077", "BioBasis"]
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    paths = set(expected["tracked_inputs"]) | set(expected["tracked_outputs"]) | {
        "results/step13_hlca_multiclass_enet/expected_outputs.json"
    }
    for relative_path in paths:
        path = ROOT / relative_path
        if path.name == "check_step13_hlca_multiclass_enet.py":
            continue
        if path.suffix in {".json", ".tsv", ".txt", ".md", ".sh", ".py"}:
            text = path.read_text(errors="replace").replace("figure_plotting/data/", "figure_plotting_DATA/")
            assert not any(token in text for token in forbidden), path
