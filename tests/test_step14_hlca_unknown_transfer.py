from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP14_RESULTS = ROOT / "results" / "step14_hlca_unknown_transfer"
EXPECTED_OUTPUTS = STEP14_RESULTS / "expected_outputs.json"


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


def summary_metric_map(path: Path) -> dict[str, float]:
    return {row["metric"]: float(row["value"]) for row in read_tsv(path)}


def test_step14_expected_files_match_manifest() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for collection in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[collection].items():
            path = ROOT / relative_path
            assert path.exists(), f"Missing {relative_path}"
            assert path.stat().st_size == facts["bytes"]
            assert sha256_file(path) == facts["sha256"]
            if "rows_including_header" in facts:
                assert line_count(path) == facts["rows_including_header"]


def test_step14_projection_and_transfer_invariants() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    invariants = expected["transfer_invariants"]
    run_summary = json.loads((STEP14_RESULTS / "run_summary.json").read_text())
    projection = run_summary["projection"]

    for key in [
        "n_query_cells",
        "n_features",
        "n_reference_cells",
        "n_reference_features",
        "n_reference_matched_genes",
        "n_hlca_matched_genes",
        "dropped_component_1based",
    ]:
        assert projection[key] == invariants[key]

    blob_summary = json.loads(
        (STEP14_RESULTS / "newP_corefiltered_blob_k50_u0p2_hlca_euclidean/newP_corefiltered_z49_newP_blob_summary.json").read_text()
    )
    scanvi_summary = json.loads(
        (STEP14_RESULTS / "scanvi_ann_level_2_k50_u0p2_hlca_euclidean/scanvi_ann_level_2_summary.json").read_text()
    )
    assert blob_summary["k"] == scanvi_summary["k"] == invariants["n_neighbors"]
    assert blob_summary["metric"] == scanvi_summary["metric"] == invariants["metric"]
    assert blob_summary["uncertainty_threshold"] == pytest.approx(invariants["uncertainty_threshold"])
    assert scanvi_summary["uncertainty_threshold"] == pytest.approx(invariants["uncertainty_threshold"])
    assert blob_summary["n_features"] == 49
    assert scanvi_summary["n_features"] == 30


def test_step14_comparison_counts_match_final_summary() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    invariants = expected["transfer_invariants"]
    metrics = summary_metric_map(
        STEP14_RESULTS
        / "comparison_newP_blob_vs_scanvi_annlevel2/annlevel2_unknown_x_scanvi_annlevel2_vs_newP_blob_transfer_summary.tsv"
    )
    for key in [
        "n_query_cells",
        "z_blob_confident_six",
        "z_blob_confident_six_fraction",
        "z_blob_confident_any_including_uncertain",
        "z_blob_confident_uncertain",
        "x_annlevel2_confident",
        "x_annlevel2_confident_fraction",
        "both_x_annlevel2_and_z_six_blob_confident",
        "z_six_blob_confident_x_annlevel2_not",
        "x_annlevel2_confident_z_six_blob_not",
        "neither_x_annlevel2_nor_z_six_blob_confident",
    ]:
        metric_key = "n_cells" if key == "n_query_cells" else key
        assert metrics[metric_key] == pytest.approx(invariants[key])

    category_rows = {
        row["six_blob_vs_x_category"]: int(row["n"])
        for row in read_tsv(
            STEP14_RESULTS
            / "comparison_newP_blob_vs_scanvi_annlevel2/six_blob_vs_scanvi_annlevel2_confidence_category_counts.tsv"
        )
    }
    assert category_rows["both_x_annlevel2_and_z_six_blob_confident"] == 9646
    assert category_rows["z_six_blob_confident_x_annlevel2_not"] == 18468
    assert category_rows["x_annlevel2_confident_z_six_blob_not"] == 9398
    assert category_rows["neither_x_annlevel2_nor_z_six_blob_confident"] == 15819


def test_step14_generated_large_outputs_are_ignored() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    assert expected["upload_policy"]["track_query_or_reference_caches"] is False
    assert expected["upload_policy"]["track_per_cell_assignments"] is False
    assert expected["upload_policy"]["track_joined_comparison_ledgers"] is False
    if (ROOT / ".git").exists():
        for relative_path in expected["gitignored_paths_to_verify"]:
            result = subprocess.run(["git", "check-ignore", "--quiet", relative_path], cwd=ROOT, check=False)
            assert result.returncode == 0, f"{relative_path} is not ignored by Git"


def test_step14_scripts_compile() -> None:
    scripts = sorted(str(path.relative_to(ROOT)) for path in (ROOT / "pipeline/step14_hlca_unknown_transfer/scripts").glob("*.py"))
    result = subprocess.run([sys.executable, "-m", "py_compile", *scripts], cwd=ROOT, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_step14_public_text_outputs_do_not_contain_stale_paths_or_artifacts() -> None:
    forbidden = ["/Users/", "/data/", "GeneSPARbiowulf", "redopipeline", "seed077", "BioBasis"]
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    paths = set(expected["tracked_inputs"]) | set(expected["tracked_outputs"]) | {
        "external_artifacts/README.md",
        "results/step14_hlca_unknown_transfer/expected_outputs.json",
    }
    for relative_path in paths:
        path = ROOT / relative_path
        if path.suffix in {".json", ".tsv", ".txt", ".md", ".sh", ".py"}:
            text = path.read_text(errors="replace")
            assert not any(token in text for token in forbidden), path
