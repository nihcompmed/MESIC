from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STEP04_RESULTS = ROOT / "results" / "step04_rosspca_sweep"
EXPECTED_OUTPUTS = STEP04_RESULTS / "expected_outputs.json"
MANIFEST = STEP04_RESULTS / "manifest" / "rosspca_run_manifest.tsv"
SUMMARY_DIR = STEP04_RESULTS / "summary"
SELECTION_POINTS = SUMMARY_DIR / "combined_model_selection_points.tsv"
FIGURE = STEP04_RESULTS / "figures" / "fig_k50_lambda_sweep_energy_size.png"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_step04_manifest_defines_expected_run_grid() -> None:
    rows = read_tsv(MANIFEST)
    assert len(rows) == 404
    assert {int(row["k"]) for row in rows} == {50}
    assert {row["lambda_score"] for row in rows} == {"0.01", "0.1", "0.5", "1"}

    random_rows = [row for row in rows if row["init"] == "random_normalized"]
    pca_rows = [row for row in rows if row["init"] == "pca"]
    assert len(random_rows) == 400
    assert len(pca_rows) == 4

    for lambda_score in {"0.01", "0.1", "0.5", "1"}:
        seeds = sorted(
            int(row["seed"]) for row in random_rows if row["lambda_score"] == lambda_score
        )
        assert seeds == list(range(1, 101))
    assert {int(row["seed"]) for row in pca_rows} == {2023}


def test_step04_manifest_summary_and_figure_match_expected_outputs() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())

    assert expected["configuration"]["k"] == 50
    assert expected["configuration"]["n_rosspca_fits_total"] == 404
    assert expected["configuration"]["n_ordinary_pca_baseline"] == 1

    for relative_path, facts in expected["tracked_outputs"].items():
        path = ROOT / relative_path
        assert path.exists(), f"Missing tracked Step04 output: {relative_path}"
        assert path.stat().st_size == facts["bytes"]
        assert sha256_file(path) == facts["sha256"]


def test_step04_summary_row_counts_and_selected_fit() -> None:
    metrics = read_tsv(SUMMARY_DIR / "rosspca_sweep_metrics.tsv")
    component_metrics = read_tsv(SUMMARY_DIR / "rosspca_sweep_component_metrics.tsv")
    group_summary = read_tsv(SUMMARY_DIR / "rosspca_sweep_group_summary.tsv")
    pca_metrics = read_tsv(SUMMARY_DIR / "pca_baseline_metrics.tsv")
    selection = read_tsv(SELECTION_POINTS)
    collect_metadata = json.loads((SUMMARY_DIR / "collect_metadata.json").read_text())

    assert len(metrics) == 404
    assert len(component_metrics) == 404 * 50
    assert len(group_summary) == 8
    assert len(pca_metrics) == 1
    assert len(selection) == 405
    assert collect_metadata["n_manifest_runs"] == 404
    assert collect_metadata["n_rosspca_metrics_found"] == 404
    assert collect_metadata["n_rosspca_missing"] == 0
    assert collect_metadata["n_pca_baseline_metrics_found"] == 1

    selected = [
        row for row in selection if row["fit_tag"] == "k50_ls1_seed021_random_normalized"
    ]
    assert len(selected) == 1
    row = selected[0]
    assert row["model_type"] == "rosspca"
    assert row["k"] == "50"
    assert row["lambda_score"] == "1.0"
    assert row["lambda_ortho"] == "0.1"
    assert row["init"] == "random_normalized"
    assert row["seed"] == "21"
    assert row["median_core_size"] == "18.0"
    assert row["median_energy_retained"] == "0.05057649003181808"

    assert FIGURE.exists()
    assert FIGURE.stat().st_size > 100_000


def test_step04_tracked_results_do_not_contain_old_absolute_paths() -> None:
    forbidden = ["/data/", "/Users/", "redopipeline", "GeneSPARbiowulf"]
    for path in [
        MANIFEST,
        *sorted(SUMMARY_DIR.glob("*.json")),
        *sorted(SUMMARY_DIR.glob("*.tsv")),
        EXPECTED_OUTPUTS,
    ]:
        text = path.read_text(errors="replace")
        assert not any(token in text for token in forbidden), path
