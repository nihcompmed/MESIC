from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

from PIL import Image
import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP04_RESULTS = ROOT / "results" / "step04_rosspca_sweep"
MAKE_MANIFEST_SCRIPT = (
    ROOT / "pipeline" / "step04_rosspca_sweep" / "scripts" / "make_run_manifest.py"
)
PLOT_SCRIPT = (
    ROOT
    / "pipeline"
    / "step04_rosspca_sweep"
    / "scripts"
    / "plot_k50_lambda_sweep_energy_size.py"
)
MANIFEST = STEP04_RESULTS / "manifest" / "rosspca_run_manifest.tsv"
SUMMARY_DIR = STEP04_RESULTS / "summary"
SELECTION_POINTS = SUMMARY_DIR / "combined_model_selection_points.tsv"
FIGURE = STEP04_RESULTS / "figures" / "Figure_S1.jpg"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_step04_manifest_script_defines_expected_run_grid(tmp_path: Path) -> None:
    subprocess.run(
        [sys.executable, str(MAKE_MANIFEST_SCRIPT), "--outbase", str(tmp_path)],
        cwd=ROOT,
        check=True,
    )
    rows = read_tsv(tmp_path / "manifest" / "rosspca_run_manifest.tsv")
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


def test_step04_summary_row_counts_and_selected_fit() -> None:
    required = [
        SUMMARY_DIR / "rosspca_sweep_metrics.tsv",
        SUMMARY_DIR / "rosspca_sweep_component_metrics.tsv",
        SUMMARY_DIR / "rosspca_sweep_group_summary.tsv",
        SUMMARY_DIR / "pca_baseline_metrics.tsv",
        SELECTION_POINTS,
        SUMMARY_DIR / "collect_metadata.json",
    ]
    if not all(path.exists() for path in required):
        pytest.skip("generated Step04 summary outputs are absent; run Step04 first")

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


def test_step04_publication_plot_script_writes_rgb_300dpi_outputs(tmp_path: Path) -> None:
    if not SELECTION_POINTS.exists():
        pytest.skip("Step04 model-selection table is absent; run Step04 first")

    output_dir = tmp_path / "figures"
    result = subprocess.run(
        [
            sys.executable,
            str(PLOT_SCRIPT),
            "--output-dir",
            str(output_dir),
            "--formats",
            "jpg,tif,pdf",
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "Selected marker: k50_ls1_seed021_random_normalized" in result.stdout

    for name in [
        "Figure_S1.jpg",
        "Figure_S1.tif",
    ]:
        image = Image.open(output_dir / name)
        assert image.mode == "RGB"
        assert 2100 <= image.size[0] <= 2130
        assert 1360 <= image.size[1] <= 1380
        assert abs(image.info["dpi"][0] - 300) < 1
        assert abs(image.info["dpi"][1] - 300) < 1

    pdf_path = output_dir / "Figure_S1.pdf"
    assert pdf_path.exists()
    assert pdf_path.stat().st_size > 10_000


def test_step04_generated_results_do_not_contain_old_absolute_paths() -> None:
    forbidden = ["/data/", "/Users/", "redopipeline", "GeneSPARbiowulf"]
    paths = [
        path
        for path in [
            MANIFEST,
            *sorted(SUMMARY_DIR.glob("*.json")),
            *sorted(SUMMARY_DIR.glob("*.tsv")),
        ]
        if path.exists()
    ]
    if not paths:
        pytest.skip("generated Step04 text outputs are absent; run Step04 first")

    for path in paths:
        text = path.read_text(errors="replace")
        assert not any(token in text for token in forbidden), path
