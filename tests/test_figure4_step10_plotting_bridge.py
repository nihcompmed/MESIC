from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "figure_plotting" / "scripts" / "figure4_hcm_outliers_hcm_subset_components_from_step10.py"
README = ROOT / "figure_plotting" / "README.md"
NOTEBOOK_TSV = ROOT / "figure_plotting" / "data" / "figure4_hcm_outliers_hcm_subset_components.tsv"
STEP10_RESULTS = ROOT / "results" / "step10_cardiomyocyte_outliers"
STEP10_INPUTS = [
    STEP10_RESULTS / "global_ledoitwolf_mahalanobis_drop_zero_core" / "global_mahalanobis_ranked.tsv",
    STEP10_RESULTS
    / "outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core"
    / "enet_saga_selected_final_coefficients.tsv",
    STEP10_RESULTS
    / "outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core"
    / "enet_saga_selected_model_summary.tsv",
]


def normalize(text: str) -> str:
    return " ".join(text.split())


def assert_contains(path: Path, snippets: list[str]) -> None:
    text = path.read_text(errors="replace")
    normalized_text = normalize(text)
    for snippet in snippets:
        assert normalize(snippet) in normalized_text, f"Missing {snippet!r} in {path.relative_to(ROOT)}"


def skip_if_missing(paths: list[Path], reason: str) -> None:
    missing = [str(path.relative_to(ROOT)) for path in paths if not path.exists()]
    if missing:
        pytest.skip("%s: %s" % (reason, ", ".join(missing)))


def test_figure4_step10_bridge_contract_is_documented() -> None:
    assert_contains(
        SCRIPT,
        [
            "Render Figure 4 from Step10 outputs using the notebook Figure 4 layout",
            "This script derives the same plotting table from generated Step10 outputs",
            "It does not read `figure_plotting/data/figure4_hcm_outliers_hcm_subset_components.tsv` as input",
            "The derived TSV has the same schema as the notebook's prepared input table",
            "refresh the exact notebook input file from Step10 outputs",
        ],
    )
    script_text = SCRIPT.read_text(errors="replace")
    assert "global_mahalanobis_ranked.tsv" in script_text
    assert "enet_saga_selected_final_coefficients.tsv" in script_text
    assert "enet_saga_selected_model_summary.tsv" in script_text
    assert "DATA_PATH =" not in script_text
    assert "OUTPUT_PNG" not in script_text
    assert "OUTPUT_TIFF" not in script_text

    assert_contains(
        README,
        [
            "Step10-connected Python bridge",
            "This script derives the same plotting table used by the notebook directly from Step10 outputs",
            "saves the raster figure as JPG",
            "--plotting-data-out figure_plotting/data/figure4_hcm_outliers_hcm_subset_components.tsv",
            "Notebook-only plotting path",
        ],
    )


def test_figure4_step10_bridge_compiles() -> None:
    result = subprocess.run([sys.executable, "-m", "py_compile", str(SCRIPT)], cwd=ROOT, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_figure4_step10_bridge_renders_jpg_and_rebuilds_notebook_tsv(tmp_path: Path) -> None:
    skip_if_missing([*STEP10_INPUTS, NOTEBOOK_TSV], "Step10 outputs or notebook input TSV are absent")
    outdir = tmp_path / "figures"
    plotting_data_out = tmp_path / "figure4_hcm_outliers_hcm_subset_components.tsv"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--outdir",
            str(outdir),
            "--plotting-data-out",
            str(plotting_data_out),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout

    output_jpg = outdir / "Figure_4.jpg"
    alias_jpg = outdir / "fig_hcm_outliers_hcm_subset_components.jpg"
    for path in [output_jpg, alias_jpg]:
        assert path.exists()
        with Image.open(path) as image:
            assert image.format == "JPEG"
            assert image.mode == "RGB"
            assert image.size == (2124, 900)
            assert image.info.get("dpi") == (300, 300)

    assert plotting_data_out.read_bytes() == NOTEBOOK_TSV.read_bytes()

    plot_data = pd.read_csv(plotting_data_out, sep="\t")
    panel_a = plot_data[plot_data["record_type"].eq("disease_composition")]
    panel_b = plot_data[plot_data["record_type"].eq("component_contribution")].sort_values("component_rank")
    assert plot_data.shape == (12, 34)
    assert list(panel_b["component_1based"].astype(int)) == [11, 30, 12, 8, 36]

    top_hcm = panel_a[
        panel_a["group_key"].eq("top_1pct_outliers") & panel_a["disease"].eq("HCM")
    ].iloc[0]
    assert int(top_hcm["disease_n"]) == 104
    assert abs(float(top_hcm["percent"]) - 65.40880503144655) < 1e-12
    assert set(panel_b["selected_C"].astype(float)) == {0.075}
    assert set(panel_b["selected_l1_ratio"].astype(float)) == {0.9}
