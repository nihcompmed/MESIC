from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from pandas.testing import assert_frame_equal


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "pipeline" / "step13_hlca_multiclass_enet" / "scripts" / "export_figure6_hlca_enet_weights.py"
WRAPPER = ROOT / "figure_plotting" / "scripts" / "figure6_hlca_enet_weights_from_step13.py"
README = ROOT / "figure_plotting" / "README.md"
ROOT_README = ROOT / "README.md"
METADATA = ROOT / "figure_plotting" / "data" / "figure6_hlca_enet_top_component_weights_metadata.json"
WEIGHTS = ROOT / "figure_plotting" / "data" / "figure6_hlca_enet_top_component_weights.tsv"
NOTEBOOK_3X2 = ROOT / "figure_plotting" / "notebooks" / "figure6_hlca_enet_component_weights_3x2.ipynb"
STEP13_COEFFICIENTS = (
    ROOT
    / "results"
    / "step13_hlca_multiclass_enet"
    / "multiclass_enet_within_0p5pp_sparse_component_coefficients_long.tsv"
)


def normalize(text: str) -> str:
    return " ".join(text.split())


def assert_contains(path: Path, snippets: list[str]) -> None:
    text = path.read_text(errors="replace")
    normalized_text = normalize(text)
    for snippet in snippets:
        assert normalize(snippet) in normalized_text, f"Missing {snippet!r} in {path.relative_to(ROOT)}"


def assert_notebook_contains(path: Path, snippets: list[str]) -> None:
    notebook = json.loads(path.read_text())
    text = "\n".join("".join(cell.get("source", [])) for cell in notebook["cells"])
    normalized_text = normalize(text)
    for snippet in snippets:
        assert normalize(snippet) in normalized_text, f"Missing {snippet!r} in {path.relative_to(ROOT)}"


def skip_if_missing(paths: list[Path], reason: str) -> None:
    missing = [str(path.relative_to(ROOT)) for path in paths if not path.exists()]
    if missing:
        pytest.skip("%s: %s" % (reason, ", ".join(missing)))


def test_figure6_step13_bridge_contract_is_documented() -> None:
    assert_contains(
        SCRIPT,
        [
            "executable bridge between the Step13 multinomial",
            "The short labels in this script are display abbreviations",
            "squares each ``raw_coefficient``",
            "keeps the top five rows",
            "100 * raw_coefficient^2 / sum(raw_coefficient^2)",
            "This script lives under Step13",
            "This script does not read Step15 manuscript-support files",
        ],
    )
    assert_contains(
        WRAPPER,
        [
            "Compatibility wrapper for the Step13 Figure 6 export bridge.",
            "export_figure6_hlca_enet_weights.py",
        ],
    )
    assert_contains(
        README,
        [
            "Step13-connected bridge",
            "python pipeline/step13_hlca_multiclass_enet/scripts/export_figure6_hlca_enet_weights.py",
            "writes the five displayed component-weight rows per L1-L6",
            "normalizes squared coefficients to percentages within",
            "keeps the top five components per cluster",
            "100 * raw_coefficient^2 / sum(raw_coefficient^2)",
            "does not read Step15 manuscript-support files",
            "Short labels are display abbreviations only",
            "--strict-existing",
            "compatibility wrapper around the Step13-owned bridge",
        ],
    )
    assert_contains(
        ROOT_README,
        [
            "python pipeline/step13_hlca_multiclass_enet/scripts/export_figure6_hlca_enet_weights.py",
            "figure_plotting/notebooks/figure6_hlca_enet_component_weights_3x2.ipynb",
        ],
    )
    assert_notebook_contains(
        NOTEBOOK_3X2,
        [
            'DATA_TSV = ROOT / "figure_plotting" / "data" / "figure6_hlca_enet_top_component_weights.tsv"',
            'required = {"cluster_L", "rank", "plot_label", "relative_weight_percent"}',
            'OUTPUT_PNG = ROOT / "figure" / "Figure_6.png"',
            'fig = plt.figure(figsize=(7.08, 8.90)',
            'fontsize=10.9',
            'values = sub["relative_weight_percent"].astype(float).to_numpy()',
        ],
    )
    metadata = json.loads(METADATA.read_text())
    assert metadata["notebook"] == "figure_plotting/notebooks/figure6_hlca_enet_component_weights_3x2.ipynb"
    assert (
        metadata["step13_bridge_script"]
        == "pipeline/step13_hlca_multiclass_enet/scripts/export_figure6_hlca_enet_weights.py"
    )
    assert metadata["figure_plotting_bridge_wrapper"] == "figure_plotting/scripts/figure6_hlca_enet_weights_from_step13.py"
    assert metadata["source_inputs"] == [
        "results/step13_hlca_multiclass_enet/multiclass_enet_within_0p5pp_sparse_component_coefficients_long.tsv"
    ]
    assert "Step13 bridge script writes this table" in metadata["notes"]
    assert "Step15" in metadata["notes"] and "does not read Step15" in metadata["notes"]


def test_figure6_step13_bridge_compiles() -> None:
    result = subprocess.run(
        [sys.executable, "-m", "py_compile", str(SCRIPT), str(WRAPPER)],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr


def test_figure6_step13_bridge_validates_and_rebuilds_notebook_table(tmp_path: Path) -> None:
    skip_if_missing([STEP13_COEFFICIENTS, WEIGHTS], "Step13 coefficients or Figure 6 plotting input are absent")
    audit_out = tmp_path / "figure6_hlca_enet_step13_link_audit.json"
    weights_tsv = tmp_path / "figure6_hlca_enet_top_component_weights.tsv"

    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--audit-out",
            str(audit_out),
            "--weights-tsv",
            str(weights_tsv),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout

    assert_frame_equal(
        pd.read_csv(weights_tsv, sep="\t"),
        pd.read_csv(WEIGHTS, sep="\t"),
        check_dtype=False,
        rtol=1e-12,
        atol=1e-12,
    )

    audit = json.loads(audit_out.read_text())
    assert audit["does_not_read_step15"] is True
    assert audit["selection"] == "within_0p5pp_sparse"
    assert audit["weight_definition"] == "100 * raw_coefficient^2 / sum(raw_coefficient^2) within each cluster_L"
    assert audit["n_rows"] == 30
    assert audit["previous_table_status"] == "absent"
    assert audit["cluster_row_counts"] == {f"L{i}": 5 for i in range(1, 7)}
    assert audit["top_components_by_cluster"]["L1"] == ["C03", "C19", "C43", "C30", "C36"]
    assert audit["top_components_by_cluster"]["L6"] == ["C03", "C40", "C09", "C44", "C13"]
