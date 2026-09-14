from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP15 = ROOT / "pipeline" / "step15_manuscript_figures"
STEP15_RESULTS = ROOT / "results" / "step15_manuscript_figures"
FIGURE_PLOTTING = ROOT / "figure_plotting"
STEP07_RESULTS = ROOT / "results" / "step07_gene_class_prediction"

ACTIVE_NOTEBOOKS = [
    "figure2_gene_type_confusion_matrices.ipynb",
    "figure3_component_annotation_cards_9x5.ipynb",
    "figure4_hcm_outliers_hcm_subset_components.ipynb",
    "figure5_hlca_umap_consensus_spectral_annlevel2_heatmap.ipynb",
    "figure6_hlca_enet_component_weights_3x2.ipynb",
    "figure7_hlca_unknown_transfer_composition.ipynb",
]

EXPECTED_NOTEBOOK_INPUTS = {
    "figure2_gene_type_confusion_matrices.ipynb": "figure2_gene_type_confusion_matrices_row_percent.tsv",
    "figure3_component_annotation_cards_9x5.ipynb": "figure3_component_annotation_cards_9x5.tsv",
    "figure4_hcm_outliers_hcm_subset_components.ipynb": "figure4_hcm_outliers_hcm_subset_components.tsv",
    "figure5_hlca_umap_consensus_spectral_annlevel2_heatmap.ipynb": "figure5_hlca_umap_points.tsv.gz",
    "figure6_hlca_enet_component_weights_3x2.ipynb": "figure6_hlca_enet_top_component_weights.tsv",
    "figure7_hlca_unknown_transfer_composition.ipynb": "figure7_hlca_unknown_transfer_composition_segments.tsv",
}

PLOTTING_INPUTS = [
    "figure_plotting/data/figure2_gene_type_confusion_matrices_row_percent.tsv",
    "figure_plotting/data/figure3_component_annotation_cards_9x5.tsv",
    "figure_plotting/data/figure4_hcm_outliers_hcm_subset_components.tsv",
    "figure_plotting/data/figure5_hlca_umap_points.tsv.gz",
    "figure_plotting/data/figure5_hlca_umap_category_counts.tsv",
    "figure_plotting/data/figure5_hlca_umap_panel_d_counts.tsv",
    "figure_plotting/data/figure5_hlca_ann_level_2_color_key.tsv",
    "figure_plotting/data/figure6_hlca_enet_top_component_weights.tsv",
    "figure_plotting/data/figure7_hlca_unknown_transfer_composition_segments.tsv",
    "figure_plotting/data/figure7_hlca_unknown_transfer_composition_exact_segments.tsv",
    "figure_plotting/data/figure7_hlca_unknown_transfer_l2_reference_composition.tsv",
]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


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


def test_step15_contract_is_documented_from_figure_plotting() -> None:
    assert_contains(
        STEP15 / "README.md",
        [
            "Step15 is a figure rendering and provenance-audit layer",
            "uses `figure_plotting` plus explicit upstream bridges",
            "REFRESH_PLOTTING_DATA=1",
            "REQUIRE_UPSTREAM_SOURCE_INPUTS=1",
            "FIGURE5_REBUILD_FROM_UPSTREAM=1",
            "Figure 5 now has two explicit paths",
            "figure6_hlca_enet_component_weights_3x2.ipynb",
        ],
    )
    assert_contains(
        ROOT / "README.md",
        [
            "rendered manuscript figures under `figure/`",
            "pipeline/step15_manuscript_figures/run_step15_manuscript_figures.sh",
            "pipeline/step07_gene_class_prediction/scripts/export_figure2_gene_type_confusion_matrices.py",
            "pipeline/step13_hlca_multiclass_enet/scripts/export_figure6_hlca_enet_weights.py",
            "pipeline/step14_hlca_unknown_transfer/scripts/export_figure7_hlca_unknown_transfer_composition.py",
            "Figure 5 has an explicit boundary",
            "figure5_hlca_umap_inputs_from_upstream.py",
        ],
    )


def test_step15_audit_script_reports_direct_partial_and_manual_figures(tmp_path: Path) -> None:
    result = subprocess.run(
        [
            sys.executable,
            str(STEP15 / "scripts" / "audit_figure_plotting_contract.py"),
            "--outdir",
            str(tmp_path),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr

    audit = json.loads((tmp_path / "figure_plotting_contract_audit.json").read_text())
    assert audit["does_not_read_notused_step15"] is True
    assert audit["summary"]["direct_step_bridge_figures"] == [
        "Figure 2",
        "Figure 3",
        "Figure 4",
        "Figure 5",
        "Figure 6",
        "Figure 7",
    ]
    assert audit["summary"]["partial_step_bridge_figures"] == []
    assert audit["summary"]["manual_static_figures"] == ["Figure 1"]
    figure5 = next(item for item in audit["figures"] if item["figure"] == "Figure 5")
    assert figure5["fully_regenerated_from_steps_00_14"] is True
    assert "Step12 auxiliary spectral branch" in figure5["caveat"]
    assert any("newP_corefiltered_z49_umap" in row["path"] for row in figure5["upstream_source_inputs"])
    assert any("final_consensus_labels__spectral_nn30" in row["path"] for row in figure5["upstream_source_inputs"])

    input_rows = read_tsv(tmp_path / "figure_plotting_input_inventory.tsv")
    assert {row["path"] for row in input_rows if row["role"] == "plotting_input"} == set(PLOTTING_INPUTS)
    assert any(
        row["role"] == "upstream_source_input" and "step12_hlca_spectral_consensus" in row["path"]
        for row in input_rows
    )


def test_step15_active_notebooks_are_clean_and_point_to_declared_inputs() -> None:
    for notebook_name in ACTIVE_NOTEBOOKS:
        path = FIGURE_PLOTTING / "notebooks" / notebook_name
        notebook = json.loads(path.read_text())
        source_text = "\n".join("".join(cell.get("source", [])) for cell in notebook["cells"])
        assert EXPECTED_NOTEBOOK_INPUTS[notebook_name] in source_text
        for cell in notebook["cells"]:
            if cell.get("cell_type") == "code":
                assert cell.get("execution_count") is None
                assert cell.get("outputs", []) == []


def test_step15_wrapper_uses_current_figure_plotting_contract_not_old_step15_scripts() -> None:
    run_script = (STEP15 / "run_step15_manuscript_figures.sh").read_text()
    assert "figure_plotting/scripts/figure4_hcm_outliers_hcm_subset_components_from_step10.py" in run_script
    assert "figure_plotting/scripts/figure5_hlca_umap_inputs_from_step12.py" in run_script
    assert "figure_plotting/scripts/figure5_hlca_umap_inputs_from_upstream.py" in run_script
    assert "figure6_hlca_enet_component_weights_3x2.ipynb" not in run_script
    assert "notused" not in run_script
    assert "figure_support" not in run_script

    active_step15_text = "\n".join(path.read_text(errors="replace") for path in STEP15.rglob("*") if path.is_file())
    forbidden = [
        "plot_gene_type_xgb_confusion_semantic_vs_sparse_gene_embeddings.py",
        "plot_go_reactome_rnacentral_component_cards_7x6.py",
        "plot_cardio_top1_outlier_component_profiles.py",
        "make_hlca_newp_four_panel_umap_heatmap.py",
    ]
    for token in forbidden:
        assert token not in active_step15_text


def test_step15_figure2_bridge_reconstructs_current_plotting_table_when_step07_outputs_exist(tmp_path: Path) -> None:
    inputs = [
        STEP07_RESULTS / "predictions.tsv.gz",
        STEP07_RESULTS / "metadata.json",
        STEP07_RESULTS / "label_counts.tsv",
    ]
    skip_if_missing(inputs, "Step07 generated outputs needed for Figure 2 bridge are absent")

    output = tmp_path / "figure2.tsv"
    metadata = tmp_path / "figure2_metadata.json"
    audit = tmp_path / "figure2_audit.json"
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "pipeline" / "step07_gene_class_prediction" / "scripts" / "export_figure2_gene_type_confusion_matrices.py"),
            "--output-tsv",
            str(output),
            "--metadata-out",
            str(metadata),
            "--audit-json",
            str(audit),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr

    regenerated = pd.read_csv(output, sep="\t")
    current = pd.read_csv(FIGURE_PLOTTING / "data" / "figure2_gene_type_confusion_matrices_row_percent.tsv", sep="\t")
    pd.testing.assert_frame_equal(regenerated, current, check_dtype=False)
    assert len(regenerated) == 338
    assert int((regenerated["row_prediction_total"] == 0).sum()) == 0
    assert regenerated["row_percent"].between(0, 100).all()
    assert json.loads(metadata.read_text())["generated_by"].endswith("export_figure2_gene_type_confusion_matrices.py")
    assert json.loads(audit.read_text())["validated"]["row_prediction_total_includes_zero_prediction_cells"] is True


def test_step15_generated_render_outputs_are_ignored() -> None:
    if not (ROOT / ".git").exists():
        pytest.skip("Git metadata is unavailable")
    generated_paths = [
        "figure/Figure_2.png",
        "figure/Figure_5.tif",
        "figure/fig_hlca_annlevel2_unknown_newp_transfer_composition_notitle.pdf",
        "results/step15_manuscript_figures/executed_notebooks/figure2_gene_type_confusion_matrices.ipynb",
    ]
    for relative_path in generated_paths:
        result = subprocess.run(["git", "check-ignore", "--quiet", relative_path], cwd=ROOT, check=False)
        assert result.returncode == 0, f"{relative_path} is not ignored by Git"


def test_step15_public_source_text_has_no_stale_local_paths_or_method_names() -> None:
    forbidden = [
        "/Users/",
        "GeneSPARbiowulf",
        "redopipeline",
        "seed077",
        "BioBasis",
        "overleaf_genespar_manuscript",
        "DROSS",
    ]
    paths = [STEP15 / "README.md", STEP15 / "run_step15_manuscript_figures.sh", FIGURE_PLOTTING / "README.md"]
    paths.extend((STEP15 / "scripts").rglob("*.py"))
    paths.extend((FIGURE_PLOTTING / "scripts").rglob("*.py"))
    paths.extend((FIGURE_PLOTTING / "notebooks").rglob("*.ipynb"))
    for path in paths:
        text = path.read_text(errors="replace")
        assert not any(token in text for token in forbidden), path.relative_to(ROOT)


def test_step15_python_scripts_compile() -> None:
    py_scripts = sorted(str(path.relative_to(ROOT)) for path in (STEP15 / "scripts").rglob("*.py"))
    py_scripts.append("pipeline/step07_gene_class_prediction/scripts/export_figure2_gene_type_confusion_matrices.py")
    py_result = subprocess.run([sys.executable, "-m", "py_compile", *py_scripts], cwd=ROOT, capture_output=True, text=True)
    assert py_result.returncode == 0, py_result.stderr
