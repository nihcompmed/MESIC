from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP09 = ROOT / "pipeline" / "step09_expression_projection"
CHECKER_PATH = STEP09 / "scripts" / "check_step09_expression_projection.py"
PROJECTOR_PATH = STEP09 / "scripts" / "project_expression_to_z.py"
CARDIO_PREP_PATH = STEP09 / "scripts" / "prepare_cardiomyocyte_h5ad_from_scp1303.py"
HLCA_PREP_PATH = STEP09 / "scripts" / "prepare_hlca_banovich_kropski_csr_from_hlca_core.py"
MANIFEST_PATH = ROOT / "external_artifacts" / "step09_expression_projection.json"
CARDIO_SAMPLE_CELL_IDS = (
    ROOT
    / "supplemental_data"
    / "step09_cardiomyocyte_sample"
    / "data"
    / "genept_cardiomyocyte_sample_heart_cell_ids_n15846.tsv"
)


def load_checker_module():
    spec = importlib.util.spec_from_file_location("check_step09_expression_projection", CHECKER_PATH)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_step09_checker_source_tree_mode_passes_without_results() -> None:
    subprocess.run(
        [sys.executable, str(CHECKER_PATH), "--source-tree-only"],
        cwd=ROOT,
        check=True,
    )


def test_step09_python_scripts_have_reviewer_facing_docstrings() -> None:
    checker_text = CHECKER_PATH.read_text()
    projector_text = PROJECTOR_PATH.read_text()
    cardio_prep_text = CARDIO_PREP_PATH.read_text()
    hlca_prep_text = HLCA_PREP_PATH.read_text()
    for token in [
        "Validate the Step09 expression-projection reproducibility contract",
        "--source-tree-only",
        "--check-external-inputs",
    ]:
        assert token in checker_text
    for token in [
        "Project a cell-by-gene expression matrix into the selected MESIC basis",
        "Z_cell = X_matched @ P_matched",
        "Downstream Leiden clustering",
    ]:
        assert token in projector_text
    for token in [
        "Build the Step09 cardiomyocyte H5AD from Broad SCP1303 source files",
        "DCM_HCM_Expression_Matrix_V1.mtx",
        "The raw-count matrix",
        "frozen in Supplemental Data",
        "--dry-run",
    ]:
        assert token in cardio_prep_text
    for token in [
        "Build the Step09 Banovich/Kropski HLCA CSR NPZ from the HLCA core H5AD",
        "688185ad-11c2-4172-a53a-f4f1f4076860",
        "obs/dataset == \"Banovich_Kropski_2020\"",
        "not use ``raw/X`` counts",
        "--dry-run",
    ]:
        assert token in hlca_prep_text


def test_step09_wrappers_encode_dataset_specific_projection_choices() -> None:
    cardio = (STEP09 / "run_cardiomyocyte_projection.sh").read_text()
    hlca = (STEP09 / "run_hlca_banovich_kropski_projection.sh").read_text()

    assert "--input-format h5ad" in cardio
    assert "--match-order p" in cardio
    assert "--p-dtype float64" in cardio
    assert "--stats-dtype float64" in cardio
    assert "--expected-n-features 50" in cardio
    assert "--drop-zero-core-overlap" not in cardio

    assert "--input-format csr-npz" in hlca
    assert "--match-order x" in hlca
    assert "--p-dtype float32" in hlca
    assert "--stats-dtype float32" in hlca
    assert "--drop-zero-core-overlap" in hlca
    assert "--expected-n-features 49" in hlca


def test_step09_readme_states_inputs_outputs_and_upload_caveat() -> None:
    text = (STEP09 / "README.md").read_text()
    for token in [
        "results/step05_selected_basis/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz",
        "results/step06_component_core_genes/selected_component_core_genes_long.tsv",
        "external_artifacts/cardiomyocyte/sample_heart_data.h5ad",
        "external_artifacts/hlca_banovich_kropski/banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz",
        "Current Upload Decision Point",
        "prepare_cardiomyocyte_h5ad_from_scp1303.py",
        "DCM_HCM_Expression_Matrix_genes_norm_V1.tsv",
        "genept_cardiomyocyte_sample_heart_cell_ids_n15846.tsv",
        "prepare_hlca_banovich_kropski_csr_from_hlca_core.py",
        "688185ad-11c2-4172-a53a-f4f1f4076860",
        "cardiomyocyte: 15,846 cells x 50 components",
        "HLCA Banovich/Kropski: 121,894 cells x 49 components",
    ]:
        assert token in text


def test_step09_external_manifest_classifies_large_prepared_inputs() -> None:
    manifest = json.loads(MANIFEST_PATH.read_text())
    assert manifest["step"] == "step09_expression_projection"
    large_inputs = manifest["large_inputs"]

    cardio = large_inputs["cardiomyocyte_h5ad"]
    assert cardio["required_for_exact_existing_results"] is True
    assert cardio["release_upload_status"].startswith("not uploaded")
    assert cardio["matrix_shape"] == [15846, 36601]
    assert cardio["bytes"] == 663779091
    cardio_public = cardio["public_source"]
    assert (
        cardio_public["preparation_script"]
        == "pipeline/step09_expression_projection/scripts/prepare_cardiomyocyte_h5ad_from_scp1303.py"
    )
    assert (
        cardio_public["supplemental_cell_id_file"]
        == "supplemental_data/step09_cardiomyocyte_sample/data/genept_cardiomyocyte_sample_heart_cell_ids_n15846.tsv"
    )
    assert "release repository now contains a preparation script" in cardio_public["current_repository_status"]
    assert "DCM_HCM_Expression_Matrix_raw_counts_V1.mtx" in cardio_public["files_explicitly_not_used"]
    source_names = [row["filename"] for row in cardio_public["source_files_required_for_preparation"]]
    assert source_names == [
        "DCM_HCM_Expression_Matrix_V1.mtx",
        "DCM_HCM_Expression_Matrix_barcodes_norm_V1.tsv",
        "DCM_HCM_Expression_Matrix_genes_norm_V1.tsv",
        "DCM_HCM_MetaData_V1.txt",
        "DCM_HCM_UMAP_V1.txt",
    ]

    hlca = large_inputs["hlca_banovich_kropski_prepared_csr_npz"]
    assert hlca["required_for_exact_existing_results"] is True
    assert hlca["matrix_shape"] == [121894, 17522]
    assert hlca["nnz"] == 171578690
    hlca_public = hlca["public_source"]
    assert "dataset == Banovich_Kropski_2020" in hlca_public["preparation_rule"]
    assert (
        hlca_public["preparation_script"]
        == "pipeline/step09_expression_projection/scripts/prepare_hlca_banovich_kropski_csr_from_hlca_core.py"
    )
    assert hlca_public["cellxgene_dataset_version_id"] == "688185ad-11c2-4172-a53a-f4f1f4076860"
    assert (
        hlca_public["source_files_required_for_preparation"][0]["expected_repo_location"]
        == "external_artifacts/hlca_core/hlca_lung_v1_0_core_584944cells.h5ad"
    )
    assert "raw/X counts" in hlca_public["files_explicitly_not_used"]
    assert "release repository now contains a preparation script" in hlca_public["current_repository_status"]
    assert "cardiomyocyte Step09-ready H5AD can be regenerated" in manifest["source_status_for_submission"]
    assert "HLCA CSR NPZ can be regenerated" in manifest["source_status_for_submission"]
    assert "heavy preparation jobs were not rerun" in manifest["source_status_for_submission"]


def test_step09_cardiomyocyte_sample_cell_ids_are_tracked_as_supplemental_data() -> None:
    checker = load_checker_module()
    checker.check_supplemental_cell_id_file()
    assert CARDIO_SAMPLE_CELL_IDS.exists()


def test_step09_generated_outputs_match_contract_when_present() -> None:
    checker = load_checker_module()
    required_paths = [
        checker.STEP05_BASIS,
        checker.STEP06_CORE_GENES,
    ]
    for facts in checker.DATASETS.values():
        required_paths.extend(
            [
                facts["projection_summary_json"],
                facts["matched_genes_tsv"],
                facts["component_core_overlap_tsv"],
            ]
        )
    missing = [path for path in required_paths if not path.exists()]
    if missing:
        pytest.skip("Step09 generated output contract files are absent in this checkout.")

    subprocess.run([sys.executable, str(CHECKER_PATH)], cwd=ROOT, check=True)


def test_step09_generated_npz_paths_are_ignored_by_git() -> None:
    checker = load_checker_module()
    if not (ROOT / ".git").exists():
        pytest.skip("Git metadata is unavailable.")
    for relative_path in checker.GENERATED_NPZ:
        result = subprocess.run(
            ["git", "check-ignore", "--no-index", "--quiet", relative_path],
            cwd=ROOT,
            check=False,
        )
        assert result.returncode == 0, f"{relative_path} is not ignored by Git"
