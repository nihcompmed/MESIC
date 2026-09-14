from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP05_RESULTS = ROOT / "results" / "step05_selected_basis"
CANONICAL_NPZ = STEP05_RESULTS / "genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz"
EXPECTED_SELECTED_FIT = "k50_ls1_seed021_random_normalized"
EXPECTED_N_GENES = 21788
EXPECTED_K = 50
EXPECTED_EMBEDDING_DIM = 768
EXPECTED_MEDIAN_ENERGY = "0.05057649003181808"
EXPECTED_UPPER_LEFT_DISTANCE = 0.2973104681918632
REQUIRED_TEXT_OUTPUTS = [
    "selected_basis_metadata.json",
    "selected_basis_model_selection_row.tsv",
    "selected_basis_upper_left_distance_audit.tsv",
    "selected_component_summary.tsv",
    "selected_lambda_sweep_metrics.json",
    "selected_lambda_sweep_metrics.tsv",
    "selected_metadata.json",
]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def generated_step05_outputs_present() -> bool:
    return CANONICAL_NPZ.exists() and all(
        (STEP05_RESULTS / name).exists() for name in REQUIRED_TEXT_OUTPUTS
    )


def test_step05_contract_is_documented_without_results_manifest() -> None:
    readme = (ROOT / "pipeline" / "step05_selected_basis" / "README.md").read_text()
    assert "Step05 does not refit RossPCA" in readme
    assert "does not read any top-level `data/` file" in readme
    assert "results/step04_rosspca_sweep/summary/combined_model_selection_points.tsv" in readme
    assert "results/step04_rosspca_sweep/fits/k50_ls1_seed021_random_normalized/" in readme
    assert EXPECTED_SELECTED_FIT in readme
    assert "genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz" in readme


def test_step05_canonical_basis_arrays_are_consistent() -> None:
    if not CANONICAL_NPZ.exists():
        pytest.skip("generated Step05 canonical NPZ is absent; run Step05 first")
    try:
        import numpy as np
    except ModuleNotFoundError:
        pytest.skip("numpy is not installed")

    with np.load(CANONICAL_NPZ, allow_pickle=False) as npz:
        expected_shapes = {
            "genes": [EXPECTED_N_GENES],
            "P": [EXPECTED_N_GENES, EXPECTED_K],
            "Z": [EXPECTED_N_GENES, EXPECTED_K],
            "W": [EXPECTED_K, EXPECTED_EMBEDDING_DIM],
            "mean": [EXPECTED_EMBEDDING_DIM],
        }
        expected_dtypes = {
            "genes": "<U25",
            "P": "float32",
            "Z": "float32",
            "W": "float32",
            "mean": "float32",
        }
        assert set(npz.files) == set(expected_shapes)
        for key, expected_shape in expected_shapes.items():
            assert list(npz[key].shape) == expected_shape
            assert str(npz[key].dtype) == expected_dtypes[key]
        assert np.array_equal(npz["P"], npz["Z"])
        assert np.isfinite(npz["P"]).all()
        assert np.isfinite(npz["W"]).all()
        assert np.isfinite(npz["mean"]).all()


def test_step05_selected_row_and_audit_match_seed021() -> None:
    if not generated_step05_outputs_present():
        pytest.skip("generated Step05 text outputs are absent; run Step05 first")

    metadata = json.loads((STEP05_RESULTS / "selected_basis_metadata.json").read_text())
    selected_rows = read_tsv(STEP05_RESULTS / "selected_basis_model_selection_row.tsv")
    audit_rows = read_tsv(STEP05_RESULTS / "selected_basis_upper_left_distance_audit.tsv")
    component_rows = read_tsv(STEP05_RESULTS / "selected_component_summary.tsv")

    assert metadata["selected_fit_tag"] == EXPECTED_SELECTED_FIT
    assert metadata["requested_selected_fit_tag"] == "auto_upper_left"
    assert metadata["n_genes"] == EXPECTED_N_GENES
    assert metadata["k"] == EXPECTED_K
    assert metadata["embedding_dim"] == EXPECTED_EMBEDDING_DIM
    assert metadata["W_orientation"] == "component_by_embedding_dimension"
    assert metadata["upper_left_distance_plot_normalized"] == EXPECTED_UPPER_LEFT_DISTANCE

    assert len(selected_rows) == 1
    row = selected_rows[0]
    assert row["fit_tag"] == EXPECTED_SELECTED_FIT
    assert row["lambda_score"] == "1.0"
    assert row["seed"] == "21"
    assert row["median_core_size"] == "18.0"
    assert row["median_energy_retained"] == EXPECTED_MEDIAN_ENERGY

    assert len(audit_rows) == 400
    assert audit_rows[0]["fit_tag"] == EXPECTED_SELECTED_FIT
    assert len(component_rows) == EXPECTED_K


def test_step05_generated_text_outputs_do_not_contain_old_paths() -> None:
    if not generated_step05_outputs_present():
        pytest.skip("generated Step05 text outputs are absent; run Step05 first")

    forbidden = ["/data/", "/Users/", "redopipeline", "GeneSPARbiowulf"]
    for path in [STEP05_RESULTS / name for name in REQUIRED_TEXT_OUTPUTS]:
        text = path.read_text(errors="replace")
        assert not any(token in text for token in forbidden), path
