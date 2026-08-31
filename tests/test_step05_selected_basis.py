from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
STEP05_RESULTS = ROOT / "results" / "step05_selected_basis"
EXPECTED_OUTPUTS = STEP05_RESULTS / "expected_outputs.json"
CANONICAL_NPZ = STEP05_RESULTS / "genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_step05_expected_tracked_outputs_match_files() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for relative_path, facts in expected["tracked_outputs"].items():
        path = ROOT / relative_path
        assert path.exists(), f"Missing tracked Step05 output: {relative_path}"
        assert path.stat().st_size == facts["bytes"]
        assert sha256_file(path) == facts["sha256"]


def test_step05_canonical_basis_arrays_are_consistent() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    arrays = expected["canonical_basis_npz"]["arrays"]
    with np.load(CANONICAL_NPZ, allow_pickle=False) as npz:
        assert set(npz.files) == set(arrays)
        for key, facts in arrays.items():
            assert list(npz[key].shape) == facts["shape"]
            assert str(npz[key].dtype) == facts["dtype"]
        assert np.array_equal(npz["P"], npz["Z"])
        assert np.isfinite(npz["P"]).all()
        assert np.isfinite(npz["W"]).all()
        assert np.isfinite(npz["mean"]).all()


def test_step05_selected_row_and_audit_match_seed021() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    selected = expected["selected_fit"]
    metadata = json.loads((STEP05_RESULTS / "selected_basis_metadata.json").read_text())
    selected_rows = read_tsv(STEP05_RESULTS / "selected_basis_model_selection_row.tsv")
    audit_rows = read_tsv(STEP05_RESULTS / "selected_basis_upper_left_distance_audit.tsv")
    component_rows = read_tsv(STEP05_RESULTS / "selected_component_summary.tsv")

    assert metadata["selected_fit_tag"] == selected["fit_tag"]
    assert metadata["requested_selected_fit_tag"] == "auto_upper_left"
    assert metadata["n_genes"] == 21788
    assert metadata["k"] == 50
    assert metadata["embedding_dim"] == 768
    assert metadata["W_orientation"] == "component_by_embedding_dimension"

    assert len(selected_rows) == 1
    row = selected_rows[0]
    assert row["fit_tag"] == selected["fit_tag"]
    assert row["lambda_score"] == "1.0"
    assert row["seed"] == "21"
    assert row["median_core_size"] == "18.0"
    assert row["median_energy_retained"] == "0.05057649003181808"

    assert len(audit_rows) == 400
    assert audit_rows[0]["fit_tag"] == selected["fit_tag"]
    assert len(component_rows) == 50


def test_step05_tracked_text_outputs_do_not_contain_old_paths() -> None:
    forbidden = ["/data/", "/Users/", "redopipeline", "GeneSPARbiowulf"]
    for path in [
        EXPECTED_OUTPUTS,
        STEP05_RESULTS / "README.md",
        STEP05_RESULTS / "selected_basis_metadata.json",
        STEP05_RESULTS / "selected_basis_model_selection_row.tsv",
        STEP05_RESULTS / "selected_basis_upper_left_distance_audit.tsv",
        STEP05_RESULTS / "selected_component_summary.tsv",
        STEP05_RESULTS / "selected_lambda_sweep_metrics.json",
        STEP05_RESULTS / "selected_lambda_sweep_metrics.tsv",
        STEP05_RESULTS / "selected_metadata.json",
    ]:
        text = path.read_text(errors="replace")
        assert not any(token in text for token in forbidden), path
