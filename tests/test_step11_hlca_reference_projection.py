from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
STEP11_RESULTS = ROOT / "results" / "step11_hlca_reference_projection"
EXPECTED_OUTPUTS = STEP11_RESULTS / "expected_outputs.json"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def line_count(path: Path) -> int:
    with path.open("rb") as handle:
        return sum(1 for _ in handle)


def test_step11_expected_files_match_manifest() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for collection in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[collection].items():
            path = ROOT / relative_path
            assert path.exists(), f"Missing {relative_path}"
            assert path.stat().st_size == facts["bytes"]
            assert sha256_file(path) == facts["sha256"]
            if "rows_including_header" in facts:
                assert line_count(path) == facts["rows_including_header"]


def test_step11_reference_invariants() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    audit = json.loads((STEP11_RESULTS / "hlca_reference_matrix_audit.json").read_text())
    assert audit["step"] == "step11_hlca_reference_projection"
    assert audit["reference_invariants"] == expected["reference_invariants"]
    assert audit["reference_npz"]["tracked_by_git"] is False
    assert audit["reference_npz"]["path"] == expected["generated_outputs_not_tracked"]["reference_npz"]["path"]
    assert audit["reference_npz"]["sha256"] == expected["generated_outputs_not_tracked"]["reference_npz"]["sha256"]
    assert audit["reference_npz"]["arrays"]["X_leiden"]["shape"] == [121894, 49]
    assert audit["reference_npz"]["arrays"]["X_leiden"]["dtype"] == "float32"
    assert audit["graph_precompute_parameters"]["n_neighbors_values"] == [10, 15, 20, 30, 40, 60]
    assert audit["graph_precompute_parameters"]["metric"] == "euclidean"
    assert audit["graph_precompute_parameters"]["weight_mode"] == "exp_distance_median_scale"


def test_step11_generated_heavy_paths_are_ignored() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    assert expected["upload_policy"]["track_reference_npz"] is False
    assert expected["upload_policy"]["track_precompute_npz"] is False
    if (ROOT / ".git").exists():
        for relative_path in expected["gitignored_paths_to_verify"]:
            result = subprocess.run(["git", "check-ignore", "--quiet", relative_path], cwd=ROOT, check=False)
            assert result.returncode == 0, f"{relative_path} is not ignored by Git"


def test_step11_checker_passes_for_tracked_bundle() -> None:
    result = subprocess.run(
        [
            sys.executable,
            "pipeline/step11_hlca_reference_projection/scripts/check_step11_hlca_reference_projection.py",
        ],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout


def test_step11_precompute_script_on_tiny_reference(tmp_path: Path) -> None:
    x = np.array(
        [
            [0.0, 0.0, 0.0],
            [0.1, 0.0, 0.0],
            [0.0, 0.2, 0.0],
            [0.0, 0.0, 0.3],
            [1.0, 1.0, 1.0],
            [1.1, 1.0, 1.0],
            [1.0, 1.2, 1.0],
            [1.0, 1.0, 1.3],
        ],
        dtype=np.float32,
    )
    ref = tmp_path / "tiny_reference.npz"
    np.savez_compressed(
        ref,
        X_leiden=x,
        Z_cell=x,
        cell_ids=np.asarray([f"cell{i}" for i in range(x.shape[0])], dtype=str),
        matched_genes=np.asarray(["G1", "G2", "G3"], dtype=str),
        retained_n_components=np.int64(3),
        source_n_components=np.int64(4),
        kept_component_1based=np.asarray([1, 3, 4], dtype=np.int32),
        dropped_component_1based=np.asarray([2], dtype=np.int32),
    )

    outdir = tmp_path / "precompute"
    result = subprocess.run(
        [
            sys.executable,
            "pipeline/step11_hlca_reference_projection/scripts/precompute_hlca_reference_graphs.py",
            "--z-npz",
            str(ref),
            "--outdir",
            str(outdir),
            "--summary-dir",
            str(outdir / "summary"),
            "--n-neighbors",
            "2,3",
            "--expected-n-features",
            "3",
            "--expected-dropped-component-1based",
            "2",
            "--n-jobs",
            "1",
        ],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout
    assert (outdir / "knn_neighbors_maxnn3_euclidean_nfull.npz").exists()
    assert (outdir / "leiden_affinity_nn2_euclidean_nfull.npz").exists()
    assert (outdir / "leiden_igraph_edges_nn3_euclidean_nfull.npz").exists()
    assert (outdir / "summary/run_summary_nfull.json").exists()
    with np.load(outdir / "leiden_igraph_edges_nn3_euclidean_nfull.npz", allow_pickle=True) as zf:
        assert int(zf["n_vertices"]) == 8
        assert zf["edges"].shape[1] == 2
        assert len(zf["weights"]) == zf["edges"].shape[0]
