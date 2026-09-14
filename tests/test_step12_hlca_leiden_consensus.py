from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP12_RESULTS = ROOT / "results" / "step12_hlca_leiden_consensus"
EXPECTED_OUTPUTS = STEP12_RESULTS / "expected_outputs.json"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def line_count(path: Path) -> int:
    with path.open("rb") as handle:
        return sum(1 for _ in handle)


def test_step12_expected_files_match_manifest() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for collection in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[collection].items():
            path = ROOT / relative_path
            assert path.exists(), f"Missing {relative_path}"
            assert path.stat().st_size == facts["bytes"]
            assert sha256_file(path) == facts["sha256"]
            if "rows_including_header" in facts:
                assert line_count(path) == facts["rows_including_header"]


def test_step12_scripts_have_module_docstrings() -> None:
    script_dir = ROOT / "pipeline/step12_hlca_leiden_consensus/scripts"
    missing = []
    for path in sorted(script_dir.glob("*.py")):
        if ast.get_docstring(ast.parse(path.read_text())) is None:
            missing.append(path.name)
    assert missing == []


def test_step12_handoff_and_threading_contract() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    step11_audit = json.loads(
        (ROOT / "results/step11_hlca_reference_projection/hlca_reference_matrix_audit.json").read_text()
    )
    handoff = expected["step11_handoff_invariants"]
    assert step11_audit["reference_invariants"]["n_cells"] == handoff["n_cells"]
    assert step11_audit["reference_invariants"]["retained_n_components"] == handoff["retained_n_components"]
    assert step11_audit["reference_invariants"]["dropped_component_1based"] == handoff["dropped_component_1based"]
    assert step11_audit["graph_precompute_parameters"]["input_matrix_key"] == handoff["graph_matrix_key"]
    assert step11_audit["graph_precompute_parameters"]["metric"] == handoff["graph_metric"]
    assert step11_audit["graph_precompute_parameters"]["weight_mode"] == handoff["graph_weight_mode"]
    assert step11_audit["graph_precompute_parameters"]["n_neighbors_values"] == handoff["n_neighbors_values"]

    threading = expected["runtime_threading"]
    assert threading["clean_wrapper_defaults"]["SWARM_THREADS"] == 2
    assert threading["clean_wrapper_defaults"]["EXACT_SWARM_THREADS"] == 1
    assert threading["clean_wrapper_defaults"]["CONSENSUS_SWARM_THREADS"] == 1
    assert threading["clean_wrapper_defaults"]["OMP_NUM_THREADS"] == 1
    assert threading["historical_biowulf_standard_if_sourced_before_wrapper"]["OMP_NUM_THREADS"] == 4


def test_step12_metadata_enrichment_is_opt_in() -> None:
    env_text = (ROOT / "pipeline/step12_hlca_leiden_consensus/step12_env.sh").read_text()
    assert 'export METADATA_NPZ="${METADATA_NPZ:-}"' in env_text


def test_step12_final_setting_invariants() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    summary = json.loads(
        (STEP12_RESULTS / "consensus/summary/consensus_summary__leiden_nn40_r0p275_exact6.json").read_text()
    )
    for key, value in expected["consensus_invariants"].items():
        assert summary[key] == pytest.approx(value) if isinstance(value, float) else summary[key] == value
    assert summary["n_neighbors"] == 40
    assert summary["resolution"] == pytest.approx(0.275)
    assert summary["k"] == 6
    assert summary["selection"] == "exact_k_only"
    assert summary["medoid_seed"] == 493


def test_step12_seed_and_ari_choice() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    seed_summary = json.loads((STEP12_RESULTS / "seed_outcomes/run_summary.json").read_text())
    assert seed_summary["n_runs"] == 100000
    assert seed_summary["n_neighbors_values"] == [10, 15, 20, 30, 40]
    assert len(seed_summary["resolution_values"]) == 20

    pairwise = (STEP12_RESULTS / "pairwise_ari/summary/exact_pairwise_ari_summary.tsv").read_text().splitlines()
    header = pairwise[0].split("\t")
    rows = {line.split("\t")[0]: dict(zip(header, line.split("\t"))) for line in pairwise[1:]}
    selected = rows["nn40_k6_r0p275_all"]
    assert float(selected["frac_pairwise_ari_ge_0p95"]) == pytest.approx(
        expected["pairwise_ari_invariants"]["selected_candidate_frac_ari_ge_0p95"]
    )
    assert float(selected["frac_pairwise_ari_ge_0p95"]) > float(rows["nn30_k6_r0p275_all"]["frac_pairwise_ari_ge_0p95"])

    recurrent = (STEP12_RESULTS / "seed_outcomes/tables/leiden_recurrent_candidate_settings.tsv").read_text().splitlines()
    assert len(recurrent) == 28
    assert "nn40_k6_r0p275_all\t40\t0.275\t6\t983\t0.983" in "\n".join(recurrent)

    candidate_settings = (
        STEP12_RESULTS / "pairwise_ari/candidate_settings.tsv"
    ).read_text().splitlines()
    assert len(candidate_settings) == 28
    header = candidate_settings[0].split("\t")
    nn_idx = header.index("n_neighbors")
    assert sorted({int(line.split("\t")[nn_idx]) for line in candidate_settings[1:]}) == [10, 15, 20, 30, 40]


def test_step12_heavy_outputs_are_ignored() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    assert expected["upload_policy"]["track_raw_sweep_partitions"] is False
    assert expected["upload_policy"]["track_row_level_final_labels"] is False
    if (ROOT / ".git").exists():
        for relative_path in expected["gitignored_paths_to_verify"]:
            result = subprocess.run(["git", "check-ignore", "--quiet", relative_path], cwd=ROOT, check=False)
            assert result.returncode == 0, f"{relative_path} is not ignored by Git"


def test_step12_checker_passes_for_tracked_bundle() -> None:
    result = subprocess.run(
        [
            sys.executable,
            "pipeline/step12_hlca_leiden_consensus/scripts/check_step12_hlca_leiden_consensus.py",
        ],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout


def test_step12_checker_validates_generated_outputs_when_present() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    paths = [ROOT / relative_path for relative_path in expected["generated_outputs_not_tracked"]]
    if not all(path.exists() and path.stat().st_size > 0 for path in paths):
        pytest.skip("Step12 ignored generated outputs are not materialized locally")
    result = subprocess.run(
        [
            sys.executable,
            "pipeline/step12_hlca_leiden_consensus/scripts/check_step12_hlca_leiden_consensus.py",
            "--check-generated",
        ],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout


def test_step12_partition_metric_helpers_on_synthetic_labels() -> None:
    sys.path.insert(0, str(ROOT / "pipeline/step12_hlca_leiden_consensus/scripts"))
    from partition_metrics import ari_dense_uint8, comb2_sum, dense_codes, match_to_reference, rank_cluster_names

    reference_raw = np.asarray([0, 0, 1, 1, 2, 2, 2, 0], dtype=np.int32)
    query_raw = np.asarray([7, 7, 5, 5, 3, 3, 3, 7], dtype=np.int32)
    reference, reference_values = dense_codes(reference_raw)
    query, query_values = dense_codes(query_raw)
    assert reference_values.tolist() == [0, 1, 2]
    assert query_values.tolist() == [3, 5, 7]

    comb_n = len(reference) * (len(reference) - 1) / 2
    ari = ari_dense_uint8(
        reference,
        query,
        comb2_sum(np.bincount(reference)),
        comb2_sum(np.bincount(query)),
        comb_n,
    )
    assert ari == pytest.approx(1.0)

    matched = match_to_reference(reference, query)
    assert matched["aligned_ref_codes"].tolist() == reference.tolist()
    names, code_to_name, counts = rank_cluster_names(reference)
    assert counts.sum() == len(reference)
    assert set(names.tolist()) == {"C1", "C2", "C3"}
    assert sorted(code_to_name.values()) == ["C1", "C2", "C3"]
