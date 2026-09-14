#!/usr/bin/env python3
"""Validate the Step12 HLCA Leiden-consensus reproducibility contract.

Inputs:
    ``results/step12_hlca_leiden_consensus/expected_outputs.json``, tracked
    Step12 compact summary tables, and the tracked Step11 reference audit. With
    ``--check-generated``, the script also opens ignored row-level consensus
    outputs if they exist locally.

Outputs:
    A pass message or ``SystemExit`` describing the first failed contract
    check. This validator does not run Leiden, compute pairwise ARI, select a
    medoid, or regenerate labels.

Role:
    Lightweight validation script for the checked-in Step12 bundle and optional
    local generated outputs.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import subprocess
from pathlib import Path
from typing import Any

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
RESULTS = ROOT / "results" / "step12_hlca_leiden_consensus"
EXPECTED_OUTPUTS = RESULTS / "expected_outputs.json"
STEP11_AUDIT = ROOT / "results" / "step11_hlca_reference_projection" / "hlca_reference_matrix_audit.json"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def line_count(path: Path) -> int:
    with path.open("rb") as handle:
        return sum(1 for _ in handle)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def require_equal(observed: Any, expected: Any, label: str) -> None:
    if observed != expected:
        raise SystemExit("%s: observed %r, expected %r" % (label, observed, expected))


def require_close(observed: float, expected: float, label: str, tolerance: float = 1e-12) -> None:
    if abs(observed - expected) > tolerance:
        raise SystemExit("%s: observed %.17g, expected %.17g" % (label, observed, expected))


def check_file_facts(relative_path: str, facts: dict[str, Any]) -> None:
    path = ROOT / relative_path
    if not path.exists():
        raise SystemExit("Missing expected file: %s" % relative_path)
    require_equal(path.stat().st_size, facts["bytes"], "%s bytes" % relative_path)
    require_equal(sha256_file(path), facts["sha256"], "%s sha256" % relative_path)
    if "rows_including_header" in facts:
        require_equal(line_count(path), facts["rows_including_header"], "%s line count" % relative_path)


def row_by_keys(rows: list[dict[str, str]], **keys: str) -> dict[str, str]:
    for row in rows:
        if all(row.get(key) == value for key, value in keys.items()):
            return row
    raise SystemExit("Missing TSV row with keys: %r" % keys)


def require_columns(rows: list[dict[str, str]], required: set[str], label: str) -> None:
    observed = set(rows[0].keys()) if rows else set()
    missing = sorted(required.difference(observed))
    if missing:
        raise SystemExit("%s missing required columns: %r" % (label, missing))


def check_step11_handoff(expected: dict[str, Any]) -> None:
    if not STEP11_AUDIT.exists():
        raise SystemExit("Missing tracked Step11 audit: %s" % STEP11_AUDIT.relative_to(ROOT))
    audit = json.loads(STEP11_AUDIT.read_text())
    invariants = expected["step11_handoff_invariants"]
    reference = audit["reference_invariants"]
    params = audit["graph_precompute_parameters"]
    require_equal(reference["n_cells"], invariants["n_cells"], "Step11 handoff n_cells")
    require_equal(
        reference["retained_n_components"],
        invariants["retained_n_components"],
        "Step11 handoff retained_n_components",
    )
    require_equal(
        reference["dropped_component_1based"],
        invariants["dropped_component_1based"],
        "Step11 handoff dropped_component_1based",
    )
    require_equal(
        params["input_matrix_key"],
        invariants["graph_matrix_key"],
        "Step11 handoff graph_matrix_key",
    )
    require_equal(params["metric"], invariants["graph_metric"], "Step11 handoff graph_metric")
    require_equal(params["weight_mode"], invariants["graph_weight_mode"], "Step11 handoff graph_weight_mode")
    require_equal(
        params["n_neighbors_values"],
        invariants["n_neighbors_values"],
        "Step11 handoff n_neighbors_values",
    )


def check_threading_contract(expected: dict[str, Any]) -> None:
    threading = expected["runtime_threading"]
    require_equal(
        threading["clean_wrapper_defaults"],
        {
            "SWARM_THREADS": 2,
            "EXACT_SWARM_THREADS": 1,
            "CONSENSUS_SWARM_THREADS": 1,
            "LOKY_MAX_CPU_COUNT": 1,
            "OMP_NUM_THREADS": 1,
            "MKL_NUM_THREADS": 1,
            "OPENBLAS_NUM_THREADS": 1,
        },
        "Step12 clean-wrapper threading",
    )
    require_equal(
        threading["historical_biowulf_standard_if_sourced_before_wrapper"],
        {
            "SWARM_THREADS": 2,
            "EXACT_SWARM_THREADS": 1,
            "CONSENSUS_SWARM_THREADS": 1,
            "LOKY_MAX_CPU_COUNT": 1,
            "OMP_NUM_THREADS": 4,
            "MKL_NUM_THREADS": 1,
            "OPENBLAS_NUM_THREADS": 1,
        },
        "Step12 historical Biowulf-standard threading",
    )


def check_tracked_output_schemas() -> None:
    schema_checks = {
        "seed_outcomes/tables/leiden_cluster_count_distribution_by_nn_resolution.tsv": {
            "n_neighbors",
            "resolution",
            "n_clusters",
            "n_seeds",
            "n_runs",
            "seed_fraction",
        },
        "seed_outcomes/tables/leiden_modal_cluster_count_by_nn_resolution.tsv": {
            "n_neighbors",
            "resolution",
            "modal_n_clusters",
            "modal_n_seeds",
            "n_runs",
            "modal_seed_fraction",
            "noncollapsed_candidate",
        },
        "seed_outcomes/tables/leiden_recurrent_candidate_settings.tsv": {
            "setting_id",
            "n_neighbors",
            "resolution",
            "modal_n_clusters",
            "modal_n_seeds",
            "modal_seed_fraction",
        },
        "pairwise_ari/candidate_settings.tsv": {
            "setting_id",
            "n_neighbors",
            "resolution",
            "target_k",
            "n_runs",
            "n_cells",
            "n_clusters_mode",
        },
        "pairwise_ari/summary/exact_pairwise_ari_summary.tsv": {
            "setting_id",
            "n_neighbors",
            "resolution",
            "n_runs_exact_pairwise",
            "n_pairwise_comparisons_exact",
            "median_pairwise_ari_exact_all_pairs",
            "frac_pairwise_ari_ge_0p95",
        },
        "pairwise_ari/summary/pairwise_ari_survival_plot_summary.tsv": {
            "setting_id",
            "n_neighbors",
            "resolution",
            "n_pairs",
            "frac_ari_ge_0p95",
            "median_ari",
        },
        "consensus/consensus_settings.tsv": {
            "setting_id",
            "family",
            "method",
            "n_neighbors",
            "resolution",
            "k",
            "n_runs",
            "n_cells",
            "selection",
        },
        "consensus/summary/cluster_label_mapping_to_medoid__leiden_nn40_r0p275_exact6.tsv": {
            "setting_id",
            "run_id",
            "seed",
            "query_dense_code",
            "query_original_label",
            "matched_medoid_dense_code",
            "matched_medoid_cluster",
        },
        "consensus/summary/consensus_confidence_by_cluster__leiden_nn40_r0p275_exact6.tsv": {
            "consensus_cluster",
            "n_cells",
            "median_confidence",
            "mean_confidence",
            "frac_lt_0p95",
        },
        "consensus/summary/final_label_counts_by_threshold.tsv": {
            "label",
            "n_cells",
            "threshold_file",
            "fraction",
        },
        "consensus/summary/medoid_scores__leiden_nn40_r0p275_exact6.tsv": {
            "setting_id",
            "run_id",
            "seed",
            "mean_ari_to_other_runs",
            "is_medoid",
        },
    }
    for relative_path, columns in schema_checks.items():
        rows = read_tsv(RESULTS / relative_path)
        require_columns(rows, columns, relative_path)


def check_seed_outcomes(expected: dict[str, Any]) -> None:
    invariants = expected["seed_outcome_invariants"]
    run_summary = json.loads((RESULTS / "seed_outcomes/run_summary.json").read_text())
    require_equal(run_summary["n_runs"], invariants["sweep_partitions"], "seed-outcome n_runs")
    require_equal(run_summary["n_neighbors_values"], invariants["n_neighbors_values"], "seed-outcome neighbors")
    require_equal(run_summary["resolution_values"], invariants["resolution_values"], "seed-outcome resolutions")

    dist = read_tsv(RESULTS / "seed_outcomes/tables/leiden_cluster_count_distribution_by_nn_resolution.tsv")
    exact6 = row_by_keys(dist, n_neighbors="40", resolution="0.275", n_clusters="6")
    require_equal(int(exact6["n_seeds"]), invariants["selected_exact_k6_runs"], "nn40 r0.275 exact-k6 seeds")
    require_close(float(exact6["seed_fraction"]), 0.983, "nn40 r0.275 exact-k6 fraction")
    exact5 = row_by_keys(dist, n_neighbors="40", resolution="0.275", n_clusters="5")
    require_equal(int(exact5["n_seeds"]), 17, "nn40 r0.275 five-cluster seeds")

    modal = read_tsv(RESULTS / "seed_outcomes/tables/leiden_modal_cluster_count_by_nn_resolution.tsv")
    modal_row = row_by_keys(modal, n_neighbors="40", resolution="0.275")
    require_equal(int(modal_row["modal_n_clusters"]), 6, "nn40 r0.275 modal cluster count")
    require_equal(int(modal_row["modal_n_seeds"]), 983, "nn40 r0.275 modal seed count")
    require_equal(
        sorted({int(row["n_neighbors"]) for row in modal}),
        invariants["n_neighbors_values"],
        "modal-table neighbors",
    )

    recurrent = read_tsv(RESULTS / "seed_outcomes/tables/leiden_recurrent_candidate_settings.tsv")
    require_equal(len(recurrent), 27, "recurrent candidate count")
    require_equal(
        sorted({int(row["n_neighbors"]) for row in recurrent}),
        invariants["n_neighbors_values"],
        "recurrent-candidate neighbors",
    )
    selected_recurrent = row_by_keys(recurrent, setting_id="nn40_k6_r0p275_all")
    require_equal(int(selected_recurrent["modal_n_seeds"]), 983, "selected recurrent modal seed count")


def check_pairwise_ari(expected: dict[str, Any]) -> None:
    invariants = expected["pairwise_ari_invariants"]
    candidate_rows = read_tsv(RESULTS / "pairwise_ari/candidate_settings.tsv")
    require_equal(len(candidate_rows), 27, "Step12d candidate setting count")
    require_equal(
        sorted({int(row["n_neighbors"]) for row in candidate_rows}),
        expected["seed_outcome_invariants"]["n_neighbors_values"],
        "Step12d candidate neighbors",
    )

    rows = read_tsv(RESULTS / "pairwise_ari/summary/exact_pairwise_ari_summary.tsv")
    require_equal(
        len(rows),
        invariants["tracked_exact_summary_rows"],
        "tracked exact-pairwise summary row count",
    )
    selected = row_by_keys(rows, setting_id="nn40_k6_r0p275_all")
    require_equal(int(selected["n_neighbors"]), 40, "selected pairwise n_neighbors")
    require_close(float(selected["resolution"]), 0.275, "selected pairwise resolution")
    require_equal(int(selected["n_clusters_mode"]), 6, "selected pairwise modal k")
    require_equal(int(selected["n_runs_exact_pairwise"]), 1000, "selected pairwise runs")
    require_equal(
        int(selected["n_pairwise_comparisons_exact"]),
        invariants["candidate_pairwise_comparisons"],
        "selected candidate pairwise comparisons",
    )
    require_close(
        float(selected["frac_pairwise_ari_ge_0p95"]),
        invariants["selected_candidate_frac_ari_ge_0p95"],
        "selected candidate fraction ARI >= 0.95",
    )

    nn30 = row_by_keys(rows, setting_id="nn30_k6_r0p275_all")
    selected_frac = float(selected["frac_pairwise_ari_ge_0p95"])
    if selected_frac <= float(nn30["frac_pairwise_ari_ge_0p95"]):
        raise SystemExit("nn40 selected candidate does not beat nn30 by ARI >= 0.95 fraction")


def check_consensus(expected: dict[str, Any]) -> None:
    invariants = expected["consensus_invariants"]
    summary = json.loads(
        (RESULTS / "consensus/summary/consensus_summary__leiden_nn40_r0p275_exact6.json").read_text()
    )
    for key, value in invariants.items():
        observed = summary[key]
        if isinstance(value, float):
            require_close(float(observed), value, "consensus %s" % key)
        else:
            require_equal(observed, value, "consensus %s" % key)

    counts = read_tsv(RESULTS / "consensus/summary/final_label_counts_by_threshold.tsv")
    rows_95 = [row for row in counts if row["threshold_file"] == "final_consensus_labels_threshold_0p95.tsv"]
    total_95 = sum(int(row["n_cells"]) for row in rows_95)
    require_equal(total_95, invariants["n_cells"], "0.95 final-label total")
    expected_counts = expected["final_label_counts_threshold_0p95"]
    for label, n_cells in expected_counts.items():
        row = row_by_keys(rows_95, label=label)
        require_equal(int(row["n_cells"]), n_cells, "0.95 label count %s" % label)
    require_equal(total_95 - expected_counts["uncertain"], 117928, "0.95 confident cells")

    medoid_rows = read_tsv(RESULTS / "consensus/summary/medoid_scores__leiden_nn40_r0p275_exact6.tsv")
    medoid = row_by_keys(medoid_rows, seed="493")
    require_equal(medoid["is_medoid"], "True", "medoid seed flag")
    require_close(float(medoid["mean_ari_to_other_runs"]), invariants["medoid_mean_ari_to_other_runs"], "medoid mean ARI")


def check_generated_outputs(expected: dict[str, Any]) -> None:
    for relative_path, facts in expected["generated_outputs_not_tracked"].items():
        check_file_facts(relative_path, facts)
        if (ROOT / ".git").exists():
            result = subprocess.run(["git", "check-ignore", "--quiet", relative_path], cwd=ROOT, check=False)
            require_equal(result.returncode, 0, "%s git ignored" % relative_path)

    confidence = read_tsv(
        RESULTS / "consensus/cell_confidence/cell_consensus_confidence__leiden_nn40_r0p275_exact6.tsv"
    )
    require_columns(
        confidence,
        {
            "cell_index",
            "setting_id",
            "consensus_cluster",
            "consensus_dense_code",
            "consensus_confidence",
            "medoid_cluster",
            "medoid_dense_code",
            "n_runs",
            "vote_C1",
            "vote_C2",
            "vote_C3",
            "vote_C4",
            "vote_C5",
            "vote_C6",
        },
        "generated cell-consensus confidence table",
    )
    labels_95 = read_tsv(RESULTS / "consensus/final_labels/final_consensus_labels_threshold_0p95.tsv")
    require_columns(
        labels_95,
        {
            "cell_index",
            "leiden_consensus_cluster",
            "leiden_consensus_confidence",
            "leiden_final_label",
            "medoid_cluster",
            "medoid_seed",
            "setting_id",
        },
        "generated final labels threshold 0.95",
    )
    with np.load(RESULTS / "consensus/within_method_pairwise_ari/within_method_pairwise_ari__leiden_nn40_r0p275_exact6.npz") as zf:
        required = {"ari", "mean_ari_per_run", "medoid_idx", "medoid_seed", "n_runs", "n_cells"}
        missing = sorted(required.difference(zf.files))
        if missing:
            raise SystemExit("generated within-method ARI NPZ missing arrays: %r" % missing)
        require_equal(int(np.asarray(zf["n_runs"]).reshape(-1)[0]), 983, "generated within-method ARI n_runs")
        require_equal(int(np.asarray(zf["n_cells"]).reshape(-1)[0]), 121894, "generated within-method ARI n_cells")
        require_equal(len(np.asarray(zf["ari"])), 482653, "generated within-method ARI vector length")


def check_gitignore(expected: dict[str, Any]) -> None:
    if not (ROOT / ".git").exists():
        return
    for relative_path in expected["gitignored_paths_to_verify"]:
        result = subprocess.run(["git", "check-ignore", "--quiet", relative_path], cwd=ROOT, check=False)
        require_equal(result.returncode, 0, "%s git ignored" % relative_path)


def check_public_text_hygiene(expected: dict[str, Any]) -> None:
    forbidden = [
        "/Users/",
        "GeneSPARbiowulf",
        "seed077",
        "BioBasis50",
        "drop C36",
        "DROPPED_COMPONENT_1BASED = 36",
    ]
    local_data_path_patterns = [
        r"(^|[\s\"'=])(\./|\.\./)?data/",
        r"(^|[\s\"'=])/data/",
    ]
    paths = set(expected["tracked_inputs"]) | set(expected["tracked_outputs"]) | {
        "pipeline/step12_hlca_leiden_consensus/README.md",
        "results/step12_hlca_leiden_consensus/README.md",
        "results/step12_hlca_leiden_consensus/expected_outputs.json",
    }
    paths.discard("pipeline/step12_hlca_leiden_consensus/scripts/check_step12_hlca_leiden_consensus.py")
    for relative_path in sorted(paths):
        path = ROOT / relative_path
        if path.suffix not in {".json", ".md", ".tsv", ".txt", ".sh", ".py"}:
            continue
        text = path.read_text(errors="replace")
        for token in forbidden:
            if token in text:
                raise SystemExit("Forbidden public token %r in %s" % (token, relative_path))
        for pattern in local_data_path_patterns:
            if re.search(pattern, text):
                raise SystemExit("Forbidden local data path pattern %r in %s" % (pattern, relative_path))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-generated", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    require_equal(expected["step"], "step12_hlca_leiden_consensus", "step")
    for section in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[section].items():
            check_file_facts(relative_path, facts)
    check_step11_handoff(expected)
    check_threading_contract(expected)
    check_tracked_output_schemas()
    check_seed_outcomes(expected)
    check_pairwise_ari(expected)
    check_consensus(expected)
    check_gitignore(expected)
    if args.check_generated:
        check_generated_outputs(expected)
    check_public_text_hygiene(expected)
    print("Step12 HLCA Leiden-consensus checks passed.")


if __name__ == "__main__":
    main()
