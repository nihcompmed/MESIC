#!/usr/bin/env python3
"""Validate Step12 HLCA Leiden sweep and consensus outputs."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[3]
RESULTS = ROOT / "results" / "step12_hlca_leiden_consensus"
EXPECTED_OUTPUTS = RESULTS / "expected_outputs.json"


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


def check_gitignore(expected: dict[str, Any]) -> None:
    if not (ROOT / ".git").exists():
        return
    for relative_path in expected["gitignored_paths_to_verify"]:
        result = subprocess.run(["git", "check-ignore", "--quiet", relative_path], cwd=ROOT, check=False)
        require_equal(result.returncode, 0, "%s git ignored" % relative_path)


def check_public_text_hygiene(expected: dict[str, Any]) -> None:
    forbidden = [
        "/Users/",
        "/data/",
        "GeneSPARbiowulf",
        "seed077",
        "BioBasis50",
        "drop C36",
        "DROPPED_COMPONENT_1BASED = 36",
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
