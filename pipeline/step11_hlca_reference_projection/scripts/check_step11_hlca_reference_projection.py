#!/usr/bin/env python3
"""Validate the Step11 HLCA reference-projection reproducibility contract.

Inputs:
    ``results/step11_hlca_reference_projection/expected_outputs.json`` is the
    durable manifest for tracked Step11 files. The tracked audit JSON is checked
    against the reference invariants copied from Step09. Optional checks can
    also open the ignored Step09 reference NPZ and ignored Step11 precompute
    caches when those generated artifacts exist locally.

Outputs:
    This script prints a pass message or raises ``SystemExit`` with the first
    failed contract check. It validates files only; it does not generate the
    Step09 reference matrix, Step11 graph caches, or Leiden results.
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
RESULTS = ROOT / "results" / "step11_hlca_reference_projection"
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


def require_close(observed: float, expected: float, label: str, tolerance: float = 1e-9) -> None:
    if abs(observed - expected) > tolerance:
        raise SystemExit("%s: observed %.17g, expected %.17g" % (label, observed, expected))


def scalar_int_from_npz(zf: np.lib.npyio.NpzFile, key: str) -> int:
    return int(np.asarray(zf[key]).reshape(-1)[0])


def scalar_str_from_npz(zf: np.lib.npyio.NpzFile, key: str) -> str:
    return str(np.asarray(zf[key]).reshape(-1)[0])


def check_file_facts(relative_path: str, facts: dict[str, Any]) -> None:
    path = ROOT / relative_path
    if not path.exists():
        raise SystemExit("Missing expected file: %s" % relative_path)
    require_equal(path.stat().st_size, facts["bytes"], "%s bytes" % relative_path)
    require_equal(sha256_file(path), facts["sha256"], "%s sha256" % relative_path)
    if "rows_including_header" in facts:
        require_equal(line_count(path), facts["rows_including_header"], "%s line count" % relative_path)


def check_step09_handoff(expected: dict[str, Any]) -> None:
    audit = json.loads((RESULTS / "hlca_reference_matrix_audit.json").read_text())
    require_equal(audit["step"], "step11_hlca_reference_projection", "audit step")

    invariants = expected["reference_invariants"]
    observed = audit["reference_invariants"]
    for key, value in invariants.items():
        require_equal(observed[key], value, "reference invariant %s" % key)

    npz_facts = audit["reference_npz"]
    require_equal(npz_facts["tracked_by_git"], False, "reference NPZ tracked flag")
    require_equal(npz_facts["matrix_key_for_graphs"], "X_leiden", "reference matrix key")
    require_equal(npz_facts["arrays"]["X_leiden"]["shape"], [121894, 49], "X_leiden shape")
    require_equal(npz_facts["arrays"]["X_leiden"]["dtype"], "float32", "X_leiden dtype")
    require_close(npz_facts["arrays"]["X_leiden"]["min"], -6.509289741516113, "X_leiden min")
    require_close(npz_facts["arrays"]["X_leiden"]["max"], 7.09758186340332, "X_leiden max")
    require_equal(npz_facts["arrays"]["matched_genes"]["shape"], [17522], "matched gene count")

    params = audit["graph_precompute_parameters"]
    require_equal(params["n_neighbors_values"], [10, 15, 20, 30, 40], "precompute neighbors")
    require_equal(params["metric"], "euclidean", "precompute metric")
    require_equal(params["weight_mode"], "exp_distance_median_scale", "precompute weight mode")
    require_equal(params["max_n_neighbors"], 40, "precompute max neighbors")
    require_equal(
        params["threading"]["clean_wrapper_defaults"],
        {
            "STEP11_THREADS": 16,
            "N_JOBS": 16,
            "LOKY_MAX_CPU_COUNT": 16,
            "OMP_NUM_THREADS": 1,
            "MKL_NUM_THREADS": 1,
            "OPENBLAS_NUM_THREADS": 1,
            "swarm_threads": 16,
        },
        "precompute clean-wrapper threading",
    )
    require_equal(
        params["threading"]["historical_biowulf_standard_if_sourced_before_wrapper"],
        {
            "STEP11_THREADS": 16,
            "N_JOBS": 16,
            "LOKY_MAX_CPU_COUNT": 16,
            "OMP_NUM_THREADS": 4,
            "MKL_NUM_THREADS": 1,
            "OPENBLAS_NUM_THREADS": 1,
            "swarm_threads": 16,
        },
        "precompute historical Biowulf-standard threading",
    )


def check_reference_npz(expected: dict[str, Any]) -> None:
    npz_info = expected["generated_outputs_not_tracked"]["reference_npz"]
    path = ROOT / npz_info["path"]
    if not path.exists():
        raise SystemExit("Missing generated Step09 HLCA reference NPZ: %s" % npz_info["path"])
    require_equal(path.stat().st_size, npz_info["bytes"], "reference NPZ bytes")
    require_equal(sha256_file(path), npz_info["sha256"], "reference NPZ sha256")
    with np.load(path, allow_pickle=True) as zf:
        x = zf["X_leiden"]
        z = zf["Z_cell"]
        require_equal(list(x.shape), [121894, 49], "reference X_leiden shape")
        require_equal(str(x.dtype), "float32", "reference X_leiden dtype")
        require_equal(list(z.shape), [121894, 49], "reference Z_cell shape")
        require_equal(int(np.asarray(zf["retained_n_components"]).reshape(-1)[0]), 49, "retained components")
        require_equal(np.asarray(zf["dropped_component_1based"], dtype=int).tolist(), [25], "dropped components")


def check_git_ignored(relative_path: str) -> None:
    if (ROOT / ".git").exists():
        result = subprocess.run(["git", "check-ignore", "--quiet", relative_path], cwd=ROOT, check=False)
        require_equal(result.returncode, 0, "%s git ignored" % relative_path)


def require_positive_int_string(value: object, label: str) -> None:
    try:
        parsed = int(str(value))
    except ValueError as exc:
        raise SystemExit("%s must be an integer-like string, got %r" % (label, value)) from exc
    if parsed <= 0:
        raise SystemExit("%s must be positive, got %r" % (label, value))


def parse_json_scalar(zf: np.lib.npyio.NpzFile, key: str, label: str) -> dict[str, Any]:
    try:
        return json.loads(scalar_str_from_npz(zf, key))
    except json.JSONDecodeError as exc:
        raise SystemExit("%s metadata_json is not valid JSON" % label) from exc


def check_neighbor_cache(
    relative_path: str,
    run_summary: dict[str, Any],
    expected: dict[str, Any],
) -> tuple[np.ndarray, np.ndarray]:
    path = ROOT / relative_path
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit("Missing/empty generated neighbor cache: %s" % relative_path)
    check_git_ignored(relative_path)
    with np.load(path, allow_pickle=True) as zf:
        required = {
            "indices",
            "distances",
            "cell_ids",
            "row_index_in_full_z",
            "n_full_cells",
            "n_cells",
            "n_features",
            "max_n_neighbors",
            "metric",
        }
        missing = sorted(required.difference(zf.files))
        if missing:
            raise SystemExit("Neighbor cache %s missing required arrays: %s" % (relative_path, missing))
        indices = np.asarray(zf["indices"], dtype=np.int32)
        distances = np.asarray(zf["distances"], dtype=np.float32)
        cell_ids = np.asarray(zf["cell_ids"]).astype(str)
        row_index = np.asarray(zf["row_index_in_full_z"], dtype=np.int64)

        n_cells = int(run_summary["n_cells"])
        max_nn = max(int(x) for x in run_summary["n_neighbors_values"])
        require_equal(list(indices.shape), [n_cells, max_nn], "%s indices shape" % relative_path)
        require_equal(list(distances.shape), [n_cells, max_nn], "%s distances shape" % relative_path)
        require_equal(list(cell_ids.shape), [n_cells], "%s cell_ids shape" % relative_path)
        require_equal(list(row_index.shape), [n_cells], "%s row_index_in_full_z shape" % relative_path)
        require_equal(scalar_int_from_npz(zf, "n_cells"), n_cells, "%s n_cells" % relative_path)
        require_equal(
            scalar_int_from_npz(zf, "n_full_cells"),
            expected["reference_invariants"]["n_cells"],
            "%s n_full_cells" % relative_path,
        )
        require_equal(
            scalar_int_from_npz(zf, "n_features"),
            expected["reference_invariants"]["retained_n_components"],
            "%s n_features" % relative_path,
        )
        require_equal(scalar_int_from_npz(zf, "max_n_neighbors"), max_nn, "%s max_n_neighbors" % relative_path)
        require_equal(scalar_str_from_npz(zf, "metric"), run_summary["metric"], "%s metric" % relative_path)
        if np.any(indices < 0) or np.any(indices >= n_cells):
            raise SystemExit("Neighbor cache %s contains out-of-range indices" % relative_path)
        if not np.isfinite(distances).all() or np.any(distances < 0):
            raise SystemExit("Neighbor cache %s contains invalid distances" % relative_path)
    return cell_ids, row_index


def check_affinity_and_edges(
    affinity_relative_path: str,
    edge_relative_path: str,
    row: dict[str, Any],
    run_summary: dict[str, Any],
    expected: dict[str, Any],
    cell_ids: np.ndarray,
    row_index: np.ndarray,
) -> None:
    from scipy import sparse

    n_cells = int(run_summary["n_cells"])
    graph = sparse.load_npz(ROOT / affinity_relative_path)
    require_equal(list(graph.shape), [n_cells, n_cells], "%s shape" % affinity_relative_path)
    require_equal(str(graph.dtype), "float32", "%s dtype" % affinity_relative_path)
    if graph.nnz == 0:
        raise SystemExit("Affinity cache %s is empty" % affinity_relative_path)

    with np.load(ROOT / edge_relative_path, allow_pickle=True) as zf:
        required = {"edges", "weights", "cell_ids", "row_index_in_full_z", "n_vertices", "metadata_json"}
        missing = sorted(required.difference(zf.files))
        if missing:
            raise SystemExit("Edge cache %s missing required arrays: %s" % (edge_relative_path, missing))
        edges = np.asarray(zf["edges"])
        weights = np.asarray(zf["weights"], dtype=np.float32)
        require_equal(edges.ndim, 2, "%s edges ndim" % edge_relative_path)
        require_equal(edges.shape[1], 2, "%s edges columns" % edge_relative_path)
        require_equal(list(weights.shape), [edges.shape[0]], "%s weights shape" % edge_relative_path)
        require_equal(scalar_int_from_npz(zf, "n_vertices"), n_cells, "%s n_vertices" % edge_relative_path)
        require_equal(
            np.asarray(zf["cell_ids"]).astype(str).tolist(),
            cell_ids.astype(str).tolist(),
            "%s cell_ids" % edge_relative_path,
        )
        require_equal(
            np.asarray(zf["row_index_in_full_z"], dtype=np.int64).tolist(),
            row_index.astype(np.int64).tolist(),
            "%s row_index_in_full_z" % edge_relative_path,
        )
        if edges.size and (np.any(edges < 0) or np.any(edges >= n_cells)):
            raise SystemExit("Edge cache %s contains out-of-range vertices" % edge_relative_path)
        if not np.isfinite(weights).all() or np.any(weights <= 0):
            raise SystemExit("Edge cache %s contains invalid weights" % edge_relative_path)
        metadata = parse_json_scalar(zf, "metadata_json", edge_relative_path)

    n_edges = int(graph.nnz // 2)
    require_equal(edges.shape[0], n_edges, "%s edge count" % edge_relative_path)
    require_equal(metadata.get("n_neighbors"), row["n_neighbors"], "%s metadata n_neighbors" % edge_relative_path)
    require_equal(metadata.get("n_vertices"), n_cells, "%s metadata n_vertices" % edge_relative_path)
    require_equal(metadata.get("n_edges_undirected"), n_edges, "%s metadata edge count" % edge_relative_path)
    require_equal(metadata.get("metric"), run_summary["metric"], "%s metadata metric" % edge_relative_path)
    require_equal(metadata.get("weight_mode"), run_summary["weight_mode"], "%s metadata weight_mode" % edge_relative_path)
    require_equal(metadata.get("input_matrix_key"), "X_leiden", "%s metadata input_matrix_key" % edge_relative_path)
    require_equal(
        metadata.get("retained_n_components"),
        expected["reference_invariants"]["retained_n_components"],
        "%s metadata retained_n_components" % edge_relative_path,
    )
    require_equal(
        metadata.get("dropped_component_1based"),
        expected["reference_invariants"]["dropped_component_1based"],
        "%s metadata dropped_component_1based" % edge_relative_path,
    )


def check_precompute_outputs(expected: dict[str, Any], sample_tag: str) -> None:
    audit = json.loads((RESULTS / "hlca_reference_matrix_audit.json").read_text())
    graph_params = audit["graph_precompute_parameters"]
    generated = expected["generated_outputs_not_tracked"]["precompute_outputs"]
    key = "nfull" if sample_tag == "nfull" else sample_tag
    for relative_path, facts in generated.get(key, {}).items():
        path = ROOT / relative_path
        if not path.exists() or path.stat().st_size == 0:
            raise SystemExit("Missing/empty generated precompute output: %s" % relative_path)
        if "sha256" in facts:
            require_equal(sha256_file(path), facts["sha256"], "%s sha256" % relative_path)
        if "rows_including_header" in facts:
            require_equal(line_count(path), facts["rows_including_header"], "%s line count" % relative_path)
        check_git_ignored(relative_path)

    run_summary_path = "results/step11_hlca_reference_projection/precompute/summary/run_summary_%s.json" % key
    summary_tsv_path = "results/step11_hlca_reference_projection/precompute/summary/leiden_precompute_summary_%s.tsv" % key
    for relative_path in [run_summary_path, summary_tsv_path]:
        path = ROOT / relative_path
        if not path.exists() or path.stat().st_size == 0:
            raise SystemExit("Missing/empty generated precompute summary: %s" % relative_path)
        check_git_ignored(relative_path)

    run_summary = json.loads((ROOT / run_summary_path).read_text())
    require_equal(run_summary["step"], "step11_hlca_reference_projection", "precompute run_summary step")
    require_equal(run_summary["operation"], "precompute_hlca_reference_graphs", "precompute run_summary operation")
    require_equal(run_summary["sample_tag"], key, "precompute sample_tag")
    require_equal(run_summary["metric"], graph_params["metric"], "precompute metric")
    require_equal(run_summary["weight_mode"], graph_params["weight_mode"], "precompute weight mode")
    require_equal(
        run_summary["n_features"],
        expected["reference_invariants"]["retained_n_components"],
        "precompute n_features",
    )
    if key == "nfull":
        require_equal(
            run_summary["n_cells"],
            expected["reference_invariants"]["n_cells"],
            "precompute nfull cell count",
        )
        require_equal(
            run_summary["n_neighbors_values"],
            graph_params["n_neighbors_values"],
            "precompute nfull n_neighbors_values",
        )
    require_equal(run_summary["input"]["matrix_key"], "X_leiden", "precompute input matrix_key")
    threading = run_summary.get("threading")
    if not isinstance(threading, dict):
        raise SystemExit("Precompute run_summary is missing the threading block")
    for thread_key in [
        "n_jobs",
        "STEP11_THREADS",
        "LOKY_MAX_CPU_COUNT",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
    ]:
        if thread_key not in threading:
            raise SystemExit("Precompute threading block is missing %s" % thread_key)
        require_positive_int_string(threading[thread_key], "precompute threading %s" % thread_key)
    require_equal(int(threading["n_jobs"]), int(threading["STEP11_THREADS"]), "precompute n_jobs vs STEP11_THREADS")
    require_equal(
        run_summary["input"]["dropped_component_1based"],
        expected["reference_invariants"]["dropped_component_1based"],
        "precompute input dropped_component_1based",
    )

    cell_ids, row_index = check_neighbor_cache(run_summary["neighbor_cache"], run_summary, expected)
    rows = read_tsv(ROOT / summary_tsv_path)
    require_equal(len(rows), len(run_summary["outputs"]), "precompute summary row count")
    for row, tsv_row in zip(run_summary["outputs"], rows):
        nn = int(row["n_neighbors"])
        require_equal(int(tsv_row["n_neighbors"]), nn, "precompute TSV n_neighbors")
        require_equal(row["affinity_npz"], tsv_row["affinity_npz"], "precompute TSV affinity path")
        require_equal(row["igraph_edges_npz"], tsv_row["igraph_edges_npz"], "precompute TSV edge path")
        for relative_path in [row["affinity_npz"], row["igraph_edges_npz"]]:
            path = ROOT / relative_path
            if not path.exists() or path.stat().st_size == 0:
                raise SystemExit("Missing/empty generated precompute output: %s" % relative_path)
            check_git_ignored(relative_path)
        check_affinity_and_edges(
            affinity_relative_path=row["affinity_npz"],
            edge_relative_path=row["igraph_edges_npz"],
            row=row,
            run_summary=run_summary,
            expected=expected,
            cell_ids=cell_ids,
            row_index=row_index,
        )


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
        "pipeline/step11_hlca_reference_projection/README.md",
        "pipeline/step11_hlca_reference_projection/run_step11_audit.sh",
        "pipeline/step11_hlca_reference_projection/run_step11_hlca_reference_projection.sh",
        "pipeline/step11_hlca_reference_projection/run_step11_precompute_graphs.sh",
        "pipeline/step11_hlca_reference_projection/submit_step11_precompute_graphs.sh",
        "pipeline/step11_hlca_reference_projection/scripts/write_hlca_reference_audit.py",
        "pipeline/step11_hlca_reference_projection/scripts/precompute_hlca_reference_graphs.py",
        "results/step11_hlca_reference_projection/README.md",
        "results/step11_hlca_reference_projection/expected_outputs.json",
    }
    paths.discard("pipeline/step11_hlca_reference_projection/scripts/check_step11_hlca_reference_projection.py")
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


def check_gitignore(expected: dict[str, Any]) -> None:
    if not (ROOT / ".git").exists():
        return
    for relative_path in expected["gitignored_paths_to_verify"]:
        result = subprocess.run(["git", "check-ignore", "--quiet", relative_path], cwd=ROOT, check=False)
        require_equal(result.returncode, 0, "%s git ignored" % relative_path)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-reference-npz", action="store_true")
    parser.add_argument("--check-precompute", action="store_true")
    parser.add_argument("--sample-tag", default="nfull")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    require_equal(expected["step"], "step11_hlca_reference_projection", "step")
    for section in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[section].items():
            check_file_facts(relative_path, facts)
    check_step09_handoff(expected)
    check_gitignore(expected)
    if args.check_reference_npz:
        check_reference_npz(expected)
    if args.check_precompute:
        check_precompute_outputs(expected, args.sample_tag)
    check_public_text_hygiene(expected)
    print("Step11 HLCA reference-projection checks passed.")


if __name__ == "__main__":
    main()
