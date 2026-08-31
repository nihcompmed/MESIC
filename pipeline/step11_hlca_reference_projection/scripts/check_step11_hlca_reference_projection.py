#!/usr/bin/env python3
"""Validate Step11 HLCA reference-projection and precompute metadata."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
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
    require_equal(params["n_neighbors_values"], [10, 15, 20, 30, 40, 60], "precompute neighbors")
    require_equal(params["metric"], "euclidean", "precompute metric")
    require_equal(params["weight_mode"], "exp_distance_median_scale", "precompute weight mode")
    require_equal(params["max_n_neighbors"], 60, "precompute max neighbors")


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


def check_precompute_outputs(expected: dict[str, Any], sample_tag: str) -> None:
    generated = expected["generated_outputs_not_tracked"]["precompute_outputs"]
    key = "nfull" if sample_tag == "nfull" else sample_tag
    if key not in generated:
        raise SystemExit("No expected precompute manifest for sample tag %r" % sample_tag)
    for relative_path, facts in generated[key].items():
        path = ROOT / relative_path
        if not path.exists() or path.stat().st_size == 0:
            raise SystemExit("Missing/empty generated precompute output: %s" % relative_path)
        if "sha256" in facts:
            require_equal(sha256_file(path), facts["sha256"], "%s sha256" % relative_path)
        if "rows_including_header" in facts:
            require_equal(line_count(path), facts["rows_including_header"], "%s line count" % relative_path)
        if (ROOT / ".git").exists():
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
