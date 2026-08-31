#!/usr/bin/env python3
"""Validate Step09 projection audit outputs and optional local matrices."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
from typing import Any

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
RESULTS = ROOT / "results" / "step09_expression_projection"
EXPECTED_OUTPUTS = RESULTS / "expected_outputs.json"
EXTERNAL_MANIFEST = ROOT / "external_artifacts" / "step09_expression_projection.json"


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


def check_file_facts(relative_path: str, facts: dict[str, Any]) -> None:
    path = ROOT / relative_path
    if not path.exists():
        raise SystemExit("Missing expected file: %s" % relative_path)
    require_equal(path.stat().st_size, facts["bytes"], "%s bytes" % relative_path)
    require_equal(sha256_file(path), facts["sha256"], "%s sha256" % relative_path)
    if "rows_including_header" in facts:
        require_equal(line_count(path), facts["rows_including_header"], "%s line count" % relative_path)


def check_summary(relative_path: str, invariants: dict[str, Any]) -> None:
    summary = json.loads((ROOT / relative_path).read_text())
    for key, expected in invariants.items():
        require_equal(summary[key], expected, "%s %s" % (relative_path, key))
    generated = summary["generated_npz"]
    require_equal(generated["tracked_by_git"], False, "%s generated tracked flag" % relative_path)
    require_equal(generated["arrays"]["Z_cell"]["shape"], summary["z_shape"], "%s Z shape echo" % relative_path)
    require_equal(
        generated["arrays"]["X_leiden"]["shape"],
        summary["x_standardized_shape"],
        "%s standardized shape echo" % relative_path,
    )


def check_component_overlap(relative_path: str, expected_zero_codes: list[str]) -> None:
    rows = read_tsv(ROOT / relative_path)
    require_equal(len(rows), 50, "%s component rows" % relative_path)
    zero_codes = [row["component_code"] for row in rows if row["zero_matched_core_overlap"] == "True"]
    require_equal(zero_codes, expected_zero_codes, "%s zero-core-overlap components" % relative_path)


def check_match_table(relative_path: str, expected_rows: int, expected_order: str, first_genes: list[str]) -> None:
    rows = read_tsv(ROOT / relative_path)
    require_equal(len(rows), expected_rows, "%s matched rows" % relative_path)
    observed_order = sorted(set(row["match_order"] for row in rows))
    require_equal(observed_order, [expected_order], "%s match order" % relative_path)
    observed_first = [row["gene_symbol"] for row in rows[: len(first_genes)]]
    require_equal(observed_first, first_genes, "%s first matched genes" % relative_path)


def check_generated_npz(relative_path: str, facts: dict[str, Any]) -> None:
    path = ROOT / relative_path
    if not path.exists():
        raise SystemExit("Missing generated local matrix: %s" % relative_path)
    require_equal(path.stat().st_size, facts["bytes"], "%s bytes" % relative_path)
    require_equal(sha256_file(path), facts["sha256"], "%s sha256" % relative_path)
    with np.load(path, allow_pickle=False) as zf:
        for array_name, array_facts in facts["arrays"].items():
            if array_name not in zf.files:
                raise SystemExit("%s missing array %s" % (relative_path, array_name))
            arr = zf[array_name]
            require_equal([int(v) for v in arr.shape], array_facts["shape"], "%s %s shape" % (relative_path, array_name))
            require_equal(str(arr.dtype), array_facts["dtype"], "%s %s dtype" % (relative_path, array_name))


def check_external_inputs(manifest: dict[str, Any]) -> None:
    for artifact_id, facts in manifest["large_inputs"].items():
        relative_path = facts["expected_repo_location"]
        override = os.environ.get(facts.get("override_env_var", ""))
        path = Path(override) if override else ROOT / relative_path
        if not path.exists():
            raise SystemExit(
                "External artifact %s is not present at %s; place it there or set %s"
                % (artifact_id, relative_path, facts.get("override_env_var", "the wrapper env var"))
            )
        require_equal(path.stat().st_size, facts["bytes"], "%s bytes" % artifact_id)
        require_equal(sha256_file(path), facts["sha256"], "%s sha256" % artifact_id)


def check_public_text_hygiene(expected: dict[str, Any]) -> None:
    forbidden = [
        "/Users/",
        "/data/",
        "GeneSPARbiowulf",
        "redopipeline",
        "seed077",
        "step07_annotation",
        "biowulf20260822_task001_banovich_newp_z50_umap_leiden",
    ]
    paths = set(expected["tracked_inputs"]) | set(expected["tracked_outputs"]) | {
        "external_artifacts/README.md",
        "external_artifacts/step09_expression_projection.json",
        "results/step09_expression_projection/expected_outputs.json",
    }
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
    parser.add_argument("--check-external-inputs", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    external = json.loads(EXTERNAL_MANIFEST.read_text())

    require_equal(expected["step"], "step09_expression_projection", "step")
    for section in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[section].items():
            check_file_facts(relative_path, facts)

    for dataset, facts in expected["datasets"].items():
        check_summary(facts["projection_summary_json"], facts["summary_invariants"])
        check_match_table(
            facts["matched_genes_tsv"],
            facts["n_matched_genes"],
            facts["match_order"],
            facts["first_matched_genes"],
        )
        check_component_overlap(facts["component_core_overlap_tsv"], facts["zero_core_overlap_component_codes"])

    if args.check_generated:
        for relative_path, facts in expected["generated_outputs_not_tracked"].items():
            check_generated_npz(relative_path, facts)

    if args.check_external_inputs:
        check_external_inputs(external)

    check_public_text_hygiene(expected)
    print("Step09 expression projection checks passed.")


if __name__ == "__main__":
    main()
