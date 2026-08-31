#!/usr/bin/env python3
"""Validate Step10 cardiomyocyte outlier outputs."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path
from typing import Any


ROOT = Path(__file__).resolve().parents[3]
RESULTS = ROOT / "results" / "step10_cardiomyocyte_outliers"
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


def check_mahalanobis(expected: dict[str, Any]) -> None:
    summary = json.loads((RESULTS / "global_ledoitwolf_mahalanobis_drop_zero_core/run_metadata.json").read_text())
    invariants = expected["mahalanobis_invariants"]
    for key, value in invariants.items():
        observed = summary[key]
        if isinstance(value, float):
            require_close(float(observed), value, "mahalanobis %s" % key, tolerance=1e-10)
        else:
            require_equal(observed, value, "mahalanobis %s" % key)

    top_rows = read_tsv(RESULTS / "global_ledoitwolf_mahalanobis_drop_zero_core/global_top1pct_cells.tsv")
    require_equal(len(top_rows), invariants["top_n"], "top1 cell rows")
    require_equal(top_rows[0]["cell_id"], expected["top1_first_cell_id"], "top-ranked cell")
    require_equal(top_rows[0]["global_mahalanobis_rank"], "1", "top-ranked cell rank")

    enrich = read_tsv(RESULTS / "global_ledoitwolf_mahalanobis_drop_zero_core/global_top1pct_label_enrichment.tsv")
    cmx1 = next(row for row in enrich if row["label_type"] == "SubCluster" and row["label"] == "CM-X1")
    require_equal(int(cmx1["top_label_n"]), expected["cmx1_top_label_n"], "CM-X1 top count")
    hcm = next(row for row in enrich if row["label_type"] == "disease" and row["label"] == "HCM")
    require_equal(int(hcm["top_label_n"]), expected["hcm_top_label_n"], "HCM top count")


def check_elasticnet(expected: dict[str, Any]) -> None:
    summary_rows = read_tsv(
        RESULTS
        / "outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_selected_model_summary.tsv"
    )
    require_equal(len(summary_rows), 1, "selected model summary rows")
    row = summary_rows[0]
    invariants = expected["elasticnet_invariants"]
    for key, value in invariants.items():
        if isinstance(value, float):
            require_close(float(row[key]), value, "elasticnet %s" % key, tolerance=1e-10)
        elif isinstance(value, bool):
            require_equal(row[key], str(value), "elasticnet %s" % key)
        else:
            require_equal(type(value)(row[key]), value, "elasticnet %s" % key)
    coef_rows = read_tsv(
        RESULTS
        / "outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_selected_final_coefficients.tsv"
    )
    require_equal(len(coef_rows), 49, "final coefficient rows")
    top = coef_rows[0]
    require_equal(int(top["component_1based"]), expected["top_coefficient_component_1based"], "top coefficient component")


def check_generated_outputs(expected: dict[str, Any]) -> None:
    for relative_path, facts in expected["generated_outputs_not_tracked"].items():
        check_file_facts(relative_path, facts)
        if (ROOT / ".git").exists():
            result = subprocess.run(["git", "check-ignore", "--quiet", relative_path], cwd=ROOT, check=False)
            require_equal(result.returncode, 0, "%s git ignored" % relative_path)


def check_public_text_hygiene(expected: dict[str, Any]) -> None:
    forbidden = [
        "/Users/",
        "/data/",
        "GeneSPARbiowulf",
        "redopipeline",
        "seed077",
        "drop C36",
        "DROPPED_COMPONENT_1BASED = 36",
    ]
    paths = set(expected["tracked_inputs"]) | set(expected["tracked_outputs"]) | {
        "pipeline/step10_cardiomyocyte_outliers/README.md",
        "pipeline/step10_cardiomyocyte_outliers/run_step10_cardiomyocyte_outliers.sh",
        "pipeline/step10_cardiomyocyte_outliers/run_step10_mahalanobis.sh",
        "pipeline/step10_cardiomyocyte_outliers/run_step10_outlier_elasticnet.sh",
        "pipeline/step10_cardiomyocyte_outliers/plot_step10_cardiomyocyte_outliers.sh",
        "pipeline/step10_cardiomyocyte_outliers/scripts/compute_cardiomyocyte_mahalanobis.py",
        "pipeline/step10_cardiomyocyte_outliers/scripts/sweep_outlier_elasticnet.py",
        "pipeline/step10_cardiomyocyte_outliers/scripts/plot_cardiomyocyte_outlier_summary.py",
        "results/step10_cardiomyocyte_outliers/README.md",
        "results/step10_cardiomyocyte_outliers/expected_outputs.json",
    }
    paths.discard("pipeline/step10_cardiomyocyte_outliers/scripts/check_step10_cardiomyocyte_outliers.py")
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
    require_equal(expected["step"], "step10_cardiomyocyte_outliers", "step")
    for section in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[section].items():
            check_file_facts(relative_path, facts)
    check_mahalanobis(expected)
    check_elasticnet(expected)
    if args.check_generated:
        check_generated_outputs(expected)
    check_public_text_hygiene(expected)
    print("Step10 cardiomyocyte outlier checks passed.")


if __name__ == "__main__":
    main()
