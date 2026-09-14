#!/usr/bin/env python
"""Validate the Step03 Horn selected-dimension record.

This is a file-contract check, not a rerun of Horn analysis. It reads the
Step03 JSON and TSV summaries, checks that they agree, and verifies the
expected historical decision values:

    k = 50
    d80 = 43
    d90 = 99
    n_perm = 200
    percentile = 95

With `--require-npz`, it also checks that the generated local summary NPZ is
present and has permutation IDs exactly `0..n_perm-1`. The summary NPZ is not
the downstream decision record; it is a generated array artifact used to audit
the spectra behind the generated JSON/TSV decision.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_HORN_JSON = (
    REPO_ROOT
    / "results"
    / "step03_horn_parallel_analysis"
    / "summary"
    / "pubmedbert_clean_n21788_horn_result.json"
)


def parse_args():
    ap = argparse.ArgumentParser(description="Validate the Step03 Horn result summary.")
    ap.add_argument("--json", default=os.environ.get("HORN_JSON", str(DEFAULT_HORN_JSON)))
    ap.add_argument("--expected-k", type=int, default=50)
    ap.add_argument("--expected-d80", type=int, default=43)
    ap.add_argument("--expected-d90", type=int, default=99)
    ap.add_argument(
        "--expected-n-perm",
        type=int,
        default=int(os.environ.get("HORN_N_PERM", "200")),
    )
    ap.add_argument(
        "--expected-percentile",
        type=float,
        default=float(os.environ.get("HORN_PERCENTILE", "95")),
    )
    ap.add_argument("--require-npz", action="store_true")
    return ap.parse_args()


def load_tsv_row(path: Path) -> dict[str, str]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 1:
        raise SystemExit(f"Expected exactly one row in {path}, found {len(rows)}")
    return rows[0]


def main():
    args = parse_args()
    horn_json = Path(args.json)
    horn_tsv = horn_json.with_suffix(".tsv")
    horn_npz = horn_json.with_suffix(".npz")
    if not horn_json.exists():
        raise SystemExit(f"Missing Horn JSON: {horn_json}")
    if not horn_tsv.exists():
        raise SystemExit(f"Missing Horn TSV: {horn_tsv}")

    with horn_json.open() as f:
        result = json.load(f)

    tsv_row = load_tsv_row(horn_tsv)
    for key in ("model", "embedding_path", "embedding_key", "k", "d80", "d90"):
        if str(result[key]) != tsv_row[key]:
            raise SystemExit(
                f"Horn JSON/TSV mismatch for {key}: {result[key]} != {tsv_row[key]}"
            )

    if result["k"] != args.expected_k:
        raise SystemExit(f"Unexpected Horn k: {result['k']} != {args.expected_k}")
    if result["d80"] != args.expected_d80:
        raise SystemExit(f"Unexpected d80: {result['d80']} != {args.expected_d80}")
    if result["d90"] != args.expected_d90:
        raise SystemExit(f"Unexpected d90: {result['d90']} != {args.expected_d90}")
    if result["n_perm"] != args.expected_n_perm:
        raise SystemExit(f"Unexpected n_perm: {result['n_perm']} != {args.expected_n_perm}")
    if float(result["percentile"]) != args.expected_percentile:
        raise SystemExit(
            f"Unexpected percentile: {result['percentile']} != {args.expected_percentile}"
        )

    if not horn_npz.exists():
        if args.require_npz:
            raise SystemExit(f"Missing Horn NPZ: {horn_npz}")
    else:
        z = np.load(horn_npz, allow_pickle=True)
        perm_ids = z["perm_ids"].astype(int)
        if result["n_perm"] != len(perm_ids):
            raise SystemExit("Horn JSON n_perm does not match NPZ perm_ids length.")
        if result["k"] < 1 or result["k"] > len(z["real_eigs"]):
            raise SystemExit(f"Implausible Horn k: {result['k']}")
        expected_perm_ids = np.arange(args.expected_n_perm, dtype=int)
        if not np.array_equal(perm_ids, expected_perm_ids):
            raise SystemExit("Horn NPZ permutation IDs are not exactly 0..n_perm-1.")

    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
