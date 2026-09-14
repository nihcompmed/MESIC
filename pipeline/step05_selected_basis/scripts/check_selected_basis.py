#!/usr/bin/env python
"""Validate generated Step05 selected-basis outputs.

This is a file-contract check, not a refit. It reads the generated Step05
output directory, verifies that the selected fit is the documented
`k50_ls1_seed021_random_normalized` run, checks the canonical NPZ schema, and
confirms that text metadata uses repository-relative paths.

The checker does not read any legacy expected-output manifest under `results/`;
`results/` is generated local output and is not part of the upload contract.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTDIR = ROOT / "results" / "step05_selected_basis"
FORBIDDEN_PATH_TOKENS = ["/data/", "/Users/", "redopipeline", "GeneSPARbiowulf"]
EXPECTED_SELECTED_FIT = "k50_ls1_seed021_random_normalized"
EXPECTED_N_GENES = 21788
EXPECTED_K = 50
EXPECTED_EMBEDDING_DIM = 768
EXPECTED_MEDIAN_CORE_SIZE = "18.0"
EXPECTED_MEDIAN_ENERGY = "0.05057649003181808"
EXPECTED_UPPER_LEFT_DISTANCE = 0.2973104681918632
EXPECTED_CANONICAL_NPZ = "genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz"
REQUIRED_TEXT_OUTPUTS = [
    "selected_basis_metadata.json",
    "selected_basis_model_selection_row.tsv",
    "selected_basis_upper_left_distance_audit.tsv",
    "selected_component_summary.tsv",
    "selected_lambda_sweep_metrics.json",
    "selected_lambda_sweep_metrics.tsv",
    "selected_metadata.json",
]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check_text_has_no_old_paths(path: Path) -> None:
    text = path.read_text(errors="replace")
    bad = [token for token in FORBIDDEN_PATH_TOKENS if token in text]
    if bad:
        raise SystemExit(f"{path} contains old path tokens: {bad}")


def check_npz(path: Path) -> None:
    with np.load(path, allow_pickle=False) as npz:
        expected_shapes = {
            "genes": [EXPECTED_N_GENES],
            "P": [EXPECTED_N_GENES, EXPECTED_K],
            "Z": [EXPECTED_N_GENES, EXPECTED_K],
            "W": [EXPECTED_K, EXPECTED_EMBEDDING_DIM],
            "mean": [EXPECTED_EMBEDDING_DIM],
        }
        expected_dtypes = {
            "genes": "<U25",
            "P": "float32",
            "Z": "float32",
            "W": "float32",
            "mean": "float32",
        }
        missing = [key for key in expected_shapes if key not in npz.files]
        if missing:
            raise SystemExit(f"Canonical basis NPZ is missing arrays: {missing}")

        if set(npz.files) != set(expected_shapes):
            raise SystemExit(f"Unexpected arrays in canonical basis NPZ: {npz.files}")

        for key, expected_shape in expected_shapes.items():
            arr = npz[key]
            if list(arr.shape) != expected_shape:
                raise SystemExit(f"{key} shape mismatch: {arr.shape} != {expected_shape}")
            if str(arr.dtype) != expected_dtypes[key]:
                raise SystemExit(f"{key} dtype mismatch: {arr.dtype} != {expected_dtypes[key]}")
            if key != "genes" and not np.isfinite(arr).all():
                raise SystemExit(f"{key} contains non-finite values")

        if not np.array_equal(npz["P"], npz["Z"]):
            raise SystemExit("P/Z identity check failed")


def main() -> None:
    ap = argparse.ArgumentParser(description="Check Step05 selected-basis outputs.")
    ap.add_argument("--outdir", default=str(DEFAULT_OUTDIR))
    args = ap.parse_args()

    outdir = Path(args.outdir)
    canonical = outdir / EXPECTED_CANONICAL_NPZ
    required_paths = [canonical] + [outdir / name for name in REQUIRED_TEXT_OUTPUTS]
    for path in required_paths:
        if not path.exists():
            raise SystemExit(f"Missing generated Step05 output: {path}")
        if path.suffix in {".json", ".tsv", ".txt"}:
            check_text_has_no_old_paths(path)

    check_npz(canonical)

    metadata = json.loads((outdir / "selected_basis_metadata.json").read_text())
    if metadata["selected_fit_tag"] != EXPECTED_SELECTED_FIT:
        raise SystemExit("Selected fit tag mismatch")
    if metadata["requested_selected_fit_tag"] != "auto_upper_left":
        raise SystemExit("Unexpected selected-fit request mode")
    if metadata["selection_rule"] != "auto_upper_left_random_initialized_rosspca":
        raise SystemExit("Unexpected selection rule")
    if metadata["k"] != EXPECTED_K:
        raise SystemExit("Selected basis k mismatch")
    if metadata["n_genes"] != EXPECTED_N_GENES:
        raise SystemExit("Selected basis n_genes mismatch")
    if metadata["embedding_dim"] != EXPECTED_EMBEDDING_DIM:
        raise SystemExit("Selected basis embedding_dim mismatch")
    if metadata["W_orientation"] != "component_by_embedding_dimension":
        raise SystemExit("Unexpected W orientation")
    if abs(metadata["upper_left_distance_plot_normalized"] - EXPECTED_UPPER_LEFT_DISTANCE) > 1e-12:
        raise SystemExit("Selected upper-left distance changed")

    selection_rows = read_tsv(outdir / "selected_basis_model_selection_row.tsv")
    if len(selection_rows) != 1:
        raise SystemExit("Selected model-selection row table should contain exactly one row")
    row = selection_rows[0]
    if row["fit_tag"] != EXPECTED_SELECTED_FIT:
        raise SystemExit("Selected model-selection row has the wrong fit tag")
    if row["lambda_score"] != "1.0" or row["lambda_ortho"] != "0.1":
        raise SystemExit("Selected model-selection row has unexpected lambdas")
    if row["init"] != "random_normalized" or row["seed"] != "21":
        raise SystemExit("Selected model-selection row has unexpected init/seed")
    if row["median_core_size"] != EXPECTED_MEDIAN_CORE_SIZE:
        raise SystemExit("Selected median core size changed")
    if row["median_energy_retained"] != EXPECTED_MEDIAN_ENERGY:
        raise SystemExit("Selected median energy retained changed")

    audit_rows = read_tsv(outdir / "selected_basis_upper_left_distance_audit.tsv")
    if len(audit_rows) != 400:
        raise SystemExit("Upper-left audit should contain the 400 random-initialized candidates")
    if audit_rows[0]["fit_tag"] != EXPECTED_SELECTED_FIT:
        raise SystemExit("Selected fit is not first in upper-left distance audit")
    component_rows = read_tsv(outdir / "selected_component_summary.tsv")
    if len(component_rows) != EXPECTED_K:
        raise SystemExit("Selected component summary should contain one row per component")

    print(
        json.dumps(
            {
                "status": "ok",
                "outdir": str(outdir),
                "selected_fit_tag": EXPECTED_SELECTED_FIT,
                "n_genes": metadata["n_genes"],
                "k": metadata["k"],
                "embedding_dim": metadata["embedding_dim"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
