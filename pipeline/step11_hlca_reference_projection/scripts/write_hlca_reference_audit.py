#!/usr/bin/env python3
"""Write the compact Step11 audit for the HLCA reference handoff.

Inputs:
    1. the Step09-generated Banovich/Kropski HLCA reference NPZ;
    2. the Step09 HLCA projection-summary JSON;
    3. the Step09 component-core-overlap TSV;
    4. the Step09 matched-genes TSV.

Processing:
    The script validates that the reference NPZ contains ``X_leiden``,
    ``Z_cell``, cell IDs, matched genes, and retained/dropped component
    metadata. It then records deterministic file facts, matrix summaries, and
    graph-precompute settings used by Step12.

Outputs:
    The script generates
    ``results/step11_hlca_reference_projection/hlca_reference_matrix_audit.json``.
    It does not precompute KNN graphs or run Leiden clustering.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
STEP09_HLCA = ROOT / "results" / "step09_expression_projection" / "hlca_banovich_kropski"
DEFAULT_REFERENCE_NPZ = STEP09_HLCA / "banovich_newP_corefiltered_for_leiden_precompute.npz"
DEFAULT_STEP09_SUMMARY = STEP09_HLCA / "hlca_banovich_kropski_seed021_corefiltered_projection_summary.json"
DEFAULT_STEP09_OVERLAP = STEP09_HLCA / "hlca_banovich_kropski_seed021_corefiltered_component_core_overlap.tsv"
DEFAULT_STEP09_MATCHED_GENES = STEP09_HLCA / "hlca_banovich_kropski_seed021_corefiltered_matched_genes.tsv"
DEFAULT_OUTPUT = ROOT / "results" / "step11_hlca_reference_projection" / "hlca_reference_matrix_audit.json"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def array_summary(array: np.ndarray) -> dict[str, Any]:
    out: dict[str, Any] = {
        "shape": [int(x) for x in array.shape],
        "dtype": str(array.dtype),
    }
    if np.issubdtype(array.dtype, np.number):
        arr = np.asarray(array)
        out.update(
            {
                "min": float(np.min(arr)),
                "median": float(np.median(arr)),
                "max": float(np.max(arr)),
            }
        )
    return out


def scalar_int(zf: np.lib.npyio.NpzFile, key: str) -> int:
    return int(np.asarray(zf[key]).reshape(-1)[0])


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-npz", type=Path, default=DEFAULT_REFERENCE_NPZ)
    parser.add_argument("--step09-summary", type=Path, default=DEFAULT_STEP09_SUMMARY)
    parser.add_argument("--step09-overlap", type=Path, default=DEFAULT_STEP09_OVERLAP)
    parser.add_argument("--step09-matched-genes", type=Path, default=DEFAULT_STEP09_MATCHED_GENES)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    for path, label in [
        (args.reference_npz, "reference NPZ"),
        (args.step09_summary, "Step09 projection summary"),
        (args.step09_overlap, "Step09 component-overlap TSV"),
        (args.step09_matched_genes, "Step09 matched-genes TSV"),
    ]:
        if not path.exists() or path.stat().st_size == 0:
            raise SystemExit(f"Missing/empty {label}: {path}")

    step09_summary = json.loads(args.step09_summary.read_text())
    with np.load(args.reference_npz, allow_pickle=True) as zf:
        required = {
            "X_leiden",
            "Z_cell",
            "cell_ids",
            "matched_genes",
            "retained_n_components",
            "source_n_components",
            "dropped_component_1based",
            "kept_component_1based",
            "z_standardize_mean",
            "z_standardize_sd",
        }
        missing = sorted(required.difference(zf.files))
        if missing:
            raise SystemExit(f"Reference NPZ missing required keys: {missing}")

        x_leiden = np.asarray(zf["X_leiden"])
        z_cell = np.asarray(zf["Z_cell"])
        cell_ids = np.asarray(zf["cell_ids"]).astype(str)
        matched_genes = np.asarray(zf["matched_genes"]).astype(str)
        retained = scalar_int(zf, "retained_n_components")
        source = scalar_int(zf, "source_n_components")
        dropped = np.asarray(zf["dropped_component_1based"], dtype=np.int32)
        kept = np.asarray(zf["kept_component_1based"], dtype=np.int32)

        if x_leiden.ndim != 2:
            raise SystemExit(f"X_leiden must be 2D, got {x_leiden.shape}")
        if x_leiden.shape != z_cell.shape:
            raise SystemExit(f"X_leiden shape {x_leiden.shape} != Z_cell shape {z_cell.shape}")
        if x_leiden.shape[0] != len(cell_ids):
            raise SystemExit("X_leiden rows do not match cell_ids")
        if x_leiden.shape[1] != retained:
            raise SystemExit("X_leiden columns do not match retained_n_components")
        if len(kept) != retained:
            raise SystemExit("kept_component_1based length does not match retained_n_components")
        if not np.isfinite(x_leiden).all():
            raise SystemExit("X_leiden contains non-finite values")
        if not np.isfinite(z_cell).all():
            raise SystemExit("Z_cell contains non-finite values")

        audit = {
            "step": "step11_hlca_reference_projection",
            "role": "Reference matrix handoff from Step09 plus graph-precompute specification for Step12.",
            "source_step09_projection_summary": str(args.step09_summary.relative_to(ROOT)),
            "source_step09_component_overlap_tsv": str(args.step09_overlap.relative_to(ROOT)),
            "source_step09_matched_genes_tsv": str(args.step09_matched_genes.relative_to(ROOT)),
            "reference_npz": {
                "path": str(args.reference_npz.relative_to(ROOT)),
                "tracked_by_git": False,
                "bytes": args.reference_npz.stat().st_size,
                "sha256": sha256_file(args.reference_npz),
                "matrix_key_for_graphs": "X_leiden",
                "arrays": {
                    "X_leiden": array_summary(x_leiden),
                    "Z_cell": array_summary(z_cell),
                    "cell_ids": array_summary(cell_ids),
                    "matched_genes": array_summary(matched_genes),
                    "z_standardize_mean": array_summary(np.asarray(zf["z_standardize_mean"])),
                    "z_standardize_sd": array_summary(np.asarray(zf["z_standardize_sd"])),
                },
            },
            "reference_invariants": {
                "n_cells": int(x_leiden.shape[0]),
                "n_matched_genes": int(len(matched_genes)),
                "source_n_components": int(source),
                "retained_n_components": int(retained),
                "dropped_component_1based": dropped.astype(int).tolist(),
                "kept_component_1based": kept.astype(int).tolist(),
                "input_format": step09_summary.get("input_format"),
                "match_order": step09_summary.get("match_order"),
                "drop_zero_core_overlap": bool(step09_summary.get("drop_zero_core_overlap")),
                "zero_core_overlap_component_codes": step09_summary.get("zero_core_overlap_component_codes"),
                "n_components_with_sd_lt_1e-6": int(step09_summary.get("n_components_with_sd_lt_1e-6")),
            },
            "graph_precompute_parameters": {
                "input_matrix_key": "X_leiden",
                "metric": "euclidean",
                "weight_mode": "exp_distance_median_scale",
                "n_neighbors_values": [10, 15, 20, 30, 40],
                "max_n_neighbors": 40,
                "sample_tag_for_final_run": "nfull",
                "default_sample_seed": 20260822,
                "threading": {
                    "clean_wrapper_defaults": {
                        "STEP11_THREADS": 16,
                        "N_JOBS": 16,
                        "LOKY_MAX_CPU_COUNT": 16,
                        "OMP_NUM_THREADS": 1,
                        "MKL_NUM_THREADS": 1,
                        "OPENBLAS_NUM_THREADS": 1,
                        "swarm_threads": 16,
                    },
                    "historical_biowulf_standard_if_sourced_before_wrapper": {
                        "STEP11_THREADS": 16,
                        "N_JOBS": 16,
                        "LOKY_MAX_CPU_COUNT": 16,
                        "OMP_NUM_THREADS": 4,
                        "MKL_NUM_THREADS": 1,
                        "OPENBLAS_NUM_THREADS": 1,
                        "swarm_threads": 16,
                    },
                    "actual_run_record": (
                        "Graph-precompute run summaries record the actual "
                        "threading values present during each generated run."
                    ),
                },
            },
            "generated_outputs_not_tracked": {
                "reference_npz": str(args.reference_npz.relative_to(ROOT)),
                "precompute_dir": "results/step11_hlca_reference_projection/precompute/",
            },
            "upload_policy": {
                "track_reference_npz": False,
                "track_precompute_npz": False,
                "track_compact_reference_audit": True,
                "reason": (
                    "The Step09 HLCA reference NPZ and Step11 graph caches are "
                    "regenerated local/HPC artifacts; GitHub tracks the code, "
                    "input manifests, and compact audit."
                ),
            },
        }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(audit, indent=2) + "\n")
    print(args.out)


if __name__ == "__main__":
    main()
