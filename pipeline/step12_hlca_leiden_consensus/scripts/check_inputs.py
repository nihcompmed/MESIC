#!/usr/bin/env python
"""Preflight-check Step12 runtime modules and generated upstream inputs.

Inputs:
    The environment variables exported by ``step12_env.sh`` and, depending on
    ``--stage``, Step11 graph caches and the Step12b Leiden sweep catalog. If
    ``METADATA_NPZ`` or ``Z49_METADATA_TSV`` is explicitly set, the
    corresponding optional metadata source is checked too.

Outputs:
    Status lines on stdout, or ``SystemExit`` if a required module/file/schema
    is missing. This script validates inputs only; it does not generate sweep,
    pairwise-ARI, or consensus outputs.

Role:
    Lightweight guard used before Biowulf submissions for Step12a, Step12d, and
    Step12e.
"""

from __future__ import annotations

import argparse
import json
import importlib
import os
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplconfig"))


def check_module(name: str) -> bool:
    try:
        mod = importlib.import_module(name)
    except Exception as exc:
        print(f"module MISSING: {name}: {exc}")
        return False
    print(f"module OK: {name} {getattr(mod, '__version__', '')}")
    return True


def check_file(label: str, path: str | Path, required: bool = True) -> bool:
    p = Path(path)
    ok = p.exists() and p.stat().st_size > 0
    if ok:
        print(f"{label} OK: {p}")
        return True
    msg = f"{label} missing/empty: {p}"
    if required:
        print(msg)
        return False
    print(f"{msg} (optional)")
    return True


def parse_ints(value: str) -> list[int]:
    vals = [int(x.strip()) for x in value.split(",") if x.strip()]
    if not vals:
        raise SystemExit("No integer values supplied.")
    return sorted(set(vals))


def sample_tag(sample_n: int) -> str:
    return "nfull" if sample_n <= 0 else f"n{sample_n}"


def scalar_int(zf: np.lib.npyio.NpzFile, key: str) -> int:
    return int(np.asarray(zf[key]).reshape(-1)[0])


def scalar_str(zf: np.lib.npyio.NpzFile, key: str) -> str:
    return str(np.asarray(zf[key]).reshape(-1)[0])


def check_step11_audit() -> bool:
    path = ROOT / "results" / "step11_hlca_reference_projection" / "hlca_reference_matrix_audit.json"
    if not check_file("step11_reference_audit", path):
        return False
    audit = json.loads(path.read_text())
    invariants = audit.get("reference_invariants", {})
    params = audit.get("graph_precompute_parameters", {})
    expected = {
        "n_cells": 121894,
        "retained_n_components": 49,
        "dropped_component_1based": [25],
    }
    for key, value in expected.items():
        if invariants.get(key) != value:
            print(f"step11 audit mismatch: {key} observed={invariants.get(key)!r} expected={value!r}")
            return False
    if params.get("metric") != os.environ["METRIC"]:
        print(f"step11 metric mismatch: {params.get('metric')!r} != {os.environ['METRIC']!r}")
        return False
    if params.get("weight_mode") != os.environ["WEIGHT_MODE"]:
        print(f"step11 weight mode mismatch: {params.get('weight_mode')!r} != {os.environ['WEIGHT_MODE']!r}")
        return False
    requested = parse_ints(os.environ["LEIDEN_N_NEIGHBORS"])
    available = params.get("n_neighbors_values", [])
    if not set(requested).issubset(set(available)):
        print("LEIDEN_N_NEIGHBORS is not a subset of the Step11 audited n_neighbors values")
        return False
    print("step11 audit contract OK")
    return True


def check_graph_cache(path: Path, nn: int, tag: str) -> bool:
    if not check_file(f"step11_leiden_graph_nn{nn}", path):
        return False
    with np.load(path, allow_pickle=True) as zf:
        required = {"edges", "weights", "cell_ids", "row_index_in_full_z", "n_vertices", "metadata_json"}
        missing = sorted(required.difference(zf.files))
        if missing:
            print(f"{path} missing arrays: {missing}")
            return False
        n_vertices = scalar_int(zf, "n_vertices")
        if tag == "nfull" and n_vertices != 121894:
            print(f"{path} n_vertices {n_vertices} != 121894")
            return False
        metadata = json.loads(scalar_str(zf, "metadata_json"))
        ok = True
        checks = {
            "n_neighbors": nn,
            "n_vertices": n_vertices,
            "metric": os.environ["METRIC"],
            "weight_mode": os.environ["WEIGHT_MODE"],
            "input_matrix_key": "X_leiden",
            "retained_n_components": 49,
            "dropped_component_1based": [25],
            "sample_tag": tag,
        }
        for key, expected in checks.items():
            observed = metadata.get(key)
            if observed != expected:
                print(f"{path} metadata mismatch for {key}: observed={observed!r} expected={expected!r}")
                ok = False
        return ok


def check_step11_graphs() -> bool:
    tag = sample_tag(int(os.environ.get("PRECOMPUTE_SAMPLE_N", "0")))
    precompute_dir = Path(os.environ["LEIDEN_PRECOMPUTE_DIR"])
    ok = True
    for nn in parse_ints(os.environ["LEIDEN_N_NEIGHBORS"]):
        path = precompute_dir / f"leiden_igraph_edges_nn{nn}_{os.environ['METRIC']}_{tag}.npz"
        ok &= check_graph_cache(path, nn, tag)
    return ok


def check_leiden_catalog() -> bool:
    leiden_dir = Path(os.environ["LEIDEN_RESULTS_DIR"])
    path = leiden_dir / "summary" / "leiden_partition_catalog.tsv"
    if not check_file("leiden_partition_catalog", path):
        return False
    catalog = pd.read_csv(path, sep="\t")
    required = {
        "run_id",
        "method",
        "resolution",
        "seed",
        "n_neighbors",
        "n_cells",
        "n_clusters",
        "partition_npz",
        "graph_npz",
    }
    missing = sorted(required.difference(catalog.columns))
    if missing:
        print(f"leiden_partition_catalog missing columns: {missing}")
        return False
    if catalog.empty:
        print("leiden_partition_catalog is empty")
        return False
    if sorted(catalog["n_neighbors"].astype(int).unique().tolist()) != parse_ints(os.environ["LEIDEN_N_NEIGHBORS"]):
        print("leiden_partition_catalog n_neighbors values do not match LEIDEN_N_NEIGHBORS")
        return False
    if int(catalog["n_cells"].min()) != 121894 or int(catalog["n_cells"].max()) != 121894:
        print("leiden_partition_catalog n_cells is not uniformly 121894")
        return False
    print(f"leiden_partition_catalog schema OK: rows={len(catalog)}")
    return True


def check_metadata_npz() -> bool:
    raw = os.environ.get("METADATA_NPZ", "")
    if not raw:
        print("metadata_npz missing/empty: METADATA_NPZ is not set")
        return False
    path = Path(raw)
    if not check_file("metadata_npz", path):
        return False
    with np.load(path, allow_pickle=True) as zf:
        required = {"row_index", "cell_ids", "ann_level_1", "ann_level_2", "ann_level_3"}
        missing = sorted(required.difference(zf.files))
        if missing:
            print(f"metadata_npz missing arrays needed for final-label export: {missing}")
            return False
        n_cells = len(np.asarray(zf["cell_ids"]))
        if n_cells != 121894:
            print(f"metadata_npz cell_ids length {n_cells} != 121894")
            return False
    return True


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=["sweep", "pairwise", "consensus", "all"], default="all")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
    ok = True
    modules = ["numpy", "pandas", "sklearn", "scipy"]
    if args.stage in {"sweep", "all"}:
        modules.extend(["igraph", "leidenalg"])
    for name in modules:
        ok &= check_module(name)

    if args.stage in {"sweep", "all"}:
        ok &= check_step11_audit()
        ok &= check_step11_graphs()
    if args.stage in {"pairwise", "consensus", "all"}:
        ok &= check_leiden_catalog()
    if args.stage in {"consensus", "all"} and os.environ.get("METADATA_NPZ", ""):
        ok &= check_metadata_npz()

    metadata_tsv = os.environ.get("Z49_METADATA_TSV", "")
    if metadata_tsv:
        ok &= check_file("metadata_tsv", metadata_tsv, required=True)

    if not ok:
        raise SystemExit("Required checks failed.")
    print("All checks passed.")


if __name__ == "__main__":
    main()
