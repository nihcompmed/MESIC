#!/usr/bin/env python
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np


def parse_ints(value: str) -> list[int]:
    return sorted({int(x.strip()) for x in value.split(",") if x.strip()})


def sample_tag(sample_n: int) -> str:
    return "nfull" if sample_n <= 0 else f"n{sample_n}"


def check_module(name: str) -> bool:
    try:
        mod = __import__(name)
    except Exception as exc:
        print(f"MISSING module {name}: {exc}", file=sys.stderr)
        return False
    print(f"module OK: {name} {getattr(mod, '__version__', '')}")
    return True


def main() -> None:
    for key in [
        "TASK_DIR",
        "GENESPAR_ROOT",
        "PYTHON_BIN",
        "NEWP_LEIDEN_SWEEP_DIR",
        "Z_NPZ",
        "Z49_NPZ",
        "INPUT_MATRIX_KEY",
        "EXPECTED_N_FEATURES",
        "REQUIRE_CORE_FILTERED_Z",
        "LEIDEN_PRECOMPUTE_DIR",
        "OUTDIR",
        "PRECOMPUTE_SAMPLE_N",
        "N_NEIGHBORS_VALUES",
        "NEIGHBOR_CACHE_MAX_NN",
        "SPECTRAL_MAX_K",
    ]:
        print(f"{key}={os.environ.get(key, '')}")
    print()

    ok = True
    for mod in ["numpy", "scipy", "sklearn", "pandas"]:
        ok &= check_module(mod)
    z_npz = Path(os.environ["Z_NPZ"])
    if not z_npz.exists() or z_npz.stat().st_size == 0:
        print(f"MISSING/empty Z_NPZ={z_npz}", file=sys.stderr)
        ok = False
    if not ok:
        raise SystemExit("Required checks failed.")
    with np.load(z_npz, allow_pickle=True) as zf:
        key = os.environ.get("INPUT_MATRIX_KEY", "X_leiden")
        if key not in zf.files:
            raise SystemExit(f"Missing matrix key {key!r}; NPZ keys are {list(zf.files)}")
        x = zf[key]
        print(f"{key}: shape={x.shape}, dtype={x.dtype}")
        if x.shape[1] != int(os.environ.get("EXPECTED_N_FEATURES", "49")):
            raise SystemExit(f"Expected {os.environ.get('EXPECTED_N_FEATURES', '49')} features, got {x.shape[1]}")
        if os.environ.get("REQUIRE_CORE_FILTERED_Z", "1") == "1":
            required = {"retained_n_components", "dropped_component_1based", "kept_component_1based"}
            missing = required.difference(zf.files)
            if missing:
                raise SystemExit(
                    "Z_NPZ lacks core-filter metadata "
                    f"{sorted(missing)}; rerun Step09 HLCA projection first."
                )
            retained = int(np.asarray(zf["retained_n_components"]).reshape(-1)[0])
            dropped = np.asarray(zf["dropped_component_1based"], dtype=np.int32)
            kept = np.asarray(zf["kept_component_1based"], dtype=np.int32)
            print(f"retained components: n={retained}, kept_1based={kept.tolist()}")
            print(f"dropped zero-core-overlap components, 1-based: {dropped.tolist()}")
            if x.shape[1] != retained:
                raise SystemExit(f"{key} has {x.shape[1]} columns but retained_n_components={retained}")

    tag = sample_tag(int(os.environ.get("PRECOMPUTE_SAMPLE_N", "0")))
    requested_nn = max(parse_ints(os.environ["N_NEIGHBORS_VALUES"]))
    cache_max_nn = int(os.environ.get("NEIGHBOR_CACHE_MAX_NN", str(requested_nn)))
    if cache_max_nn < requested_nn:
        print(f"NEIGHBOR_CACHE_MAX_NN={cache_max_nn} is smaller than requested nn={requested_nn}", file=sys.stderr)
        ok = False
    neighbor_cache = Path(os.environ["LEIDEN_PRECOMPUTE_DIR"]) / f"knn_neighbors_maxnn{cache_max_nn}_{os.environ['METRIC']}_{tag}.npz"
    if neighbor_cache.exists() and neighbor_cache.stat().st_size > 0:
        print(f"neighbor cache OK: {neighbor_cache} ({neighbor_cache.stat().st_size:,} bytes)")
    else:
        print(f"MISSING neighbor cache: {neighbor_cache}", file=sys.stderr)
        ok = False
    print("All spectral-precompute checks passed.")


if __name__ == "__main__":
    main()
