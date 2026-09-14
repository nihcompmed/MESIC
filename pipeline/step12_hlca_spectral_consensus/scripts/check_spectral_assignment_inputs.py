#!/usr/bin/env python
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np


def parse_ints(value: str) -> list[int]:
    out: list[int] = []
    for token in value.split(","):
        token = token.strip()
        if not token:
            continue
        if ":" in token:
            a, b = [int(x.strip()) for x in token.split(":", 1)]
            step = 1 if b >= a else -1
            out.extend(range(a, b + step, step))
        else:
            out.append(int(token))
    return sorted(set(out))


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
        "PYTHON_BIN",
        "SPECTRAL_PRECOMPUTE_DIR",
        "OUTDIR",
        "SPECTRAL_N_NEIGHBORS",
        "SPECTRAL_K_VALUES",
        "SPECTRAL_SEEDS",
        "SPECTRAL_MAX_K",
        "SPECTRAL_ASSIGN_N_INIT",
        "SEEDS_PER_ROW",
    ]:
        print(f"{key}={os.environ.get(key, '')}")
    print()

    ok = True
    for mod in ["numpy", "pandas", "sklearn"]:
        ok &= check_module(mod)

    tag = sample_tag(int(os.environ.get("PRECOMPUTE_SAMPLE_N", "0")))
    max_k = int(os.environ["SPECTRAL_MAX_K"])
    requested_ks = parse_ints(os.environ["SPECTRAL_K_VALUES"])
    if max(requested_ks) > max_k:
        print(f"SPECTRAL_K_VALUES requests k={max(requested_ks)} > SPECTRAL_MAX_K={max_k}", file=sys.stderr)
        ok = False

    expected_cell_ids: np.ndarray | None = None
    expected_rows: np.ndarray | None = None
    for nn in parse_ints(os.environ["SPECTRAL_N_NEIGHBORS"]):
        path = Path(os.environ["SPECTRAL_PRECOMPUTE_DIR"]) / f"spectral_embedding_nn{nn}_dim{max_k}_{tag}.npz"
        if not path.exists() or path.stat().st_size == 0:
            print(f"MISSING/empty embedding: {path}", file=sys.stderr)
            ok = False
            continue
        with np.load(path, allow_pickle=True) as zf:
            emb = np.asarray(zf["embedding"])
            cell_ids = np.asarray(zf["cell_ids"]).astype(str)
            row_key = "row_index_in_full_z" if "row_index_in_full_z" in zf.files else "row_index_in_full_z49"
            rows = np.asarray(zf[row_key], dtype=np.int64)
        if emb.shape[1] < max_k:
            print(f"BAD embedding columns in {path}: {emb.shape[1]} < {max_k}", file=sys.stderr)
            ok = False
        if not np.isfinite(emb).all():
            print(f"BAD nonfinite values in {path}", file=sys.stderr)
            ok = False
        if expected_cell_ids is None:
            expected_cell_ids = cell_ids
            expected_rows = rows
        elif not (np.array_equal(expected_cell_ids, cell_ids) and np.array_equal(expected_rows, rows)):
            print(f"BAD cell order mismatch in {path}", file=sys.stderr)
            ok = False
        print(f"embedding OK: nn={nn} shape={emb.shape} path={path}")

    if not ok:
        raise SystemExit("Required checks failed.")
    print("All spectral-assignment checks passed.")


if __name__ == "__main__":
    main()
