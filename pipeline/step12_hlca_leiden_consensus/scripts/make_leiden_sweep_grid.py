#!/usr/bin/env python
"""Generate the Step12a Leiden robustness-sweep grid.

Inputs:
    ``LEIDEN_N_NEIGHBORS``, ``LEIDEN_RESOLUTIONS``, ``LEIDEN_SEEDS``,
    ``PRECOMPUTE_SAMPLE_N``, ``METRIC``, and ``LEIDEN_PRECOMPUTE_DIR`` from
    ``step12_env.sh``.

Outputs:
    ``leiden_sweep_grid.tsv`` with one row per
    ``n_neighbors/resolution/seed`` run and a compact grid summary TSV.

Role:
    Deterministic grid-generation script. It does not open graph caches or run
    Leiden; preflight cache validation is handled by ``check_inputs.py``.
"""

from __future__ import annotations

import os
from pathlib import Path

import pandas as pd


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


def parse_floats(value: str) -> list[float]:
    vals = [float(x.strip()) for x in value.split(",") if x.strip()]
    if not vals:
        raise SystemExit("No resolution values supplied.")
    return sorted(set(vals))


def sample_tag(sample_n: int) -> str:
    return "nfull" if sample_n <= 0 else f"n{sample_n}"


def resolution_tag(value: float) -> str:
    text = f"{value:.6g}"
    return text.replace("-", "m").replace(".", "p")


def main() -> None:
    outdir = Path(os.environ["OUTDIR"])
    summary_dir = Path(os.environ["SUMMARY_DIR"])
    outdir.mkdir(parents=True, exist_ok=True)
    summary_dir.mkdir(parents=True, exist_ok=True)

    tag = sample_tag(int(os.environ.get("PRECOMPUTE_SAMPLE_N", "0")))
    rows = []
    for nn in parse_ints(os.environ["LEIDEN_N_NEIGHBORS"]):
        graph_npz = (
            Path(os.environ["LEIDEN_PRECOMPUTE_DIR"])
            / f"leiden_igraph_edges_nn{nn}_{os.environ['METRIC']}_{tag}.npz"
        )
        for resolution in parse_floats(os.environ["LEIDEN_RESOLUTIONS"]):
            for seed in parse_ints(os.environ["LEIDEN_SEEDS"]):
                run_id = f"leiden_r{resolution_tag(resolution)}_{tag}_seed{seed}_nn{nn}"
                rows.append(
                    {
                        "run_id": run_id,
                        "method": "leiden",
                        "resolution": float(resolution),
                        "seed": int(seed),
                        "n_neighbors": int(nn),
                        "sample_tag": tag,
                        "graph_npz": str(graph_npz),
                    }
                )

    grid = pd.DataFrame(rows)
    grid_path = Path(os.environ["GRID_TSV"])
    grid.to_csv(grid_path, sep="\t", index=False)
    summary = (
        grid.groupby(["n_neighbors", "resolution"], as_index=False)
        .agg(n_seeds=("seed", "count"))
        .sort_values(["n_neighbors", "resolution"])
    )
    summary.to_csv(summary_dir / "leiden_sweep_grid_summary.tsv", sep="\t", index=False)
    print(grid_path)
    print(f"grid rows: {len(grid):,}")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
