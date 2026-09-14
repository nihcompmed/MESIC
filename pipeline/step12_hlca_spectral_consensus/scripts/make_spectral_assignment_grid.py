#!/usr/bin/env python
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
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


def sample_tag(sample_n: int) -> str:
    return "nfull" if sample_n <= 0 else f"n{sample_n}"


def write_cell_order(first_embedding: Path, outdir: Path) -> None:
    with np.load(first_embedding, allow_pickle=True) as zf:
        cell_ids = np.asarray(zf["cell_ids"]).astype(str)
        row_key = "row_index_in_full_z" if "row_index_in_full_z" in zf.files else "row_index_in_full_z49"
        row_index = np.asarray(zf[row_key], dtype=np.int64)
    np.savez_compressed(
        outdir / "spectral_assignment_cell_order.npz",
        cell_ids=cell_ids,
        row_index_in_full_z=row_index,
        row_index_in_full_z49=row_index,
    )
    pd.DataFrame({"row_index_in_full_z": row_index, "row_index_in_full_z49": row_index, "cell_id": cell_ids}).to_csv(
        outdir / "spectral_assignment_cell_order.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )


def main() -> None:
    outdir = Path(os.environ["OUTDIR"])
    summary_dir = Path(os.environ["SUMMARY_DIR"])
    outdir.mkdir(parents=True, exist_ok=True)
    summary_dir.mkdir(parents=True, exist_ok=True)

    tag = sample_tag(int(os.environ.get("PRECOMPUTE_SAMPLE_N", "0")))
    max_k = int(os.environ["SPECTRAL_MAX_K"])
    precompute_dir = Path(os.environ["SPECTRAL_PRECOMPUTE_DIR"])
    rows = []
    first_embedding: Path | None = None
    for nn in parse_ints(os.environ["SPECTRAL_N_NEIGHBORS"]):
        embedding_npz = precompute_dir / f"spectral_embedding_nn{nn}_dim{max_k}_{tag}.npz"
        if first_embedding is None:
            first_embedding = embedding_npz
        for k in parse_ints(os.environ["SPECTRAL_K_VALUES"]):
            if k > max_k:
                raise SystemExit(f"k={k} > SPECTRAL_MAX_K={max_k}")
            for seed in parse_ints(os.environ["SPECTRAL_SEEDS"]):
                rows.append(
                    {
                        "run_id": f"spectral_k{k:02d}_{tag}_seed{seed}_nn{nn}_kmeans_precomputed",
                        "method": "spectral_precomputed",
                        "k": int(k),
                        "seed": int(seed),
                        "n_neighbors": int(nn),
                        "n_init": int(os.environ["SPECTRAL_ASSIGN_N_INIT"]),
                        "max_iter": int(os.environ["SPECTRAL_ASSIGN_MAX_ITER"]),
                        "row_normalize": int(os.environ["SPECTRAL_ROW_NORMALIZE"]),
                        "embedding_npz": str(embedding_npz),
                    }
                )

    if first_embedding is None:
        raise SystemExit("No spectral embeddings selected.")
    write_cell_order(first_embedding, outdir)
    grid = pd.DataFrame(rows)
    grid_path = Path(os.environ["GRID_TSV"])
    grid.to_csv(grid_path, sep="\t", index=False)
    summary = (
        grid.groupby(["n_neighbors", "k"], as_index=False)
        .agg(n_seeds=("seed", "count"))
        .sort_values(["n_neighbors", "k"])
    )
    summary.to_csv(summary_dir / "spectral_assignment_grid_summary.tsv", sep="\t", index=False)
    print(grid_path)
    print(f"grid rows: {len(grid):,}")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
