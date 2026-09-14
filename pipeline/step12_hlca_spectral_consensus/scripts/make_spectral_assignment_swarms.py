#!/usr/bin/env python
from __future__ import annotations

import os
from pathlib import Path

import pandas as pd


def chunk_positions(indices: list[int], chunk_size: int) -> list[tuple[int, int]]:
    return [(indices[i], indices[min(i + chunk_size, len(indices)) - 1] + 1) for i in range(0, len(indices), chunk_size)]


def main() -> None:
    task_dir = Path(os.environ["TASK_DIR"])
    script_dir = Path(os.environ.get("STEP12S_SCRIPT_DIR", task_dir / "scripts"))
    grid_tsv = Path(os.environ["GRID_TSV"])
    grid = pd.read_csv(grid_tsv, sep="\t")
    seeds_per_row = int(os.environ["SEEDS_PER_ROW"])
    if seeds_per_row < 1:
        raise SystemExit(f"SEEDS_PER_ROW must be >= 1, got {seeds_per_row}")
    log_dir = Path(os.environ["LOG_DIR"])
    log_dir.mkdir(parents=True, exist_ok=True)
    python_bin = os.environ["PYTHON_BIN"]
    swarm_file = Path(os.environ["SWARM_FILE"])

    rows = []
    manifest = []
    bundle_index = 0
    for (nn, k), group in grid.groupby(["n_neighbors", "k"], sort=True):
        indices = group.index.to_list()
        for start, end in chunk_positions(indices, seeds_per_row):
            bundle_index += 1
            bundle_id = f"spectral_assign_bundle{bundle_index:04d}_nn{nn}_k{k:02d}_rows{start:05d}_{end - 1:05d}"
            bundle_log = log_dir / f"{bundle_id}_${{SLURM_JOB_ID}}.log"
            rows.append(
                f"cd {task_dir} && export SPECTRAL_STAGE=assignment && source config.sh >/dev/null && "
                f"{python_bin} {script_dir / 'run_spectral_assignment_grid_chunk.py'} "
                f"--grid {grid_tsv} --start-index {start} --end-index {end} --bundle-id {bundle_id} "
                f"> {bundle_log} 2>&1"
            )
            manifest.append(
                {
                    "bundle_id": bundle_id,
                    "start_index": start,
                    "end_index_exclusive": end,
                    "n_rows": end - start,
                    "n_neighbors": int(nn),
                    "k": int(k),
                    "log": str(bundle_log),
                }
            )

    swarm_file.write_text("\n".join(rows) + "\n")
    manifest_path = Path(os.environ["SUMMARY_DIR"]) / "swarm_manifest.tsv"
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(manifest).to_csv(manifest_path, sep="\t", index=False)
    print(swarm_file)
    print(f"swarm rows: {len(rows):,}")
    print(manifest_path)


if __name__ == "__main__":
    main()
