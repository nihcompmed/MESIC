#!/usr/bin/env python
"""Write Step12a swarm rows for the Leiden robustness sweep.

Inputs:
    The generated Leiden sweep grid TSV and path/resource variables from
    ``step12_env.sh``.

Outputs:
    A generated ``step12a_hlca_leiden_sweep.swarm`` file and
    ``swarm_manifest.tsv`` with row ranges.

Role:
    Batch-submission preparation script. It does not run Leiden directly.
"""

from __future__ import annotations

import os
from pathlib import Path
from shlex import quote

import pandas as pd


def chunk_bounds(n_rows: int, bundle_size: int) -> list[tuple[int, int]]:
    return [(i, min(i + bundle_size, n_rows)) for i in range(0, n_rows, bundle_size)]


def main() -> None:
    task_dir = Path(os.environ["TASK_DIR"])
    script_dir = Path(os.environ.get("STEP12_SCRIPT_DIR", task_dir / "scripts"))
    repo_root = Path(os.environ.get("REPO_ROOT", task_dir.parent.parent))
    grid_tsv = Path(os.environ["GRID_TSV"])
    grid = pd.read_csv(grid_tsv, sep="\t")
    bundle_size = int(os.environ["BUNDLE_SIZE"])
    if bundle_size < 1:
        raise SystemExit(f"BUNDLE_SIZE must be >= 1, got {bundle_size}")
    log_dir = Path(os.environ["LOG_DIR"])
    log_dir.mkdir(parents=True, exist_ok=True)
    python_bin = os.environ["PYTHON_BIN"]
    swarm_file = Path(os.environ["SWARM_FILE"])

    rows = []
    manifest = []
    for bundle_index, (start, end) in enumerate(chunk_bounds(len(grid), bundle_size), start=1):
        chunk = grid.iloc[start:end]
        nn_values = ",".join(str(x) for x in sorted(chunk["n_neighbors"].unique()))
        bundle_id = f"leiden_bundle{bundle_index:04d}_rows{start:05d}_{end - 1:05d}_nn{nn_values.replace(',', '-')}"
        bundle_log = log_dir / f"{bundle_id}_${{SLURM_JOB_ID}}.log"
        rows.append(
            f"cd {quote(str(repo_root))} && "
            f"source {quote(str(task_dir / 'step12_env.sh'))} >/dev/null && "
            f"{quote(python_bin)} {quote(str(script_dir / 'run_grid_chunk.py'))} "
            f"--grid {quote(str(grid_tsv))} --start-index {start} --end-index {end} --bundle-id {quote(bundle_id)} "
            f"> {quote(str(bundle_log))} 2>&1"
        )
        manifest.append(
            {
                "bundle_id": bundle_id,
                "start_index": start,
                "end_index_exclusive": end,
                "n_rows": end - start,
                "n_neighbors_values": nn_values,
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
