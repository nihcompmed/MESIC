#!/usr/bin/env python
from __future__ import annotations

import os
from pathlib import Path
from shlex import quote

import pandas as pd


def make_i_ranges(n_runs: int, target_pairs: int) -> list[tuple[int, int, int]]:
    ranges = []
    start_i = 0
    acc = 0
    for i in range(n_runs - 1):
        n_for_i = n_runs - i - 1
        if acc > 0 and acc + n_for_i > target_pairs:
            ranges.append((start_i, i, acc))
            start_i = i
            acc = 0
        acc += n_for_i
    if acc > 0:
        ranges.append((start_i, n_runs - 1, acc))
    return ranges


def parse_setting_ids() -> set[str]:
    return {x.strip() for x in os.environ["EXACT_PAIRWISE_SETTING_IDS"].split(",") if x.strip()}


def main() -> None:
    outdir = Path(os.environ["OUTDIR"])
    labels_manifest = pd.read_csv(outdir / "exact_pairwise_labels" / "exact_pairwise_label_manifest.tsv", sep="\t")
    labels_manifest = labels_manifest[labels_manifest["setting_id"].isin(parse_setting_ids())].reset_index(drop=True)
    task_dir = Path(os.environ["TASK_DIR"])
    script_dir = Path(os.environ.get("STEP12_SCRIPT_DIR", task_dir / "scripts"))
    repo_root = Path(os.environ.get("REPO_ROOT", task_dir.parent.parent))
    python_bin = os.environ["PYTHON_BIN"]
    swarm_file = Path(os.environ["EXACT_PAIRWISE_SWARM_FILE"])
    target_pairs = int(os.environ["EXACT_PAIRWISE_PAIRS_PER_ROW"])

    rows = []
    manifest_rows = []
    for rec in labels_manifest.itertuples(index=False):
        ranges = make_i_ranges(int(rec.n_runs), target_pairs)
        for chunk_idx, (start_i, stop_i, n_pairs) in enumerate(ranges):
            cmd = (
                f"cd {quote(str(repo_root))} && "
                f"source {quote(str(task_dir / 'step12_env.sh'))} >/dev/null && "
                f"{quote(python_bin)} {quote(str(script_dir / 'run_exact_pairwise_chunk.py'))} "
                f"--setting-id {quote(str(rec.setting_id))} --chunk-index {chunk_idx} "
                f"--start-i {start_i} --stop-i {stop_i}"
            )
            rows.append(cmd)
            manifest_rows.append(
                {
                    "setting_id": rec.setting_id,
                    "chunk_index": chunk_idx,
                    "start_i": start_i,
                    "stop_i": stop_i,
                    "n_pairs": n_pairs,
                    "command": cmd,
                }
            )

    swarm_file.write_text("\n".join(rows) + "\n")
    manifest = pd.DataFrame(manifest_rows)
    manifest_path = Path(os.environ["SUMMARY_DIR"]) / "exact_pairwise_swarm_manifest.tsv"
    manifest.to_csv(manifest_path, sep="\t", index=False)
    print(swarm_file)
    print(f"exact pairwise swarm rows: {len(rows)}")
    print(manifest.groupby("setting_id")["n_pairs"].agg(["count", "sum"]).to_string())
    print(manifest_path)


if __name__ == "__main__":
    main()
