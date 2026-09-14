#!/usr/bin/env python
"""Write the Step12e swarm file for consensus jobs.

Inputs:
    ``CONSENSUS_SETTINGS_TSV`` and command/path variables from
    ``step12_env.sh``.

Outputs:
    A generated ``step12e_nn40_leiden_consensus.swarm`` file and
    ``consensus_swarm_manifest.tsv``.

Role:
    Batch-submission preparation script. It writes commands only; the swarm
    jobs perform the consensus computation.
"""

from __future__ import annotations

import os
from pathlib import Path
from shlex import quote

import pandas as pd


def main() -> None:
    settings = pd.read_csv(os.environ["CONSENSUS_SETTINGS_TSV"], sep="\t")
    task_dir = Path(os.environ["TASK_DIR"])
    script_dir = Path(os.environ.get("STEP12_SCRIPT_DIR", task_dir / "scripts"))
    repo_root = Path(os.environ.get("REPO_ROOT", task_dir.parent.parent))
    python_bin = os.environ["PYTHON_BIN"]
    rows = []
    for setting_id in settings["setting_id"]:
        rows.append(
            f"cd {quote(str(repo_root))} && "
            f"source {quote(str(task_dir / 'step12_env.sh'))} >/dev/null && "
            f"{quote(python_bin)} {quote(str(script_dir / 'run_consensus_setting.py'))} --setting-id {quote(str(setting_id))}"
        )

    swarm_file = Path(os.environ["SWARM_FILE"])
    swarm_file.write_text("\n".join(rows) + "\n")
    manifest = settings.copy()
    manifest["swarm_row"] = range(1, len(settings) + 1)
    manifest["command"] = rows
    manifest_path = Path(os.environ["SUMMARY_DIR"]) / "consensus_swarm_manifest.tsv"
    manifest.to_csv(manifest_path, sep="\t", index=False)
    print(swarm_file)
    print(f"swarm rows: {len(rows)}")
    print(manifest_path)


if __name__ == "__main__":
    main()
