#!/usr/bin/env python
from __future__ import annotations

import os
from pathlib import Path

import pandas as pd


def main() -> None:
    settings = pd.read_csv(os.environ["CONSENSUS_SETTINGS_TSV"], sep="\t")
    task_dir = Path(os.environ["TASK_DIR"])
    script_dir = Path(os.environ.get("STEP12S_SCRIPT_DIR", task_dir / "scripts"))
    python_bin = os.environ["PYTHON_BIN"]
    rows = []
    for setting_id in settings["setting_id"]:
        rows.append(
            f"cd {task_dir} && "
            f"export SPECTRAL_STAGE=consensus && "
            f"source {task_dir / 'config.sh'} >/dev/null && "
            f"{python_bin} {script_dir / 'run_spectral_consensus_setting.py'} --setting-id {setting_id}"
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
