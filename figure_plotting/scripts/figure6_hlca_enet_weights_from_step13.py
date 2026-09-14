#!/usr/bin/env python3
"""Compatibility wrapper for the Step13 Figure 6 export bridge.

The canonical script is
``pipeline/step13_hlca_multiclass_enet/scripts/export_figure6_hlca_enet_weights.py``.
This wrapper exists so older figure-plotting commands continue to work while
the source-to-figure bridge is owned by Step13.
"""

from __future__ import annotations

import runpy
from pathlib import Path


def find_repo_root() -> Path:
    """Find the MESIC repository root from the current working directory."""
    start = Path.cwd().resolve()
    for candidate in [start, *start.parents]:
        if (candidate / "pipeline" / "step13_hlca_multiclass_enet").is_dir() and (
            candidate / "figure_plotting"
        ).is_dir():
            return candidate
    raise RuntimeError("Could not find repository root. Run this script from the repository or a subdirectory.")


def main() -> None:
    script = (
        find_repo_root()
        / "pipeline"
        / "step13_hlca_multiclass_enet"
        / "scripts"
        / "export_figure6_hlca_enet_weights.py"
    )
    runpy.run_path(str(script), run_name="__main__")


if __name__ == "__main__":
    main()
