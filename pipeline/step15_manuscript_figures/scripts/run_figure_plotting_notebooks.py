#!/usr/bin/env python3
"""Execute the active manuscript figure plotting notebooks.

This Step15 helper runs the reader-facing notebooks in ``figure_plotting`` and
lets those notebooks write rendered figure files to the top-level ``figure/``
directory. Executed notebook copies are stored under
``results/step15_manuscript_figures/executed_notebooks/`` so the source
notebooks do not accumulate machine-specific outputs.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def find_repo_root() -> Path:
    """Find the MESIC repository root from the current working directory."""
    start = Path.cwd().resolve()
    for candidate in [start, *start.parents]:
        if (candidate / "pipeline" / "step15_manuscript_figures").is_dir() and (
            candidate / "figure_plotting" / "notebooks"
        ).is_dir():
            return candidate
    here = Path(__file__).resolve()
    for candidate in here.parents:
        if (candidate / "pipeline" / "step15_manuscript_figures").is_dir() and (
            candidate / "figure_plotting" / "notebooks"
        ).is_dir():
            return candidate
    raise RuntimeError("Could not find repository root. Run this script from the repository.")


ROOT = find_repo_root()
DEFAULT_OUTPUT_DIR = ROOT / "results" / "step15_manuscript_figures" / "executed_notebooks"
ACTIVE_NOTEBOOKS = [
    ROOT / "figure_plotting" / "notebooks" / "figure2_gene_type_confusion_matrices.ipynb",
    ROOT / "figure_plotting" / "notebooks" / "figure3_component_annotation_cards_9x5.ipynb",
    ROOT / "figure_plotting" / "notebooks" / "figure4_hcm_outliers_hcm_subset_components.ipynb",
    ROOT / "figure_plotting" / "notebooks" / "figure5_hlca_umap_consensus_spectral_annlevel2_heatmap.ipynb",
    ROOT / "figure_plotting" / "notebooks" / "figure6_hlca_enet_component_weights_3x2.ipynb",
    ROOT / "figure_plotting" / "notebooks" / "figure7_hlca_unknown_transfer_composition.ipynb",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument(
        "--notebook",
        action="append",
        type=Path,
        help="Notebook to execute. May be repeated. Defaults to the active Figure 2-7 notebooks.",
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--timeout", type=int, default=1800, help="Per-notebook execution timeout in seconds.")
    parser.add_argument("--dry-run", action="store_true", help="List notebooks without executing them.")
    return parser.parse_args()


def repo_path(path: Path) -> Path:
    return path if path.is_absolute() else ROOT / path


def display_path(path: Path) -> str:
    try:
        return path.resolve().relative_to(ROOT.resolve()).as_posix()
    except ValueError:
        return str(path)


def run_notebook(notebook: Path, output_dir: Path, timeout: int) -> dict[str, object]:
    if not notebook.exists() or notebook.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty notebook: {notebook}")
    output_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "mesic_matplotlib_cache"))
    Path(env["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)
    command = [
        sys.executable,
        "-m",
        "jupyter",
        "nbconvert",
        "--to",
        "notebook",
        "--execute",
        str(notebook),
        "--output-dir",
        str(output_dir),
        f"--ExecutePreprocessor.timeout={timeout}",
    ]
    result = subprocess.run(command, cwd=ROOT, env=env, capture_output=True, text=True, check=False)
    if result.returncode != 0:
        raise RuntimeError(
            "Notebook execution failed for "
            f"{display_path(notebook)}\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
        )
    executed_copy = output_dir / notebook.name
    return {
        "notebook": display_path(notebook),
        "executed_copy": display_path(executed_copy),
        "returncode": result.returncode,
    }


def main() -> None:
    args = parse_args()
    notebooks = [repo_path(path) for path in args.notebook] if args.notebook else ACTIVE_NOTEBOOKS
    output_dir = repo_path(args.output_dir)
    for notebook in notebooks:
        if not notebook.exists() or notebook.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty notebook: {notebook}")

    if args.dry_run:
        print("Active Step15 notebooks:")
        for notebook in notebooks:
            print(f"  - {display_path(notebook)}")
        return

    records = []
    for notebook in notebooks:
        print(f"Executing {display_path(notebook)}")
        records.append(run_notebook(notebook, output_dir, timeout=args.timeout))

    manifest = output_dir / "notebook_execution_manifest.json"
    manifest.write_text(json.dumps({"executed_notebooks": records}, indent=2) + "\n")
    print(f"Notebook execution manifest: {display_path(manifest)}")


if __name__ == "__main__":
    main()
