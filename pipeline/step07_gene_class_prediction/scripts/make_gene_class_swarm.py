#!/usr/bin/env python
import os
import shlex
from pathlib import Path


def main() -> None:
    script_dir = Path(__file__).resolve().parent
    step_dir = script_dir.parent
    root = Path(os.environ.get("GENESPAR_ROOT", step_dir.parents[1]))
    step07_dir = Path(os.environ.get("STEP07_DIR", step_dir))
    n_splits = int(os.environ.get("N_SPLITS", "5"))
    n_repeats = int(os.environ.get("N_REPEATS", "5"))
    swarm_path = step_dir / f"pubmedbert_m_vs_p_gencode_v50_gene_class_{n_repeats}repeat_{n_splits}folds.swarm"
    forwarded_env = [
        "GENESPAR_ROOT",
        "STEP07_DIR",
        "PUBMEDBERT_M_NPZ",
        "PUBMEDBERT_NPZ",
        "PUBMEDBERT_P_NPZ",
        "SELECTED_BASIS_NPZ",
        "GENCODE_LABELS_TSV",
        "MIN_CLASS_COUNT",
        "TOP_N_CLASSES",
        "OUTDIR",
        "N_SPLITS",
        "N_REPEATS",
        "SEED",
        "N_JOBS",
        "CLASSIFIERS",
        "FEATURES",
        "SAVE_PREDICTIONS",
        "SAVE_PROBABILITIES",
        "RF_N_ESTIMATORS",
        "XGB_N_ESTIMATORS",
        "XGB_MAX_DEPTH",
    ]
    exports = " ".join(
        f"export {name}={shlex.quote(os.environ[name])};"
        for name in forwarded_env
        if name in os.environ and os.environ[name] != ""
    )
    lines = []
    for repeat in range(1, n_repeats + 1):
        for fold in range(1, n_splits + 1):
            lines.append(
                f"cd {shlex.quote(str(root))} && {exports} "
                f"${{PYTHON_BIN:-python}} {shlex.quote(str(step07_dir / 'scripts' / 'run_one_gene_class_fold.py'))} "
                f"--repeat {repeat} --fold {fold}"
            )
    swarm_path.write_text("\n".join(lines) + "\n")
    print(swarm_path)
    print(f"rows={len(lines)}")


if __name__ == "__main__":
    main()
