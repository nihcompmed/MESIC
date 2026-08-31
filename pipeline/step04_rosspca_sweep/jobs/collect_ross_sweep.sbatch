#!/usr/bin/env bash
#SBATCH --job-name=genespar_ross4_collect
#SBATCH --cpus-per-task=2
#SBATCH --mem=16g
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

cd "${SLURM_SUBMIT_DIR}"
source pipeline/step04_rosspca_sweep/step04_env.sh

"${PYTHON_BIN}" pipeline/step04_rosspca_sweep/scripts/collect_ross_sweep.py \
  --outbase "${ROSS_OUTBASE}"
"${PYTHON_BIN}" pipeline/step04_rosspca_sweep/scripts/check_ross_sweep.py \
  --outbase "${ROSS_OUTBASE}" \
  --expected-k "${ROSS_K}" \
  --expected-selected-fit-tag "${ROSS_SELECTED_FIT_TAG}"
