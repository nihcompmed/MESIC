#!/usr/bin/env bash
#SBATCH --job-name=genespar_ross4
#SBATCH --cpus-per-task=4
#SBATCH --mem=32g
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

set -euo pipefail

cd "${SLURM_SUBMIT_DIR}"
source pipeline/step04_rosspca_sweep/step04_env.sh

bash pipeline/step04_rosspca_sweep/run_one_ross_fit.sh "${SLURM_ARRAY_TASK_ID}"
