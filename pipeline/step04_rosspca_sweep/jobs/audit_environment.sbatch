#!/usr/bin/env bash
#SBATCH --job-name=genespar_s04_env
#SBATCH --cpus-per-task=1
#SBATCH --mem=4g
#SBATCH --time=00:10:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

cd "${SLURM_SUBMIT_DIR}"
source pipeline/step04_rosspca_sweep/step04_env.sh

"${PYTHON_BIN}" pipeline/step04_rosspca_sweep/scripts/audit_step04_environment.py
