#!/usr/bin/env bash
#SBATCH --job-name=genespar_s02_pmb
#SBATCH --partition=gpu
#SBATCH --gres=gpu:v100x:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24g
#SBATCH --time=01:30:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

set -euo pipefail

cd "${SLURM_SUBMIT_DIR}"
source pipeline/step02_pubmedbert_embedding/step02_env.sh

bash pipeline/step02_pubmedbert_embedding/run_pubmedbert_chunk.sh \
  "${SLURM_ARRAY_TASK_ID}" \
  "${N_CHUNKS}"
