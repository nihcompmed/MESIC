#!/usr/bin/env bash
#SBATCH --job-name=genespar_s03_horn
#SBATCH --cpus-per-task=1
#SBATCH --mem=16g
#SBATCH --time=01:30:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

set -euo pipefail

cd "${SLURM_SUBMIT_DIR}"
source pipeline/step03_horn_parallel_analysis/step03_env.sh

"${PYTHON_BIN}" pipeline/step03_horn_parallel_analysis/scripts/horn_chunk.py \
  --npz "${PUBMEDBERT_NPZ}" \
  --embedding-key "${HORN_EMBEDDING_KEY}" \
  --chunk-id "${SLURM_ARRAY_TASK_ID}" \
  --n-chunks "${HORN_N_CHUNKS}" \
  --n-perm "${HORN_N_PERM}" \
  --seed "${HORN_SEED}" \
  --outbase "${HORN_OUTBASE}"
