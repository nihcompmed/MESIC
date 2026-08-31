#!/usr/bin/env bash
#SBATCH --job-name=genespar_s03_horn_collect
#SBATCH --cpus-per-task=1
#SBATCH --mem=16g
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

cd "${SLURM_SUBMIT_DIR}"
source pipeline/step03_horn_parallel_analysis/step03_env.sh

"${PYTHON_BIN}" pipeline/step03_horn_parallel_analysis/scripts/collect_horn.py \
  --outbase "${HORN_OUTBASE}" \
  --percentile "${HORN_PERCENTILE}" \
  --expected-n-perm "${HORN_N_PERM}" \
  --expected-n-chunks "${HORN_N_CHUNKS}" \
  --input-npz "${PUBMEDBERT_NPZ}" \
  --embedding-path-for-summary "${HORN_SUMMARY_INPUT_PATH}"

"${PYTHON_BIN}" pipeline/step03_horn_parallel_analysis/scripts/check_horn_result.py \
  --json "${HORN_JSON}" \
  --expected-n-perm "${HORN_N_PERM}" \
  --expected-percentile "${HORN_PERCENTILE}" \
  --require-npz
