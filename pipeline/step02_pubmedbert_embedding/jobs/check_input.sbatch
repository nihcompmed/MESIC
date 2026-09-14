#!/usr/bin/env bash
#SBATCH --job-name=genespar_s02_check
#SBATCH --cpus-per-task=2
#SBATCH --mem=8g
#SBATCH --time=00:15:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

cd "${SLURM_SUBMIT_DIR}"
source pipeline/step02_pubmedbert_embedding/step02_env.sh

"${PYTHON_BIN}" pipeline/step02_pubmedbert_embedding/scripts/check_step02_input.py \
  --input-tsv "${INPUT_TSV}" \
  --gene-column "${GENE_COLUMN}" \
  --text-column "${TEXT_COLUMN}" \
  --expected-rows "${EXPECTED_INPUT_ROWS}" \
  --expected-sha256 "${EXPECTED_INPUT_SHA256}"
