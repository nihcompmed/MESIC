#!/usr/bin/env bash
#SBATCH --job-name=genespar_s02_merge
#SBATCH --cpus-per-task=2
#SBATCH --mem=16g
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

cd "${SLURM_SUBMIT_DIR}"
source pipeline/step02_pubmedbert_embedding/step02_env.sh

"${PYTHON_BIN}" pipeline/step02_pubmedbert_embedding/scripts/merge_pubmedbert_chunks.py \
  --input-tsv "${INPUT_TSV}" \
  --outbase "${M_OUTBASE}" \
  --model-tag "${PUBMEDBERT_TAG}" \
  --n-chunks "${N_CHUNKS}" \
  --gene-column "${GENE_COLUMN}"

"${PYTHON_BIN}" pipeline/step02_pubmedbert_embedding/scripts/check_pubmedbert_m.py \
  --input-tsv "${INPUT_TSV}" \
  --npz "${PUBMEDBERT_NPZ}" \
  --gene-column "${GENE_COLUMN}" \
  --summary-json "${M_OUTBASE}/summary/pubmedbert_clean_n21788_summary_only_embedding_summary.json" \
  --summary-tsv "${M_OUTBASE}/summary/pubmedbert_clean_n21788_summary_only_embedding_summary.tsv"
