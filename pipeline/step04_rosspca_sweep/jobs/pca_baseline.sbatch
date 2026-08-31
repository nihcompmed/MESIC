#!/usr/bin/env bash
#SBATCH --job-name=genespar_pca4
#SBATCH --cpus-per-task=4
#SBATCH --mem=32g
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

cd "${SLURM_SUBMIT_DIR}"
source pipeline/step04_rosspca_sweep/step04_env.sh

OUTDIR="${ROSS_OUTBASE}/pca_baseline"
mkdir -p "${OUTDIR}" logs

if [ "${SKIP_COMPLETED:-1}" = "1" ] \
  && [ -s "${OUTDIR}/pubmedbert_pca_baseline.npz" ] \
  && [ -s "${OUTDIR}/lambda_sweep_metrics.json" ] \
  && [ -s "${OUTDIR}/component_summary.tsv" ] \
  && [ -s "${OUTDIR}/time_v.txt" ]; then
  echo "[skip] completed PCA baseline exists: ${OUTDIR}"
  exit 0
fi

/usr/bin/time -v -o "${OUTDIR}/time_v.txt" "${PYTHON_BIN}" pipeline/step04_rosspca_sweep/scripts/compute_pca_baseline.py \
  --npz "${PUBMEDBERT_NPZ}" \
  --embedding-key "${ROSS_EMBEDDING_KEY}" \
  --k "${ROSS_K}" \
  --seed 2023 \
  --outdir "${OUTDIR}"

"${PYTHON_BIN}" pipeline/step04_rosspca_sweep/scripts/summarize_fit_metrics.py \
  --fit-dir "${OUTDIR}" \
  --npz-name pubmedbert_pca_baseline.npz \
  --model pubmedbert_clean \
  --method ordinary_pca
