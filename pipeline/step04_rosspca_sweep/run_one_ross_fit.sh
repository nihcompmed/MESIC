#!/usr/bin/env bash
set -euo pipefail

RUN_INDEX="${1:?Usage: bash step04_rosspca_sweep/run_one_ross_fit.sh <run_index>}"

STEP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${STEP_DIR}/../.." && pwd)"
cd "${REPO_ROOT}"
source "${STEP_DIR}/step04_env.sh"

MANIFEST="${ROSS_OUTBASE}/manifest/rosspca_run_manifest.tsv"
if [ ! -s "${MANIFEST}" ]; then
  echo "Missing run manifest: ${MANIFEST}" >&2
  exit 2
fi

ROW="$(awk -F '\t' -v idx="${RUN_INDEX}" 'NR > 1 && $1 == idx {print; found=1; exit} END {if (!found) exit 3}' "${MANIFEST}")"
IFS=$'\t' read -r RUN_INDEX_TSV K LAMBDA_SCORE INIT SEED FIT_TAG OUTDIR EXPECTED_NPZ EXPECTED_METRICS <<< "${ROW}"

case "${OUTDIR}" in
  /*) ;;
  *) OUTDIR="${ROSS_OUTBASE}/${OUTDIR}" ;;
esac
case "${EXPECTED_NPZ}" in
  /*) ;;
  *) EXPECTED_NPZ="${ROSS_OUTBASE}/${EXPECTED_NPZ}" ;;
esac
case "${EXPECTED_METRICS}" in
  /*) ;;
  *) EXPECTED_METRICS="${ROSS_OUTBASE}/${EXPECTED_METRICS}" ;;
esac

mkdir -p "${OUTDIR}" "${REPO_ROOT}/logs"

if [ "${SKIP_COMPLETED:-1}" = "1" ] \
  && [ -s "${EXPECTED_NPZ}" ] \
  && [ -s "${EXPECTED_METRICS}" ] \
  && [ -s "${OUTDIR}/component_summary.tsv" ] \
  && [ -s "${OUTDIR}/time_v.txt" ]; then
  echo "[skip] completed output exists: ${OUTDIR}"
  exit 0
fi

echo "=== Step04 RossPCA run_index=${RUN_INDEX_TSV} tag=${FIT_TAG} ==="
echo "k=${K}"
echo "lambda_score=${LAMBDA_SCORE}"
echo "lambda_ortho=${LAMBDA_ORTHO}"
echo "seed=${SEED}"
echo "init=${INIT}"
echo "OUTDIR=${OUTDIR}"
echo "PUBMEDBERT_NPZ=${PUBMEDBERT_NPZ}"
echo "JAX_PLATFORM_NAME=${JAX_PLATFORM_NAME}"
date

/usr/bin/time -v -o "${OUTDIR}/time_v.txt" "${PYTHON_BIN}" pipeline/step04_rosspca_sweep/scripts/fit_clean_pubmedbert_ross.py \
  --npz "${PUBMEDBERT_NPZ}" \
  --embedding-key "${ROSS_EMBEDDING_KEY}" \
  --lambda-score "${LAMBDA_SCORE}" \
  --lambda-ortho "${LAMBDA_ORTHO}" \
  --k "${K}" \
  --seed "${SEED}" \
  --init "${INIT}" \
  --total-steps "${TOTAL_STEPS}" \
  --subsample-fraction "${SUBSAMPLE_FRACTION}" \
  --outdir "${OUTDIR}"

"${PYTHON_BIN}" pipeline/step04_rosspca_sweep/scripts/summarize_fit_metrics.py \
  --fit-dir "${OUTDIR}" \
  --npz-name pubmedbert_ross_p.npz \
  --model pubmedbert_clean \
  --method rosspca \
  --lambda-score "${LAMBDA_SCORE}" \
  --lambda-ortho "${LAMBDA_ORTHO}"

date
