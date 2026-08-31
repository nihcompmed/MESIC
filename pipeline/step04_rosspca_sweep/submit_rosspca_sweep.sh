#!/usr/bin/env bash
set -euo pipefail

STEP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${STEP_DIR}/../.." && pwd)"
cd "${REPO_ROOT}"
source "${STEP_DIR}/step04_env.sh"

mkdir -p logs "${ROSS_OUTBASE}/manifest" "${ROSS_OUTBASE}/fits" "${ROSS_OUTBASE}/summary" "${ROSS_OUTBASE}/figures"

if ! command -v sbatch >/dev/null 2>&1; then
  echo "sbatch not found. Run this wrapper on Biowulf." >&2
  exit 2
fi
if [ ! -s "${PUBMEDBERT_NPZ}" ]; then
  echo "Missing cleaned PubMedBERT M: ${PUBMEDBERT_NPZ}" >&2
  echo "Run Step02 first." >&2
  exit 2
fi
if [ ! -s "${HORN_JSON}" ]; then
  echo "Missing Step03 Horn result: ${HORN_JSON}" >&2
  echo "Run Step03 first." >&2
  exit 2
fi

"${PYTHON_BIN}" pipeline/step04_rosspca_sweep/scripts/audit_step04_environment.py
"${PYTHON_BIN}" pipeline/step02_pubmedbert_embedding/scripts/check_pubmedbert_m.py
"${PYTHON_BIN}" pipeline/step03_horn_parallel_analysis/scripts/check_horn_result.py \
  --json "${HORN_JSON}" \
  --expected-k "${ROSS_K}"
"${PYTHON_BIN}" pipeline/step04_rosspca_sweep/scripts/make_run_manifest.py \
  --outbase "${ROSS_OUTBASE}" \
  --k "${ROSS_K}" \
  --lambda-scores "${ROSS_LAMBDA_SCORES}" \
  --random-seed-start "${ROSS_RANDOM_SEED_START}" \
  --random-seed-end "${ROSS_RANDOM_SEED_END}" \
  --pca-init-seeds "${ROSS_PCA_INIT_SEEDS}"

MANIFEST="${ROSS_OUTBASE}/manifest/rosspca_run_manifest.tsv"
n_runs="$(awk 'END {print NR - 1}' "${MANIFEST}")"
if [ "${n_runs}" -lt 1 ]; then
  echo "Manifest has no runs: ${MANIFEST}" >&2
  exit 2
fi

array_spec="1-${n_runs}%${ROSS_ARRAY_MAX_CONCURRENT}"
pca_job="$(sbatch --parsable pipeline/step04_rosspca_sweep/jobs/pca_baseline.sbatch)"
fit_job="$(sbatch --parsable --array="${array_spec}" pipeline/step04_rosspca_sweep/jobs/ross_fit_array.sbatch)"
collect_job="$(sbatch --parsable --dependency=afterok:${pca_job}:${fit_job} pipeline/step04_rosspca_sweep/jobs/collect_ross_sweep.sbatch)"

echo "Submitted Step04 PCA baseline job: ${pca_job}"
echo "Submitted Step04 RossPCA array job: ${fit_job} (${array_spec})"
echo "Submitted Step04 collect/check job: ${collect_job}"
echo "Run manifest: ${MANIFEST}"
echo "Step04 outbase: ${ROSS_OUTBASE}"
