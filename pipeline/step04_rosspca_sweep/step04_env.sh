#!/usr/bin/env bash

# Source from the repository root or from Step04 scripts/jobs:
#   source pipeline/step04_rosspca_sweep/step04_env.sh

export STEP04_DIR="${STEP04_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
export GENESPAR_REPO_ROOT="${GENESPAR_REPO_ROOT:-$(cd "${STEP04_DIR}/../.." && pwd)}"

if [ -z "${PYTHON_BIN:-}" ]; then
  if [ -x "/data/${USER}/conda/envs/genespar_jaxgpu/bin/python" ]; then
    export PYTHON_BIN="/data/${USER}/conda/envs/genespar_jaxgpu/bin/python"
  elif [ -n "${PYTHON_JAXGPU:-}" ] && [ -x "${PYTHON_JAXGPU}" ]; then
    export PYTHON_BIN="${PYTHON_JAXGPU}"
  else
    export PYTHON_BIN="$(command -v python)"
  fi
fi

export RESULT_DIR="${RESULT_DIR:-${GENESPAR_REPO_ROOT}/results}"
export PUBMEDBERT_NPZ="${PUBMEDBERT_NPZ:-${RESULT_DIR}/step02_pubmedbert_embedding/genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz}"
export HORN_JSON="${HORN_JSON:-${RESULT_DIR}/step03_horn_parallel_analysis/summary/pubmedbert_clean_n21788_horn_result.json}"

export ROSS_OUTBASE="${ROSS_OUTBASE:-${RESULT_DIR}/step04_rosspca_sweep}"
export ROSS_K="${ROSS_K:-50}"
export ROSS_LAMBDA_SCORES="${ROSS_LAMBDA_SCORES:-0.01 0.1 0.5 1}"
export ROSS_RANDOM_SEED_START="${ROSS_RANDOM_SEED_START:-1}"
export ROSS_RANDOM_SEED_END="${ROSS_RANDOM_SEED_END:-100}"
export ROSS_PCA_INIT_SEEDS="${ROSS_PCA_INIT_SEEDS:-2023}"
export ROSS_EMBEDDING_KEY="${ROSS_EMBEDDING_KEY:-embeddings}"
export LAMBDA_ORTHO="${LAMBDA_ORTHO:-0.1}"
export TOTAL_STEPS="${TOTAL_STEPS:-5000}"
export SUBSAMPLE_FRACTION="${SUBSAMPLE_FRACTION:-0.05}"
export SKIP_COMPLETED="${SKIP_COMPLETED:-1}"
export ROSS_ARRAY_MAX_CONCURRENT="${ROSS_ARRAY_MAX_CONCURRENT:-404}"
export ROSS_SELECTED_FIT_TAG="${ROSS_SELECTED_FIT_TAG:-k50_ls1_seed021_random_normalized}"

export JAX_PLATFORM_NAME="${JAX_PLATFORM_NAME:-cpu}"
export JAX_PLATFORMS="${JAX_PLATFORMS:-cpu}"
export XLA_PYTHON_CLIENT_PREALLOCATE="${XLA_PYTHON_CLIENT_PREALLOCATE:-false}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-4}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-4}"

echo "GENESPAR_REPO_ROOT=${GENESPAR_REPO_ROOT}"
echo "PYTHON_BIN=${PYTHON_BIN}"
echo "PUBMEDBERT_NPZ=${PUBMEDBERT_NPZ}"
echo "HORN_JSON=${HORN_JSON}"
echo "ROSS_OUTBASE=${ROSS_OUTBASE}"
echo "ROSS_K=${ROSS_K}"
echo "ROSS_LAMBDA_SCORES=${ROSS_LAMBDA_SCORES}"
echo "ROSS_RANDOM_SEED_START=${ROSS_RANDOM_SEED_START}"
echo "ROSS_RANDOM_SEED_END=${ROSS_RANDOM_SEED_END}"
echo "ROSS_PCA_INIT_SEEDS=${ROSS_PCA_INIT_SEEDS}"
echo "LAMBDA_ORTHO=${LAMBDA_ORTHO}"
echo "TOTAL_STEPS=${TOTAL_STEPS}"
echo "SUBSAMPLE_FRACTION=${SUBSAMPLE_FRACTION}"
