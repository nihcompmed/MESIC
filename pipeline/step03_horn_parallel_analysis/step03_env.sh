#!/usr/bin/env bash

# Source from the repository root or from Step03 scripts/jobs:
#   source pipeline/step03_horn_parallel_analysis/step03_env.sh

export STEP03_DIR="${STEP03_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
export GENESPAR_REPO_ROOT="${GENESPAR_REPO_ROOT:-$(cd "${STEP03_DIR}/../.." && pwd)}"

if [ -z "${PYTHON_BIN:-}" ]; then
  export PYTHON_BIN="$(command -v python)"
fi

export RESULT_DIR="${RESULT_DIR:-${GENESPAR_REPO_ROOT}/results}"
export PUBMEDBERT_NPZ="${PUBMEDBERT_NPZ:-${RESULT_DIR}/step02_pubmedbert_embedding/genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz}"

export HORN_OUTBASE="${HORN_OUTBASE:-${RESULT_DIR}/step03_horn_parallel_analysis}"
export HORN_CHUNK_DIR="${HORN_CHUNK_DIR:-${HORN_OUTBASE}/chunks}"
export HORN_SUMMARY_DIR="${HORN_SUMMARY_DIR:-${HORN_OUTBASE}/summary}"
export HORN_JSON="${HORN_JSON:-${HORN_SUMMARY_DIR}/pubmedbert_clean_n21788_horn_result.json}"

export HORN_EMBEDDING_KEY="${HORN_EMBEDDING_KEY:-embeddings}"
export HORN_N_CHUNKS="${HORN_N_CHUNKS:-20}"
export HORN_N_PERM="${HORN_N_PERM:-200}"
export HORN_SEED="${HORN_SEED:-2023}"
export HORN_PERCENTILE="${HORN_PERCENTILE:-95}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}"

export HORN_SUMMARY_INPUT_PATH="${HORN_SUMMARY_INPUT_PATH:-results/step02_pubmedbert_embedding/genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz}"

echo "GENESPAR_REPO_ROOT=${GENESPAR_REPO_ROOT}"
echo "PUBMEDBERT_NPZ=${PUBMEDBERT_NPZ}"
echo "HORN_OUTBASE=${HORN_OUTBASE}"
echo "HORN_N_CHUNKS=${HORN_N_CHUNKS}"
echo "HORN_N_PERM=${HORN_N_PERM}"
echo "HORN_SEED=${HORN_SEED}"
echo "HORN_PERCENTILE=${HORN_PERCENTILE}"
