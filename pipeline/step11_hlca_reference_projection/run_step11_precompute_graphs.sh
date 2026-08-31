#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
DEFAULT_PYTHON_BIN="/opt/anaconda3/bin/python"
if [[ ! -x "${DEFAULT_PYTHON_BIN}" ]]; then
  DEFAULT_PYTHON_BIN="python"
fi

PYTHON_BIN="${PYTHON_BIN:-${DEFAULT_PYTHON_BIN}}"

export HLCA_REFERENCE_Z_NPZ="${HLCA_REFERENCE_Z_NPZ:-${REPO_ROOT}/results/step09_expression_projection/hlca_banovich_kropski/banovich_newP_corefiltered_for_leiden_precompute.npz}"
export OUTDIR="${OUTDIR:-${REPO_ROOT}/results/step11_hlca_reference_projection/precompute}"
export SUMMARY_DIR="${SUMMARY_DIR:-${OUTDIR}/summary}"
export INPUT_MATRIX_KEY="${INPUT_MATRIX_KEY:-X_leiden}"
export EXPECTED_N_FEATURES="${EXPECTED_N_FEATURES:-49}"
export N_NEIGHBORS_VALUES="${N_NEIGHBORS_VALUES:-10,15,20,30,40,60}"
export METRIC="${METRIC:-euclidean}"
export WEIGHT_MODE="${WEIGHT_MODE:-exp_distance_median_scale}"
export PRECOMPUTE_SAMPLE_N="${PRECOMPUTE_SAMPLE_N:-0}"
export PRECOMPUTE_SAMPLE_SEED="${PRECOMPUTE_SAMPLE_SEED:-20260822}"
export STEP11_THREADS="${STEP11_THREADS:-16}"
export N_JOBS="${N_JOBS:-${STEP11_THREADS}}"
export LOKY_MAX_CPU_COUNT="${LOKY_MAX_CPU_COUNT:-${STEP11_THREADS}}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"

cd "${REPO_ROOT}"
"${PYTHON_BIN}" pipeline/step11_hlca_reference_projection/scripts/check_step11_hlca_reference_projection.py --check-reference-npz
"${PYTHON_BIN}" pipeline/step11_hlca_reference_projection/scripts/precompute_hlca_reference_graphs.py
