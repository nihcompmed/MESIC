#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SPECTRAL_STAGE=precompute
source "${SCRIPT_DIR}/config.sh"

mkdir -p "${OUTDIR}" "${SUMMARY_DIR}" "${LOG_DIR}"
"${PYTHON_BIN}" "${STEP12S_SCRIPT_DIR}/check_spectral_precompute_inputs.py"
"${PYTHON_BIN}" "${STEP12S_SCRIPT_DIR}/precompute_spectral_embeddings.py"
