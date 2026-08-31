#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/step12_env.sh"

export OUTDIR="${SWEEP_DIR}"
export SUMMARY_DIR="${SWEEP_SUMMARY_DIR}"

mkdir -p "${SWEEP_DIR}" "${SWEEP_SUMMARY_DIR}"
cd "${REPO_ROOT}"
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/make_leiden_sweep_grid.py
