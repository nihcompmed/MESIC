#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/step12_env.sh"

export OUTDIR="${SEED_OUTCOME_DIR}"
export TABLE_DIR="${SEED_OUTCOME_TABLE_DIR}"
export FIGURE_DIR="${SEED_OUTCOME_FIGURE_DIR}"

mkdir -p "${SEED_OUTCOME_DIR}" "${SEED_OUTCOME_TABLE_DIR}" "${SEED_OUTCOME_FIGURE_DIR}"
cd "${REPO_ROOT}"
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/analyze_seed_outcomes_by_nn.py
