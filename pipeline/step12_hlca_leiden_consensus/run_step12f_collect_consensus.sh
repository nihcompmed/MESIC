#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/step12_env.sh"

export OUTDIR="${CONSENSUS_DIR}"
export SUMMARY_DIR="${CONSENSUS_SUMMARY_DIR}"
export FIGURE_DIR="${CONSENSUS_FIGURE_DIR}"

cd "${REPO_ROOT}"
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/collect_leiden_consensus.py
