#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/step12_env.sh"

export OUTDIR="${PAIRWISE_DIR}"
export SUMMARY_DIR="${PAIRWISE_SUMMARY_DIR}"
export FIGURE_DIR="${PAIRWISE_FIGURE_DIR}"

cd "${REPO_ROOT}"
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/collect_exact_pairwise_ari.py
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/plot_pairwise_ari_survival_by_nn.py
