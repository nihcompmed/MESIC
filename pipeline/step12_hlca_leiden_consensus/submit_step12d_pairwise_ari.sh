#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/step12_env.sh"

export OUTDIR="${PAIRWISE_DIR}"
export SUMMARY_DIR="${PAIRWISE_SUMMARY_DIR}"
export FIGURE_DIR="${PAIRWISE_FIGURE_DIR}"

mkdir -p "${PAIRWISE_DIR}" "${PAIRWISE_SUMMARY_DIR}" "${PAIRWISE_FIGURE_DIR}" "${LOG_DIR}"
cd "${REPO_ROOT}"
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/check_inputs.py --stage pairwise
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/make_candidate_panel.py
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/prepare_exact_pairwise_inputs.py
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/make_exact_pairwise_swarm.py

swarm -f "${EXACT_PAIRWISE_SWARM_FILE}" -g "${EXACT_SWARM_GB}" -t "${EXACT_SWARM_THREADS}" --time "${EXACT_SWARM_WALLTIME}" --partition "${EXACT_SWARM_PARTITION}" --logdir "${LOG_DIR}"

echo "Submitted Step12d exact pairwise ARI. After completion, run pipeline/step12_hlca_leiden_consensus/run_step12d_collect_pairwise_ari.sh"
