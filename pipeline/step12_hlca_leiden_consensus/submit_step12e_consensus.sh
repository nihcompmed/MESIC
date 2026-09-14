#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/step12_env.sh"

export OUTDIR="${CONSENSUS_DIR}"
export SUMMARY_DIR="${CONSENSUS_SUMMARY_DIR}"
export FIGURE_DIR="${CONSENSUS_FIGURE_DIR}"
export SWARM_FILE="${CONSENSUS_SWARM_FILE}"

mkdir -p "${CONSENSUS_DIR}" "${CONSENSUS_SUMMARY_DIR}" "${CELL_CONFIDENCE_DIR}" "${FINAL_LABEL_DIR}" "${CONSENSUS_FIGURE_DIR}" "${ARI_VECTOR_DIR}" "${LOG_DIR}"
cd "${REPO_ROOT}"
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/check_inputs.py --stage consensus
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/make_consensus_inputs.py
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/make_consensus_swarm.py

swarm -f "${CONSENSUS_SWARM_FILE}" -g "${CONSENSUS_SWARM_GB}" -t "${CONSENSUS_SWARM_THREADS}" --time "${CONSENSUS_SWARM_WALLTIME}" --partition "${CONSENSUS_SWARM_PARTITION}" --logdir "${LOG_DIR}"

echo "Submitted Step12e consensus run. After completion, run pipeline/step12_hlca_leiden_consensus/run_step12f_collect_consensus.sh"
