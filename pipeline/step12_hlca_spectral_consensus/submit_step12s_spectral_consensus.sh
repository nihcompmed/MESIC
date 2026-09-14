#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SPECTRAL_STAGE=consensus
source "${SCRIPT_DIR}/config.sh"

mkdir -p "${OUTDIR}" "${SUMMARY_DIR}" "${CELL_CONFIDENCE_DIR}" "${FINAL_LABEL_DIR}" "${FIGURE_DIR}" "${ARI_VECTOR_DIR}" "${LOG_DIR}"
"${PYTHON_BIN}" "${STEP12S_SCRIPT_DIR}/check_spectral_consensus_inputs.py"
"${PYTHON_BIN}" "${STEP12S_SCRIPT_DIR}/make_spectral_consensus_inputs.py"
"${PYTHON_BIN}" "${STEP12S_SCRIPT_DIR}/make_spectral_consensus_swarm.py"

swarm -f "${SWARM_FILE}" -g "${SWARM_GB}" -t "${SWARM_THREADS}" --time "${SWARM_WALLTIME}" --partition "${SWARM_PARTITION}" --logdir "${LOG_DIR}"

echo "After completion, run:"
echo "  bash pipeline/step12_hlca_spectral_consensus/run_step12s_collect_spectral_consensus.sh"
