#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/step12_env.sh"

export OUTDIR="${SWEEP_DIR}"
export SUMMARY_DIR="${SWEEP_SUMMARY_DIR}"

mkdir -p "${SWEEP_DIR}" "${SWEEP_SUMMARY_DIR}" "${LOG_DIR}" "${PARTITION_NPZ_DIR}" "${PARTITION_TSV_DIR}" "${METADATA_DIR}" "${CLUSTER_COUNT_DIR}"
cd "${REPO_ROOT}"
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/make_leiden_sweep_grid.py
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/check_inputs.py --stage sweep
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/make_leiden_swarms.py

swarm -f "${SWARM_FILE}" -g "${SWARM_GB}" -t "${SWARM_THREADS}" --time "${SWARM_WALLTIME}" --partition "${SWARM_PARTITION}" --logdir "${LOG_DIR}"

echo "Submitted Step12a Leiden sweep. After completion, run pipeline/step12_hlca_leiden_consensus/run_step12b_collect_sweep.sh"
