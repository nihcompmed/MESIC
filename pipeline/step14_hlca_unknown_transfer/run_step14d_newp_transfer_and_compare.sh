#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python}"

export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT_DIR}/.mplconfig}"
export KNN_N_JOBS="${KNN_N_JOBS:-${SLURM_CPUS_PER_TASK:-8}}"

"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/run_annlevel2_unknown_newp_local_transfer.py" "$@"
