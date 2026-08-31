#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

LOG_DIR="${LOG_DIR:-${REPO_ROOT}/logs}"
SWARM_FILE="${SWARM_FILE:-${SCRIPT_DIR}/step11_hlca_reference_precompute.swarm}"
SWARM_GB="${SWARM_GB:-48}"
SWARM_THREADS="${SWARM_THREADS:-16}"
SWARM_WALLTIME="${SWARM_WALLTIME:-06:00:00}"
SWARM_PARTITION="${SWARM_PARTITION:-norm}"

mkdir -p "${LOG_DIR}"

printf 'cd %q && bash pipeline/step11_hlca_reference_projection/run_step11_precompute_graphs.sh > %q/step11_hlca_reference_precompute_${SLURM_JOB_ID}.log 2>&1\n' \
  "${REPO_ROOT}" \
  "${LOG_DIR}" \
  > "${SWARM_FILE}"

swarm -f "${SWARM_FILE}" -g "${SWARM_GB}" -t "${SWARM_THREADS}" --time "${SWARM_WALLTIME}" --partition "${SWARM_PARTITION}" --logdir "${LOG_DIR}"

echo "Submitted Step11 graph precompute. Inspect ${LOG_DIR} and results/step11_hlca_reference_projection/precompute after completion."
