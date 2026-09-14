#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SPECTRAL_STAGE=precompute
source "${SCRIPT_DIR}/config.sh"

mkdir -p "${OUTDIR}" "${SUMMARY_DIR}" "${LOG_DIR}"
: > "${SWARM_FILE}"
IFS=',' read -ra NN_VALUES <<< "${N_NEIGHBORS_VALUES}"
for nn in "${NN_VALUES[@]}"; do
  nn="${nn//[[:space:]]/}"
  [[ -z "${nn}" ]] && continue
  {
    printf 'cd %q && ' "${TASK_DIR}"
    printf 'export SPECTRAL_STAGE=precompute N_NEIGHBORS_VALUES=%q NEIGHBOR_CACHE_MAX_NN=%q PRECOMPUTE_SAMPLE_N=%q SPECTRAL_MAX_K=%q && ' \
      "${nn}" "${NEIGHBOR_CACHE_MAX_NN}" "${PRECOMPUTE_SAMPLE_N}" "${SPECTRAL_MAX_K}"
    printf 'bash %q > %q 2>&1\n' \
      "${TASK_DIR}/run_step12s_spectral_precompute.sh" \
      "${LOG_DIR}/spectral_precompute_nn${nn}_\${SLURM_JOB_ID}.log"
  } >> "${SWARM_FILE}"
done

swarm -f "${SWARM_FILE}" -g "${SWARM_GB}" -t "${SWARM_THREADS}" --time "${SWARM_WALLTIME}" --partition "${SWARM_PARTITION}" --logdir "${LOG_DIR}"

echo "After completion, inspect:"
echo "  ${OUTDIR}"
echo "  ${SUMMARY_DIR}"
