#!/usr/bin/env bash
set -euo pipefail

STEP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${STEP_DIR}/../.." && pwd)"
cd "${REPO_ROOT}"
source "${STEP_DIR}/step02_env.sh"

mkdir -p logs "${M_OUTBASE}" "${M_OUTBASE}/chunks" "${M_OUTBASE}/summary"

if ! command -v sbatch >/dev/null 2>&1; then
  echo "sbatch not found. Run this wrapper on Biowulf." >&2
  exit 2
fi

if [ "${N_CHUNKS}" -lt 1 ]; then
  echo "N_CHUNKS must be >= 1, got ${N_CHUNKS}" >&2
  exit 2
fi

input_job=$(sbatch --parsable pipeline/step02_pubmedbert_embedding/jobs/check_input.sbatch)
embed_job=$(sbatch --parsable --dependency=afterok:${input_job} --array=0-$((N_CHUNKS - 1)) pipeline/step02_pubmedbert_embedding/jobs/embed_pubmedbert_array.sbatch)
merge_job=$(sbatch --parsable --dependency=afterok:${embed_job} pipeline/step02_pubmedbert_embedding/jobs/merge_pubmedbert_m.sbatch)

echo "Submitted Step02 input-check job: ${input_job}"
echo "Submitted Step02 PubMedBERT chunk array job: ${embed_job}"
echo "Submitted Step02 merge/check job: ${merge_job}"
echo "Final M target: ${PUBMEDBERT_NPZ}"
