#!/usr/bin/env bash
set -euo pipefail

STEP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${STEP_DIR}/../.." && pwd)"
cd "${REPO_ROOT}"
source "${STEP_DIR}/step03_env.sh"

mkdir -p logs "${HORN_CHUNK_DIR}" "${HORN_SUMMARY_DIR}"

if ! command -v sbatch >/dev/null 2>&1; then
  echo "sbatch not found. Run this wrapper on Biowulf." >&2
  exit 2
fi
if [ ! -s "${PUBMEDBERT_NPZ}" ]; then
  echo "Missing cleaned PubMedBERT M: ${PUBMEDBERT_NPZ}" >&2
  echo "Run Step02 first." >&2
  exit 2
fi
if [ "${HORN_N_CHUNKS}" -lt 1 ]; then
  echo "HORN_N_CHUNKS must be >= 1, got ${HORN_N_CHUNKS}" >&2
  exit 2
fi

"${PYTHON_BIN}" pipeline/step02_pubmedbert_embedding/scripts/check_pubmedbert_m.py

horn_job=$(sbatch --parsable --array=0-$((HORN_N_CHUNKS - 1)) pipeline/step03_horn_parallel_analysis/jobs/horn_chunk_array.sbatch)
collect_job=$(sbatch --parsable --dependency=afterok:${horn_job} pipeline/step03_horn_parallel_analysis/jobs/collect_horn.sbatch)

echo "Submitted Step03 Horn array job: ${horn_job}"
echo "Submitted Step03 collect/check job: ${collect_job}"
echo "Horn result target: ${HORN_JSON}"
