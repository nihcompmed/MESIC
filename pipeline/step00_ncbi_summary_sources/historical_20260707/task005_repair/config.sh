# Source this from the task folder on Biowulf.
# Intentionally no `set -euo pipefail`, so failed checks do not kill sinteractive.

TASK_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export TASK_DIR

if [ -z "${GENESPAR_ROOT:-}" ]; then
  if [ -d "/data/${USER}/GeneSPAR" ]; then
    export GENESPAR_ROOT="/data/${USER}/GeneSPAR"
  else
    export GENESPAR_ROOT="/vf/users/${USER}/GeneSPAR"
  fi
fi

export PYTHON_BIN="${PYTHON_BIN:-/data/${USER}/venvs/geneembed/bin/python}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-2}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-2}"

echo "TASK_DIR=${TASK_DIR}"
echo "GENESPAR_ROOT=${GENESPAR_ROOT}"
echo "PYTHON_BIN=${PYTHON_BIN}"
