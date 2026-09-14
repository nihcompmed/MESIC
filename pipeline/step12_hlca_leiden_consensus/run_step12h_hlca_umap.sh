#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/step12_env.sh"

export UMAP_THREADS="${UMAP_THREADS:-4}"
export OMP_NUM_THREADS="${UMAP_THREADS}"
export MKL_NUM_THREADS="${UMAP_THREADS}"
export OPENBLAS_NUM_THREADS="${UMAP_THREADS}"
export LOKY_MAX_CPU_COUNT="${UMAP_THREADS}"

cd "${REPO_ROOT}"
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/compute_hlca_umap_from_step09.py "$@"
