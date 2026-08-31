#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python}"

"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/compute_cardiomyocyte_mahalanobis.py"
"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/sweep_outlier_elasticnet.py"
