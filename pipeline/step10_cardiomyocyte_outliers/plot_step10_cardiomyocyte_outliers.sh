#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT}/.mplconfig}"

"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/plot_cardiomyocyte_outlier_summary.py" "$@"
