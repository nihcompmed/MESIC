#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SPECTRAL_STAGE=assignment
source "${SCRIPT_DIR}/config.sh" >/dev/null

"${PYTHON_BIN}" "${STEP12S_SCRIPT_DIR}/collect_spectral_assignment.py"
