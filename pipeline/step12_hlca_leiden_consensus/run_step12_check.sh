#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/step12_env.sh"

cd "${REPO_ROOT}"
"${PYTHON_BIN}" pipeline/step12_hlca_leiden_consensus/scripts/check_step12_hlca_leiden_consensus.py "$@"
