#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

bash "${SCRIPT_DIR}/run_step11_audit.sh"

if [[ "${RUN_PRECOMPUTE:-0}" == "1" ]]; then
  bash "${SCRIPT_DIR}/run_step11_precompute_graphs.sh"
else
  echo "Step11 audit complete. Set RUN_PRECOMPUTE=1 to generate the KNN and Leiden graph caches."
fi
