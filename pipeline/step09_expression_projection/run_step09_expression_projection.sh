#!/usr/bin/env bash
set -euo pipefail

STEP09_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

"${STEP09_DIR}/run_cardiomyocyte_projection.sh"
"${STEP09_DIR}/run_hlca_banovich_kropski_projection.sh"
