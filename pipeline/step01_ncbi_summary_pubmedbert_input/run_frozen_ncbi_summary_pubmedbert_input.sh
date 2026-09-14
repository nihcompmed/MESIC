#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${ROOT_DIR}"

PYTHON_BIN="${PYTHON_BIN:-python}"
OUTDIR="${OUTDIR:-results/step01_ncbi_summary_pubmedbert_input}"

"${PYTHON_BIN}" \
  pipeline/step01_ncbi_summary_pubmedbert_input/scripts/build_frozen_ncbi_summary_pubmedbert_input.py \
  --output-dir "${OUTDIR}"
