#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${ROOT_DIR}"

PYTHON_BIN="${PYTHON_BIN:-python}"
SOURCE_TSV="${SOURCE_TSV:-results/step00_ncbi_summary_sources/current_redownload/summary/current_ncbi_summary_redownload_rows.tsv}"
OUTDIR="${OUTDIR:-results/step01_ncbi_summary_pubmedbert_input/current_redownload}"

"${PYTHON_BIN}" \
  pipeline/step01_ncbi_summary_pubmedbert_input/scripts/build_current_html_pubmedbert_input.py \
  --current-tsv "${SOURCE_TSV}" \
  --outdir "${OUTDIR}"
