#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${ROOT_DIR}"

PYTHON_BIN="${PYTHON_BIN:-python}"
RUN_STAMP="${RUN_STAMP:-$(date +%Y%m%d)}"
SOURCE_TSV="${SOURCE_TSV:-results/step00_ncbi_summary_sources/current_ftp_${RUN_STAMP}/current_ncbi_ftp_gene_summary_exact_symbol_n33703.tsv}"
OUTDIR="${OUTDIR:-results/step01_ncbi_summary_pubmedbert_input/current_ftp_${RUN_STAMP}}"

"${PYTHON_BIN}" \
  pipeline/step01_ncbi_summary_pubmedbert_input/scripts/build_current_ncbi_ftp_pubmedbert_input.py \
  --source-tsv "${SOURCE_TSV}" \
  --outdir "${OUTDIR}"
