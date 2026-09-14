#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${ROOT_DIR}"

PYTHON_BIN="${PYTHON_BIN:-python}"
RUN_STAMP="${RUN_STAMP:-$(date +%Y%m%d)}"
RUN_DATE="${RUN_DATE:-$(date +%F)}"
OUTBASE="${OUTBASE:-results/step00_ncbi_summary_sources/current_ftp_${RUN_STAMP}}"
RAW_DIR="${RAW_DIR:-${OUTBASE}/raw_downloads}"
GENE_SUMMARY_URL="${GENE_SUMMARY_URL:-https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_summary.gz}"
GENE_INFO_URL="${GENE_INFO_URL:-https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz}"

mkdir -p "${RAW_DIR}"

curl -sS -L -f "${GENE_SUMMARY_URL}" -o "${RAW_DIR}/gene_summary.gz"
curl -sS -L -f "${GENE_INFO_URL}" -o "${RAW_DIR}/Homo_sapiens.gene_info.gz"

"${PYTHON_BIN}" \
  pipeline/step00_ncbi_summary_sources/scripts/build_current_ncbi_ftp_summary_sources.py \
  --gene-summary "${RAW_DIR}/gene_summary.gz" \
  --gene-summary-url "${GENE_SUMMARY_URL}" \
  --gene-info "${RAW_DIR}/Homo_sapiens.gene_info.gz" \
  --gene-info-url "${GENE_INFO_URL}" \
  --output-dir "${OUTBASE}" \
  --run-date "${RUN_DATE}"
