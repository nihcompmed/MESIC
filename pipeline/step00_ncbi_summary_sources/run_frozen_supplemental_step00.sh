#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${ROOT_DIR}"

PYTHON_BIN="${PYTHON_BIN:-python}"
OUTDIR="${OUTDIR:-results/step00_ncbi_summary_sources}"

"${PYTHON_BIN}" \
  pipeline/step00_ncbi_summary_sources/scripts/build_gene_universe.py \
  --output-dir "${OUTDIR}"

"${PYTHON_BIN}" \
  pipeline/step00_ncbi_summary_sources/scripts/build_ncbi_summary_comparison.py \
  --output-dir "${OUTDIR}" \
  --frozen-output "${OUTDIR}/gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv.gz"
