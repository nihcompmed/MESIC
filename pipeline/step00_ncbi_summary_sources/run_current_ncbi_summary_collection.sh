#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${ROOT_DIR}"

PYTHON_BIN="${PYTHON_BIN:-python}"
STEP00_OUTDIR="${STEP00_OUTDIR:-results/step00_ncbi_summary_sources}"
OUTBASE="${OUTBASE:-results/step00_ncbi_summary_sources/current_redownload}"
N_CHUNKS="${N_CHUNKS:-1000}"
FETCH_SLEEP="${FETCH_SLEEP:-0.7}"
FETCH_TIMEOUT="${FETCH_TIMEOUT:-30}"
FETCH_RETRIES="${FETCH_RETRIES:-2}"
RAW_HTML_DIR="${RAW_HTML_DIR:-}"

"${PYTHON_BIN}" \
  pipeline/step00_ncbi_summary_sources/scripts/build_gene_universe.py \
  --output-dir "${STEP00_OUTDIR}"

"${PYTHON_BIN}" \
  pipeline/step00_ncbi_summary_sources/scripts/map_symbols_to_ncbi_gene_ids.py \
  --symbols "${STEP00_OUTDIR}/gene_universe_n33703_symbols.txt" \
  --outdir "${OUTBASE}"

mkdir -p "${OUTBASE}/chunks"
for ((i = 0; i < N_CHUNKS; i++)); do
  cmd=(
    "${PYTHON_BIN}"
    pipeline/step00_ncbi_summary_sources/scripts/fetch_ncbi_summary_chunk.py
    --mapping "${OUTBASE}/gene_to_ncbi_id_mapping.tsv"
    --outdir "${OUTBASE}/chunks"
    --chunk-index "${i}"
    --n-chunks "${N_CHUNKS}"
    --sleep "${FETCH_SLEEP}"
    --timeout "${FETCH_TIMEOUT}"
    --retries "${FETCH_RETRIES}"
  )
  if [ -n "${RAW_HTML_DIR}" ]; then
    cmd+=(--raw-html-dir "${RAW_HTML_DIR}")
  fi
  "${cmd[@]}"
done

"${PYTHON_BIN}" \
  pipeline/step00_ncbi_summary_sources/scripts/collect_current_ncbi_summaries.py \
  --symbols "${STEP00_OUTDIR}/gene_universe_n33703_symbols.txt" \
  --chunks "${OUTBASE}/chunks" \
  --outdir "${OUTBASE}/summary"
