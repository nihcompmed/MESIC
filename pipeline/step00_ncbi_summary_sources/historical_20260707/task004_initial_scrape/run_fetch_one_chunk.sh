#!/usr/bin/env bash
chunk_index="$1"
n_chunks="$2"
sleep_seconds="${3:-0.7}"
out_base="${4:-results/ncbi_rescrape_1000chunks_fixed_parser}"

cd "$(dirname "$0")"
source config.sh

"${PYTHON_BIN}" fetch_ncbi_chunk.py \
  --mapping "${out_base}/gene_to_ncbi_id_mapping.tsv" \
  --outdir "${out_base}/chunks" \
  --chunk-index "${chunk_index}" \
  --n-chunks "${n_chunks}" \
  --sleep "${sleep_seconds}"
