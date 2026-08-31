#!/usr/bin/env bash
set -euo pipefail

CHUNK_INDEX="${1:?Usage: bash run_pubmedbert_chunk.sh <chunk_index> <n_chunks>}"
N_CHUNKS_ARG="${2:?Usage: bash run_pubmedbert_chunk.sh <chunk_index> <n_chunks>}"

STEP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${STEP_DIR}/step02_env.sh"
export N_CHUNKS="${N_CHUNKS_ARG}"

mkdir -p "${M_OUTBASE}/chunks" "${GENESPAR_REPO_ROOT}/logs"

EXTRA_ARGS=()
if [ "${PUBMEDBERT_USE_FP16}" = "1" ]; then
  EXTRA_ARGS+=("--use-fp16")
fi
if [ "${OVERWRITE_CHUNKS:-0}" = "1" ]; then
  EXTRA_ARGS+=("--overwrite")
fi
if [ "${HF_LOCAL_FILES_ONLY:-0}" = "1" ]; then
  EXTRA_ARGS+=("--local-files-only")
fi
if [ -n "${PUBMEDBERT_MODEL_REVISION:-}" ]; then
  EXTRA_ARGS+=("--model-revision" "${PUBMEDBERT_MODEL_REVISION}")
fi

if command -v /usr/bin/time >/dev/null 2>&1; then
  TIME_PREFIX=(/usr/bin/time -v)
else
  TIME_PREFIX=()
fi

"${TIME_PREFIX[@]}" "${PYTHON_BIN}" "${STEP_DIR}/scripts/embed_pubmedbert_chunk.py" \
  --input-tsv "${INPUT_TSV}" \
  --outbase "${M_OUTBASE}" \
  --model-name "${PUBMEDBERT_MODEL}" \
  --model-tag "${PUBMEDBERT_TAG}" \
  --chunk-index "${CHUNK_INDEX}" \
  --n-chunks "${N_CHUNKS_ARG}" \
  --batch-size "${BATCH_SIZE}" \
  --max-length "${MAX_LENGTH}" \
  --pooling "${POOLING}" \
  --text-column "${TEXT_COLUMN}" \
  --gene-column "${GENE_COLUMN}" \
  "${EXTRA_ARGS[@]}"
