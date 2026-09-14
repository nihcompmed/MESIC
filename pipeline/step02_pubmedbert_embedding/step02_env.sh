#!/usr/bin/env bash

# Source from the repository root or from Step02 scripts/jobs:
#   source pipeline/step02_pubmedbert_embedding/step02_env.sh

export STEP02_DIR="${STEP02_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
export GENESPAR_REPO_ROOT="${GENESPAR_REPO_ROOT:-$(cd "${STEP02_DIR}/../.." && pwd)}"

if [ -z "${PYTHON_BIN:-}" ]; then
  export PYTHON_BIN="$(command -v python)"
fi

export INPUT_TSV="${INPUT_TSV:-${GENESPAR_REPO_ROOT}/results/step01_ncbi_summary_pubmedbert_input/n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv}"
export TEXT_COLUMN="${TEXT_COLUMN:-embedding_text_summary_only}"
export GENE_COLUMN="${GENE_COLUMN:-gene_name}"
export EXPECTED_INPUT_ROWS="${EXPECTED_INPUT_ROWS-21788}"
export EXPECTED_INPUT_SHA256="${EXPECTED_INPUT_SHA256-65fc3b5b4a7158835d6a75c15f2f1b841668148393e90b06574cfc48034c854a}"

export PUBMEDBERT_MODEL="${PUBMEDBERT_MODEL:-microsoft/BiomedNLP-PubMedBERT-base-uncased-abstract-fulltext}"
export PUBMEDBERT_MODEL_REVISION="${PUBMEDBERT_MODEL_REVISION:-e1354b7a3a09615f6aba48dfad4b7a613eef7062}"
export PUBMEDBERT_TAG="${PUBMEDBERT_TAG:-pubmedbert_base_uncased_abstract_fulltext}"
if [ -z "${HF_HOME:-}" ]; then
  if [ -d "/data/${USER}" ]; then
    export HF_HOME="/data/${USER}/hf_cache"
  else
    export HF_HOME="${HOME}/.cache/huggingface"
  fi
fi
export TRANSFORMERS_CACHE="${TRANSFORMERS_CACHE:-${HF_HOME}/transformers}"
export HF_LOCAL_FILES_ONLY="${HF_LOCAL_FILES_ONLY:-0}"

export POOLING="${POOLING:-mean}"
export MAX_LENGTH="${MAX_LENGTH:-512}"
export BATCH_SIZE="${BATCH_SIZE:-32}"
export N_CHUNKS="${N_CHUNKS:-20}"
export PUBMEDBERT_USE_FP16="${PUBMEDBERT_USE_FP16:-1}"
export OVERWRITE_CHUNKS="${OVERWRITE_CHUNKS:-0}"

export RESULT_DIR="${RESULT_DIR:-${GENESPAR_REPO_ROOT}/results}"
export M_OUTBASE="${M_OUTBASE:-${RESULT_DIR}/step02_pubmedbert_embedding}"
export PUBMEDBERT_NPZ="${PUBMEDBERT_NPZ:-${M_OUTBASE}/genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz}"
export EXPECTED_N_GENES="${EXPECTED_N_GENES-${EXPECTED_INPUT_ROWS}}"
export EXPECTED_EMBEDDING_DIM="${EXPECTED_EMBEDDING_DIM-768}"
export EXPECTED_NPZ_SHA256="${EXPECTED_NPZ_SHA256-}"
export PUBMEDBERT_SUMMARY_BASENAME="${PUBMEDBERT_SUMMARY_BASENAME:-pubmedbert_clean_n${EXPECTED_N_GENES}_summary_only_embedding_summary}"

echo "GENESPAR_REPO_ROOT=${GENESPAR_REPO_ROOT}"
echo "INPUT_TSV=${INPUT_TSV}"
echo "PUBMEDBERT_MODEL=${PUBMEDBERT_MODEL}"
echo "PUBMEDBERT_MODEL_REVISION=${PUBMEDBERT_MODEL_REVISION}"
echo "PUBMEDBERT_NPZ=${PUBMEDBERT_NPZ}"
