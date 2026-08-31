#!/usr/bin/env bash
set -euo pipefail

STEP07_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${STEP07_DIR}/../.." && pwd)"

cd "${ROOT}"

export GENESPAR_ROOT="${GENESPAR_ROOT:-${ROOT}}"
export STEP07_DIR="${STEP07_DIR}"
export PUBMEDBERT_M_NPZ="${PUBMEDBERT_M_NPZ:-${ROOT}/results/step02_pubmedbert_embedding/genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz}"
export PUBMEDBERT_P_NPZ="${PUBMEDBERT_P_NPZ:-${ROOT}/results/step05_selected_basis/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz}"
export GENCODE_LABELS_TSV="${GENCODE_LABELS_TSV:-${STEP07_DIR}/input_data/genespar_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv}"
export OUTDIR="${GENE_CLASS_OUTBASE:-${ROOT}/results/step07_gene_class_prediction}"

export MIN_CLASS_COUNT="${GENE_CLASS_MIN_CLASS_COUNT:-20}"
export TOP_N_CLASSES="${TOP_N_CLASSES:-0}"
export N_SPLITS="${GENE_CLASS_N_SPLITS:-5}"
export N_REPEATS="${GENE_CLASS_N_REPEATS:-5}"
export SEED="${GENE_CLASS_SEED:-20260717}"
export N_JOBS="${GENE_CLASS_N_JOBS:-8}"
export LR_MAX_ITER="${LR_MAX_ITER:-5000}"
export RF_N_ESTIMATORS="${RF_N_ESTIMATORS:-500}"
export XGB_N_ESTIMATORS="${XGB_N_ESTIMATORS:-500}"
export XGB_MAX_DEPTH="${XGB_MAX_DEPTH:-4}"
export XGB_LEARNING_RATE="${XGB_LEARNING_RATE:-0.05}"
export XGB_SUBSAMPLE="${XGB_SUBSAMPLE:-0.9}"
export XGB_COLSAMPLE_BYTREE="${XGB_COLSAMPLE_BYTREE:-0.9}"
export SAVE_PREDICTIONS="${SAVE_PREDICTIONS:-1}"
export SAVE_PROBABILITIES="${SAVE_PROBABILITIES:-0}"
export FEATURES="${GENE_CLASS_FEATURES:-M,P}"
export CLASSIFIERS="${GENE_CLASS_CLASSIFIERS:-LR,RF,XGB}"

"${PYTHON_BIN:-python}" pipeline/step07_gene_class_prediction/scripts/run_gene_class_cv.py
"${PYTHON_BIN:-python}" pipeline/step07_gene_class_prediction/scripts/check_gene_class_results.py
