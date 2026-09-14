#!/usr/bin/env bash
set -euo pipefail

STEP07_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${STEP07_DIR}/../.." && pwd)"

cd "${ROOT}"

export MESIC_ROOT="${MESIC_ROOT:-${ROOT}}"
export STEP07_DIR="${STEP07_DIR}"
export PUBMEDBERT_M_NPZ="${PUBMEDBERT_M_NPZ:-${ROOT}/results/step02_pubmedbert_embedding/genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz}"
export PUBMEDBERT_P_NPZ="${PUBMEDBERT_P_NPZ:-${ROOT}/results/step05_selected_basis/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz}"
export OUTDIR="${GENE_CLASS_SMOKE_OUTBASE:-${ROOT}/results/step07_gene_class_prediction_smoke_lr_2fold}"
export GENCODE_GTF="${GENCODE_GTF:-${ROOT}/external_artifacts/gencode/gencode.v50.annotation.gtf.gz}"
export EXPECTED_GENCODE_SHA="${EXPECTED_GENCODE_SHA:-83fba3e9b03f0b8c958f3595c6c350adc55f468abf8b0e47b6d5284cfe13a453}"
export GENCODE_LABEL_OUTDIR="${GENCODE_LABEL_OUTDIR:-${OUTDIR}/label_input}"
export GENCODE_LABELS_TSV="${GENCODE_LABELS_TSV:-${GENCODE_LABEL_OUTDIR}/mesic_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv}"

export MIN_CLASS_COUNT="${GENE_CLASS_MIN_CLASS_COUNT:-20}"
export TOP_N_CLASSES="${TOP_N_CLASSES:-0}"
export N_SPLITS=2
export N_REPEATS=1
export SEED="${GENE_CLASS_SEED:-20260717}"
export N_JOBS="${GENE_CLASS_N_JOBS:-8}"
export LR_MAX_ITER="${LR_MAX_ITER:-2000}"
export SAVE_PREDICTIONS=0
export SAVE_PROBABILITIES=0
export FEATURES=M,P
export CLASSIFIERS=LR

if [ ! -s "${GENCODE_GTF}" ]; then
  printf '%s\n' "Missing GENCODE v50 GTF: ${GENCODE_GTF}" >&2
  printf '%s\n' "Download from: https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz" >&2
  exit 1
fi

if command -v sha256sum >/dev/null 2>&1; then
  observed_gencode_sha="$(sha256sum "${GENCODE_GTF}" | awk '{print $1}')"
else
  observed_gencode_sha="$(shasum -a 256 "${GENCODE_GTF}" | awk '{print $1}')"
fi
if [ "${observed_gencode_sha}" != "${EXPECTED_GENCODE_SHA}" ]; then
  printf '%s\n' "GENCODE v50 GTF SHA256 mismatch for ${GENCODE_GTF}" >&2
  printf '%s\n' "Expected: ${EXPECTED_GENCODE_SHA}" >&2
  printf '%s\n' "Observed: ${observed_gencode_sha}" >&2
  exit 1
fi

if [ ! -s "${GENCODE_LABELS_TSV}" ]; then
  "${PYTHON_BIN:-python}" pipeline/step07_gene_class_prediction/scripts/build_gencode_v50_gene_type_labels.py \
    --basis-npz "${PUBMEDBERT_P_NPZ}" \
    --gencode-gtf "${GENCODE_GTF}" \
    --outdir "${GENCODE_LABEL_OUTDIR}"
fi

"${PYTHON_BIN:-python}" pipeline/step07_gene_class_prediction/scripts/run_gene_class_cv.py
"${PYTHON_BIN:-python}" pipeline/step07_gene_class_prediction/scripts/check_gene_class_results.py --outdir "${OUTDIR}" --skip-expected
