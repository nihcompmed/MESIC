#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python}"

export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT_DIR}/.mplconfig}"
export KNN_N_JOBS="${KNN_N_JOBS:-${SLURM_CPUS_PER_TASK:-1}}"

"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/run_annlevel2_knn_transfer.py" \
  --reference-npz "${REFERENCE_SCANVI_NPZ:-${ROOT_DIR}/results/step14_hlca_unknown_transfer/reference_scanvi/banovich_reference_obsm_cache.npz}" \
  --reference-key "${REFERENCE_SCANVI_KEY:-X_scanvi_emb}" \
  --query-npz "${QUERY_SCANVI_NPZ:-${ROOT_DIR}/results/step14_hlca_unknown_transfer/query_cache/hlca_annlevel2_unknown_scanvi.npz}" \
  --query-key "${QUERY_SCANVI_KEY:-X_scanvi_emb}" \
  --reference-labels-tsv "${REFERENCE_LABELS_TSV:-${ROOT_DIR}/results/step14_hlca_unknown_transfer/reference_scanvi/banovich_reference_labels.tsv}" \
  --reference-label-col "${REFERENCE_LABEL_COL:-ann_level_2}" \
  --query-metadata-tsv "${QUERY_METADATA_TSV:-${ROOT_DIR}/results/step14_hlca_unknown_transfer/query_cache/hlca_annlevel2_unknown_metadata.tsv.gz}" \
  --outdir "${SCANVI_TRANSFER_OUTDIR:-${ROOT_DIR}/results/step14_hlca_unknown_transfer/scanvi_ann_level_2_k50_u0p2_hlca_euclidean}" \
  --prefix "${SCANVI_TRANSFER_PREFIX:-scanvi_ann_level_2}" \
  --feature-space-name "${SCANVI_FEATURE_SPACE_NAME:-scanvi}" \
  "$@"
