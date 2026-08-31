#!/usr/bin/env bash
set -euo pipefail

STEP09_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${STEP09_DIR}/../.." && pwd)"

cd "${ROOT}"

HLCA_BANOVICH_CSR_NPZ="${HLCA_BANOVICH_CSR_NPZ:-${ROOT}/external_artifacts/hlca_banovich_kropski/banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz}"
P_NPZ="${P_NPZ:-${ROOT}/results/step05_selected_basis/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz}"
CORE_GENES_TSV="${CORE_GENES_TSV:-${ROOT}/results/step06_component_core_genes/selected_component_core_genes_long.tsv}"
OUTDIR="${STEP09_HLCA_OUTDIR:-${ROOT}/results/step09_expression_projection/hlca_banovich_kropski}"

"${PYTHON_BIN:-python}" pipeline/step09_expression_projection/scripts/project_expression_to_z.py \
  --input "${HLCA_BANOVICH_CSR_NPZ}" \
  --input-format csr-npz \
  --input-label "external_artifacts/hlca_banovich_kropski/banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz" \
  --gene-key genes \
  --cell-key cell_ids \
  --p-npz "${P_NPZ}" \
  --p-label "results/step05_selected_basis/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz" \
  --core-genes-tsv "${CORE_GENES_TSV}" \
  --core-label "results/step06_component_core_genes/selected_component_core_genes_long.tsv" \
  --outdir "${OUTDIR}" \
  --output-prefix "hlca_banovich_kropski_seed021_corefiltered" \
  --z-npz-name "banovich_newP_corefiltered_for_leiden_precompute.npz" \
  --match-order x \
  --p-dtype float32 \
  --stats-dtype float32 \
  --drop-zero-core-overlap \
  --expected-n-features 49
