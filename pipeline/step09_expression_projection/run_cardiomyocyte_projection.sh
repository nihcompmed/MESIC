#!/usr/bin/env bash
set -euo pipefail

STEP09_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${STEP09_DIR}/../.." && pwd)"

cd "${ROOT}"

CARDIOMYOCYTE_H5AD="${CARDIOMYOCYTE_H5AD:-${ROOT}/external_artifacts/cardiomyocyte/sample_heart_data.h5ad}"
P_NPZ="${P_NPZ:-${ROOT}/results/step05_selected_basis/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz}"
CORE_GENES_TSV="${CORE_GENES_TSV:-${ROOT}/results/step06_component_core_genes/selected_component_core_genes_long.tsv}"
OUTDIR="${STEP09_CARDIOMYOCYTE_OUTDIR:-${ROOT}/results/step09_expression_projection/cardiomyocyte}"

"${PYTHON_BIN:-python}" pipeline/step09_expression_projection/scripts/project_expression_to_z.py \
  --input "${CARDIOMYOCYTE_H5AD}" \
  --input-format h5ad \
  --input-label "external_artifacts/cardiomyocyte/sample_heart_data.h5ad" \
  --gene-key "var/_index" \
  --cell-key "obs/_index" \
  --p-npz "${P_NPZ}" \
  --p-label "results/step05_selected_basis/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz" \
  --core-genes-tsv "${CORE_GENES_TSV}" \
  --core-label "results/step06_component_core_genes/selected_component_core_genes_long.tsv" \
  --outdir "${OUTDIR}" \
  --output-prefix "cardiomyocyte_seed021" \
  --z-npz-name "z_cell_k50_ls1_seed021.npz" \
  --match-order p \
  --p-dtype float64 \
  --stats-dtype float64 \
  --expected-n-features 50
