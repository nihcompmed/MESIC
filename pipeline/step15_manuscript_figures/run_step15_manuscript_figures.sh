#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python}"
NODE_BIN="${NODE_BIN:-node}"

export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT_DIR}/.mplconfig}"

"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/step01_ncbi_summary_texts_plot_gene_summary_length_distribution.py"
"${NODE_BIN}" "${SCRIPT_DIR}/scripts/step04_rosspca_sweep_plot_k50_lambda_sweep.js"
"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/step07_gene_class_prediction/plot_gene_type_xgb_confusion_semantic_vs_sparse_gene_embeddings.py"
"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/step08_annotation_enrichment/plot_go_reactome_rnacentral_component_cards_7x6.py"
"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/step10_cardiomyocyte_outliers/plot_hcm_outliers_hcm_subset_components.py"
"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/step10_cardiomyocyte_outliers/plot_cardio_top1_outlier_component_profiles.py"
"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/step12_hlca_leiden_consensus/make_hlca_newp_four_panel_umap_heatmap.py"

bash "${ROOT_DIR}/pipeline/step13_hlca_multiclass_enet/plot_step13_hlca_multiclass_enet_panel.sh"
bash "${ROOT_DIR}/pipeline/step14_hlca_unknown_transfer/plot_step14_transfer_figures.sh"
