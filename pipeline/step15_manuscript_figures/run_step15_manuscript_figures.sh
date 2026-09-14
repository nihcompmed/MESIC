#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python}"

REFRESH_PLOTTING_DATA="${REFRESH_PLOTTING_DATA:-0}"
RUN_NOTEBOOKS="${RUN_NOTEBOOKS:-1}"
REQUIRE_UPSTREAM_SOURCE_INPUTS="${REQUIRE_UPSTREAM_SOURCE_INPUTS:-0}"
FIGURE5_REQUIRE_SPECTRAL_PROVENANCE="${FIGURE5_REQUIRE_SPECTRAL_PROVENANCE:-0}"
FIGURE5_SPECTRAL_NN30_FINAL_LABELS="${FIGURE5_SPECTRAL_NN30_FINAL_LABELS:-}"
FIGURE5_REBUILD_FROM_UPSTREAM="${FIGURE5_REBUILD_FROM_UPSTREAM:-${REQUIRE_UPSTREAM_SOURCE_INPUTS}}"
FIGURE5_UMAP_SOURCE="${FIGURE5_UMAP_SOURCE:-}"
FIGURE5_ANNOTATION_SOURCE_NPZ="${FIGURE5_ANNOTATION_SOURCE_NPZ:-}"

export MPLCONFIGDIR="${MPLCONFIGDIR:-${TMPDIR:-/tmp}/mesic_matplotlib_cache}"
mkdir -p "${MPLCONFIGDIR}"

cd "${ROOT_DIR}"

echo "GENESPAR_ROOT=${GENESPAR_ROOT:-${ROOT_DIR}}"
echo "PYTHON_BIN=${PYTHON_BIN}"
echo "REFRESH_PLOTTING_DATA=${REFRESH_PLOTTING_DATA}"
echo "RUN_NOTEBOOKS=${RUN_NOTEBOOKS}"
echo "REQUIRE_UPSTREAM_SOURCE_INPUTS=${REQUIRE_UPSTREAM_SOURCE_INPUTS}"
echo "FIGURE5_REBUILD_FROM_UPSTREAM=${FIGURE5_REBUILD_FROM_UPSTREAM}"
echo "FIGURE5_REQUIRE_SPECTRAL_PROVENANCE=${FIGURE5_REQUIRE_SPECTRAL_PROVENANCE}"
if [ -n "${FIGURE5_SPECTRAL_NN30_FINAL_LABELS}" ]; then
    echo "FIGURE5_SPECTRAL_NN30_FINAL_LABELS=${FIGURE5_SPECTRAL_NN30_FINAL_LABELS}"
fi
if [ -n "${FIGURE5_UMAP_SOURCE}" ]; then
    echo "FIGURE5_UMAP_SOURCE=${FIGURE5_UMAP_SOURCE}"
fi
if [ -n "${FIGURE5_ANNOTATION_SOURCE_NPZ}" ]; then
    echo "FIGURE5_ANNOTATION_SOURCE_NPZ=${FIGURE5_ANNOTATION_SOURCE_NPZ}"
fi

if [ "${REFRESH_PLOTTING_DATA}" = "1" ]; then
    figure5_args=()
    if [ "${FIGURE5_REQUIRE_SPECTRAL_PROVENANCE}" = "1" ]; then
        figure5_args+=(--require-spectral-provenance)
    fi
    if [ -n "${FIGURE5_SPECTRAL_NN30_FINAL_LABELS}" ]; then
        figure5_args+=(--spectral-nn30-final-labels "${FIGURE5_SPECTRAL_NN30_FINAL_LABELS}")
    fi

    "${PYTHON_BIN}" pipeline/step07_gene_class_prediction/scripts/export_figure2_gene_type_confusion_matrices.py --strict-existing
    "${PYTHON_BIN}" pipeline/step08_annotation_enrichment/scripts/export_figure3_component_cards_9x5_plotting_table.py
    "${PYTHON_BIN}" figure_plotting/scripts/figure4_hcm_outliers_hcm_subset_components_from_step10.py \
        --plotting-data-out figure_plotting/data/figure4_hcm_outliers_hcm_subset_components.tsv
    if [ "${FIGURE5_REBUILD_FROM_UPSTREAM}" = "1" ]; then
        upstream_figure5_args=()
        if [ -n "${FIGURE5_SPECTRAL_NN30_FINAL_LABELS}" ]; then
            upstream_figure5_args+=(--spectral-nn30-final-labels "${FIGURE5_SPECTRAL_NN30_FINAL_LABELS}")
        fi
        if [ -n "${FIGURE5_UMAP_SOURCE}" ]; then
            upstream_figure5_args+=(--umap-source "${FIGURE5_UMAP_SOURCE}")
        fi
        if [ -n "${FIGURE5_ANNOTATION_SOURCE_NPZ}" ]; then
            upstream_figure5_args+=(--annotation-source-npz "${FIGURE5_ANNOTATION_SOURCE_NPZ}")
        fi
        "${PYTHON_BIN}" figure_plotting/scripts/figure5_hlca_umap_inputs_from_upstream.py "${upstream_figure5_args[@]}"
    else
        "${PYTHON_BIN}" figure_plotting/scripts/figure5_hlca_umap_inputs_from_step12.py "${figure5_args[@]}"
    fi
    "${PYTHON_BIN}" pipeline/step13_hlca_multiclass_enet/scripts/export_figure6_hlca_enet_weights.py --strict-existing
    "${PYTHON_BIN}" pipeline/step14_hlca_unknown_transfer/scripts/export_figure7_hlca_unknown_transfer_composition.py --strict-existing
fi

if [ "${REQUIRE_UPSTREAM_SOURCE_INPUTS}" = "1" ]; then
    "${PYTHON_BIN}" pipeline/step15_manuscript_figures/scripts/audit_figure_plotting_contract.py \
        --require-upstream-source-inputs
else
    "${PYTHON_BIN}" pipeline/step15_manuscript_figures/scripts/audit_figure_plotting_contract.py
fi

if [ "${RUN_NOTEBOOKS}" = "1" ]; then
    "${PYTHON_BIN}" pipeline/step15_manuscript_figures/scripts/run_figure_plotting_notebooks.py
else
    echo "Skipping notebook execution because RUN_NOTEBOOKS=${RUN_NOTEBOOKS}"
fi
