#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python}"

export MPLCONFIGDIR="${MPLCONFIGDIR:-${ROOT_DIR}/.mplconfig}"

"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/plot_annlevel2_unknown_newp_transfer_composition.py"
"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/make_annlevel2_unknown_newp_transfer_uncertainty_density.py"
"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/make_annlevel2_unknown_newp_transfer_z_umap_four_panel.py"
"${PYTHON_BIN}" "${SCRIPT_DIR}/scripts/make_annlevel2_unknown_newp_transfer_combined_2x3.py"
