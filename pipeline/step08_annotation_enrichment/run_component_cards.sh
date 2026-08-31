#!/usr/bin/env bash
set -euo pipefail

STEP08_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${STEP08_DIR}/../.." && pwd)"

cd "${ROOT}"

export COMPONENT_THEME_INPUT_DIR="${COMPONENT_THEME_INPUT_DIR:-${ROOT}/results/step08_annotation_enrichment}"
export COMPONENT_CARD_FIGDIR="${COMPONENT_CARD_FIGDIR:-${ROOT}/results/step08_annotation_enrichment/figures}"

"${PYTHON_BIN:-python}" pipeline/step08_annotation_enrichment/scripts/make_go_reactome_component_cards.py
