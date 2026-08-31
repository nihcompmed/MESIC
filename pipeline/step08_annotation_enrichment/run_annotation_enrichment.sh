#!/usr/bin/env bash
set -euo pipefail

STEP08_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${STEP08_DIR}/../.." && pwd)"

cd "${ROOT}"

export ANNOTATION_ENRICHMENT_OUTBASE="${ANNOTATION_ENRICHMENT_OUTBASE:-${ROOT}/results/step08_annotation_enrichment}"

"${PYTHON_BIN:-python}" pipeline/step08_annotation_enrichment/scripts/run_go_reactome_rnacentral_enrichment.py
"${PYTHON_BIN:-python}" pipeline/step08_annotation_enrichment/scripts/audit_summary_text_phrase_enrichment.py
"${PYTHON_BIN:-python}" pipeline/step08_annotation_enrichment/scripts/check_step08_enrichment.py
