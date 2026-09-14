#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SPECTRAL_STAGE=consensus
source "${SCRIPT_DIR}/config.sh" >/dev/null

"${PYTHON_BIN}" "${STEP12S_SCRIPT_DIR}/collect_spectral_consensus.py"

echo
echo "Consensus outputs:"
ls -lh "${SUMMARY_DIR}"/consensus_setting_summary.tsv
ls -lh "${SUMMARY_DIR}"/final_label_counts_by_threshold.tsv
ls -lh "${FINAL_LABEL_DIR}"/final_consensus_labels__*.tsv
ls -lh "${CELL_CONFIDENCE_DIR}"/cell_consensus_confidence__*.tsv
