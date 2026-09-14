#!/usr/bin/env bash

STEP12S_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${STEP12S_DIR}/../.." && pwd)"
STEP12S_SCRIPT_DIR="${STEP12S_DIR}/scripts"

DEFAULT_PYTHON_BIN="/data/${USER}/conda/envs/genespar_jaxgpu/bin/python"
if [[ ! -x "${DEFAULT_PYTHON_BIN}" && -x "/opt/anaconda3/bin/python" ]]; then
  DEFAULT_PYTHON_BIN="/opt/anaconda3/bin/python"
fi
if [[ ! -x "${DEFAULT_PYTHON_BIN}" ]]; then
  DEFAULT_PYTHON_BIN="python"
fi

export SPECTRAL_STAGE="${SPECTRAL_STAGE:-precompute}"
export TASK_DIR="${TASK_DIR:-${STEP12S_DIR}}"
export GENESPAR_ROOT="${GENESPAR_ROOT:-${REPO_ROOT}}"
export REPO_ROOT
export STEP12S_DIR
export STEP12S_SCRIPT_DIR
export PYTHON_BIN="${PYTHON_BIN:-${DEFAULT_PYTHON_BIN}}"
export STEP12S_RESULTS_DIR="${STEP12S_RESULTS_DIR:-${REPO_ROOT}/results/step12_hlca_spectral_consensus}"
export LOG_DIR="${LOG_DIR:-${REPO_ROOT}/logs/step12_hlca_spectral_consensus}"

export PRECOMPUTE_SAMPLE_N="${PRECOMPUTE_SAMPLE_N:-0}"
export SPECTRAL_MAX_K="${SPECTRAL_MAX_K:-12}"
export FORCE_RERUN="${FORCE_RERUN:-0}"

if [[ "${SPECTRAL_STAGE}" == "precompute" ]]; then
  export Z_NPZ="${Z_NPZ:-${REPO_ROOT}/results/step09_expression_projection/hlca_banovich_kropski/banovich_newP_corefiltered_for_leiden_precompute.npz}"
  export Z49_NPZ="${Z49_NPZ:-${Z_NPZ}}"
  export INPUT_MATRIX_KEY="${INPUT_MATRIX_KEY:-X_leiden}"
  export EXPECTED_N_FEATURES="${EXPECTED_N_FEATURES:-49}"
  export REQUIRE_CORE_FILTERED_Z="${REQUIRE_CORE_FILTERED_Z:-1}"
  export LEIDEN_PRECOMPUTE_DIR="${LEIDEN_PRECOMPUTE_DIR:-${REPO_ROOT}/results/step11_hlca_reference_projection/precompute}"
  export OUTDIR="${OUTDIR:-${STEP12S_RESULTS_DIR}/precompute}"
  export SUMMARY_DIR="${SUMMARY_DIR:-${OUTDIR}/summary}"
  export N_NEIGHBORS_VALUES="${N_NEIGHBORS_VALUES:-30,40}"
  export NEIGHBOR_CACHE_MAX_NN="${NEIGHBOR_CACHE_MAX_NN:-40}"
  export METRIC="${METRIC:-euclidean}"
  export SPECTRAL_AFFINITY_MODE="${SPECTRAL_AFFINITY_MODE:-sklearn_nearest_neighbors_connectivity}"
  export SPECTRAL_EIGEN_SOLVER="${SPECTRAL_EIGEN_SOLVER:-arpack}"
  export SPECTRAL_RANDOM_STATE="${SPECTRAL_RANDOM_STATE:-20260822}"
  export SWARM_GB="${SWARM_GB:-96}"
  export SWARM_THREADS="${SWARM_THREADS:-16}"
  export SWARM_WALLTIME="${SWARM_WALLTIME:-24:00:00}"
  export SWARM_PARTITION="${SWARM_PARTITION:-norm}"
  export SWARM_FILE="${SWARM_FILE:-${STEP12S_DIR}/step12s_spectral_precompute.swarm}"
  export OMP_NUM_THREADS="${OMP_NUM_THREADS:-16}"
  export MKL_NUM_THREADS="${MKL_NUM_THREADS:-16}"
  export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-16}"
  export LOKY_MAX_CPU_COUNT="${LOKY_MAX_CPU_COUNT:-16}"
elif [[ "${SPECTRAL_STAGE}" == "assignment" ]]; then
  export SPECTRAL_PRECOMPUTE_DIR="${SPECTRAL_PRECOMPUTE_DIR:-${STEP12S_RESULTS_DIR}/precompute}"
  export OUTDIR="${OUTDIR:-${STEP12S_RESULTS_DIR}/assignment_sweep}"
  export SUMMARY_DIR="${SUMMARY_DIR:-${OUTDIR}/summary}"
  export PARTITION_NPZ_DIR="${PARTITION_NPZ_DIR:-${OUTDIR}/partitions_npz}"
  export METADATA_DIR="${METADATA_DIR:-${OUTDIR}/partition_metadata}"
  export CLUSTER_COUNT_DIR="${CLUSTER_COUNT_DIR:-${OUTDIR}/cluster_counts}"
  export SPECTRAL_N_NEIGHBORS="${SPECTRAL_N_NEIGHBORS:-30,40}"
  export SPECTRAL_K_VALUES="${SPECTRAL_K_VALUES:-6}"
  export SPECTRAL_SEEDS="${SPECTRAL_SEEDS:-1:1000}"
  export SPECTRAL_ASSIGN_N_INIT="${SPECTRAL_ASSIGN_N_INIT:-10}"
  export SPECTRAL_ASSIGN_MAX_ITER="${SPECTRAL_ASSIGN_MAX_ITER:-300}"
  export SPECTRAL_ASSIGN_ALGORITHM="${SPECTRAL_ASSIGN_ALGORITHM:-lloyd}"
  export SPECTRAL_ROW_NORMALIZE="${SPECTRAL_ROW_NORMALIZE:-1}"
  export GRID_TSV="${GRID_TSV:-${OUTDIR}/spectral_assignment_grid.tsv}"
  export SWARM_FILE="${SWARM_FILE:-${STEP12S_DIR}/step12s_spectral_assignment.swarm}"
  export SEEDS_PER_ROW="${SEEDS_PER_ROW:-100}"
  export SWARM_GB="${SWARM_GB:-8}"
  export SWARM_THREADS="${SWARM_THREADS:-4}"
  export SWARM_WALLTIME="${SWARM_WALLTIME:-06:00:00}"
  export SWARM_PARTITION="${SWARM_PARTITION:-norm}"
  export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
  export MKL_NUM_THREADS="${MKL_NUM_THREADS:-4}"
  export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-4}"
  export LOKY_MAX_CPU_COUNT="${LOKY_MAX_CPU_COUNT:-4}"
elif [[ "${SPECTRAL_STAGE}" == "consensus" ]]; then
  export SPECTRAL_ASSIGNMENT_RESULTS_DIR="${SPECTRAL_ASSIGNMENT_RESULTS_DIR:-${STEP12S_RESULTS_DIR}/assignment_sweep}"
  export SPECTRAL_ASSIGNMENT_CATALOG="${SPECTRAL_ASSIGNMENT_CATALOG:-${SPECTRAL_ASSIGNMENT_RESULTS_DIR}/summary/spectral_assignment_partition_catalog.tsv}"
  export METADATA_NPZ="${METADATA_NPZ:-${REPO_ROOT}/external_artifacts/hlca_banovich_kropski/banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz}"
  export Z49_METADATA_TSV="${Z49_METADATA_TSV:-}"
  export OUTDIR="${OUTDIR:-${STEP12S_RESULTS_DIR}/consensus}"
  export SUMMARY_DIR="${SUMMARY_DIR:-${OUTDIR}/summary}"
  export CELL_CONFIDENCE_DIR="${CELL_CONFIDENCE_DIR:-${OUTDIR}/cell_confidence}"
  export FINAL_LABEL_DIR="${FINAL_LABEL_DIR:-${OUTDIR}/final_labels}"
  export FIGURE_DIR="${FIGURE_DIR:-${OUTDIR}/figures}"
  export ARI_VECTOR_DIR="${ARI_VECTOR_DIR:-${OUTDIR}/within_method_pairwise_ari}"
  export CONSENSUS_SETTINGS_TSV="${CONSENSUS_SETTINGS_TSV:-${OUTDIR}/consensus_settings.tsv}"
  export CONSENSUS_RUNS_TSV="${CONSENSUS_RUNS_TSV:-${OUTDIR}/consensus_runs.tsv}"
  export SWARM_FILE="${SWARM_FILE:-${STEP12S_DIR}/step12s_spectral_consensus.swarm}"
  export SPECTRAL_CONSENSUS_N_NEIGHBORS="${SPECTRAL_CONSENSUS_N_NEIGHBORS:-30,40}"
  export SPECTRAL_FINAL_K="${SPECTRAL_FINAL_K:-6}"
  export SPECTRAL_EXPECTED_RUNS_PER_NN="${SPECTRAL_EXPECTED_RUNS_PER_NN:-1000}"
  export SPECTRAL_REQUIRE_EXACT_RUNS="${SPECTRAL_REQUIRE_EXACT_RUNS:-1}"
  export UNCERTAIN_THRESHOLDS="${UNCERTAIN_THRESHOLDS:-0.90,0.95}"
  export FINAL_LABEL_PREFIX="${FINAL_LABEL_PREFIX:-spectral}"
  export SWARM_GB="${SWARM_GB:-24}"
  export SWARM_THREADS="${SWARM_THREADS:-1}"
  export SWARM_WALLTIME="${SWARM_WALLTIME:-04:00:00}"
  export SWARM_PARTITION="${SWARM_PARTITION:-norm}"
  export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
  export MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}"
  export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
  export LOKY_MAX_CPU_COUNT="${LOKY_MAX_CPU_COUNT:-1}"
else
  echo "Unknown SPECTRAL_STAGE=${SPECTRAL_STAGE}; expected precompute, assignment, or consensus." >&2
  return 2 2>/dev/null || exit 2
fi

if [[ -z "${MPLCONFIGDIR:-}" ]]; then
  if [[ -n "${SLURM_JOB_ID:-}" && -d "/lscratch/${SLURM_JOB_ID}" ]]; then
    export MPLCONFIGDIR="/lscratch/${SLURM_JOB_ID}/matplotlib"
  else
    export MPLCONFIGDIR="${TMPDIR:-/tmp}/mesic_matplotlib_${USER:-user}"
  fi
fi
mkdir -p "${MPLCONFIGDIR}" 2>/dev/null || true

echo "SPECTRAL_STAGE=${SPECTRAL_STAGE}"
echo "TASK_DIR=${TASK_DIR}"
echo "REPO_ROOT=${REPO_ROOT}"
echo "PYTHON_BIN=${PYTHON_BIN}"
echo "STEP12S_RESULTS_DIR=${STEP12S_RESULTS_DIR}"
echo "OUTDIR=${OUTDIR}"
echo "SUMMARY_DIR=${SUMMARY_DIR}"
