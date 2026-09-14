from __future__ import annotations

import csv
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP02_RESULTS = ROOT / "results" / "step02_pubmedbert_embedding"
INPUT_TSV = (
    ROOT
    / "results"
    / "step01_ncbi_summary_pubmedbert_input"
    / "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv"
)
MERGED_NPZ = (
    STEP02_RESULTS
    / "genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz"
)
EXPECTED_MODEL_REVISION = "e1354b7a3a09615f6aba48dfad4b7a613eef7062"
EXPECTED_N_GENES = 21788
EXPECTED_EMBEDDING_DIM = 768
EXPECTED_DTYPE = "float32"
EXPECTED_N_CHUNKS = 20
EXPECTED_MAX_LENGTH = 512
EXPECTED_BATCH_SIZE = 32


def test_step02_contract_is_documented_without_results_manifest() -> None:
    readme = (ROOT / "pipeline" / "step02_pubmedbert_embedding" / "README.md").read_text()
    assert f"model_revision = {EXPECTED_MODEL_REVISION}" in readme
    assert f"n_rows = {EXPECTED_N_GENES}" in readme
    assert f"embedding_dim = {EXPECTED_EMBEDDING_DIM}" in readme
    assert f"n_chunks = {EXPECTED_N_CHUNKS}" in readme
    assert f"max_length = {EXPECTED_MAX_LENGTH}" in readme
    assert f"batch_size = {EXPECTED_BATCH_SIZE}" in readme


def test_step02_local_npz_if_present_matches_contract() -> None:
    if not MERGED_NPZ.exists():
        pytest.skip("generated Step02 NPZ is absent; run Step02 before this output check")
    if not INPUT_TSV.exists():
        pytest.skip("generated Step01 TSV is absent; run Step01 before this output check")

    try:
        import numpy as np
    except ModuleNotFoundError:
        pytest.skip("numpy is not installed")

    with INPUT_TSV.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        input_genes = [row["gene_name"] for row in reader]

    loaded = np.load(MERGED_NPZ, allow_pickle=True)
    embeddings = loaded["embeddings"]
    genes = np.asarray(loaded["genes"]).astype(str).tolist()
    token_lengths = loaded["token_lengths"]

    assert embeddings.shape == (EXPECTED_N_GENES, EXPECTED_EMBEDDING_DIM)
    assert str(embeddings.dtype) == EXPECTED_DTYPE
    assert genes == input_genes
    assert np.isfinite(embeddings).all()
    assert int(token_lengths.min()) == 6
    assert float(np.median(token_lengths)) == 75
    assert int(token_lengths.max()) == 512
