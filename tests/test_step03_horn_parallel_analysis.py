from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP03_RESULTS = ROOT / "results" / "step03_horn_parallel_analysis"
HORN_JSON = STEP03_RESULTS / "summary" / "pubmedbert_clean_n21788_horn_result.json"
HORN_TSV = STEP03_RESULTS / "summary" / "pubmedbert_clean_n21788_horn_result.tsv"
HORN_NPZ = STEP03_RESULTS / "summary" / "pubmedbert_clean_n21788_horn_result.npz"
CHUNK_DIR = STEP03_RESULTS / "chunks"


def test_step03_generated_summary_if_present_matches_contract() -> None:
    if not HORN_JSON.exists() or not HORN_TSV.exists():
        pytest.skip("generated Step03 Horn summaries are absent; run Step03 first")
    summary = json.loads(HORN_JSON.read_text())

    assert summary["n_chunks_found"] == 20
    assert summary["n_perm"] == 200
    assert summary["seed"] == 2023
    assert summary["percentile"] == 95.0
    assert summary["k"] == 50
    assert summary["d80"] == 43
    assert summary["d90"] == 99
    assert summary["variance_explained_by_horn_k"] == 0.8224591612376176


def test_step03_tsv_matches_json() -> None:
    if not HORN_JSON.exists() or not HORN_TSV.exists():
        pytest.skip("generated Step03 Horn summaries are absent; run Step03 first")
    summary = json.loads(HORN_JSON.read_text())
    with HORN_TSV.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    assert len(rows) == 1
    row = rows[0]
    for key, value in summary.items():
        assert row[key] == str(value)


def test_step03_local_npz_if_present_matches_summary() -> None:
    if not HORN_NPZ.exists():
        pytest.skip("generated Step03 Horn NPZ is absent; run Step03 first")
    if not HORN_JSON.exists():
        pytest.skip("generated Step03 Horn JSON is absent; run Step03 first")

    try:
        import numpy as np
    except ModuleNotFoundError:
        pytest.skip("numpy is not installed")

    summary = json.loads(HORN_JSON.read_text())
    z = np.load(HORN_NPZ, allow_pickle=True)

    real = z["real_eigs"]
    null = z["null_eigs"]
    null_pct = z["null_percentile"]
    perm_ids = z["perm_ids"].astype(int)

    assert real.shape == (768,)
    assert null.shape == (200, 768)
    assert null_pct.shape == (768,)
    assert z["null_mean"].shape == (768,)
    assert np.array_equal(perm_ids, np.arange(200))

    below = np.where(real <= null_pct)[0]
    k = int(below[0]) if below.size else int(real.size)
    assert k == summary["k"]

    cum = np.cumsum(real) / real.sum()
    assert int(np.searchsorted(cum, 0.80) + 1) == summary["d80"]
    assert int(np.searchsorted(cum, 0.90) + 1) == summary["d90"]
    assert float(np.sum(real[:k]) / real.sum()) == summary["variance_explained_by_horn_k"]


def test_step03_local_chunks_if_present_are_complete() -> None:
    chunks = sorted(CHUNK_DIR.glob("pubmedbert_clean_n21788_horn_chunk*.npz"))
    if not chunks:
        pytest.skip("generated Step03 chunk NPZ files are absent; run Step03 first")

    try:
        import numpy as np
    except ModuleNotFoundError:
        pytest.skip("numpy is not installed")

    assert len(chunks) == 20
    first_real = None
    all_perm_ids: list[int] = []

    for chunk_id, path in enumerate(chunks):
        z = np.load(path, allow_pickle=True)
        assert int(z["chunk_id"]) == chunk_id
        assert int(z["n_chunks"]) == 20
        assert int(z["n_perm"]) == 200
        assert int(z["seed"]) == 2023
        assert str(z["embedding_key"]) == "embeddings"

        real = z["real_eigs"]
        null = z["null_eigs"]
        perm_ids = z["perm_ids"].astype(int)
        assert real.shape == (768,)
        assert null.shape == (10, 768)
        assert np.array_equal(perm_ids, np.arange(chunk_id, 200, 20))

        if first_real is None:
            first_real = real
        else:
            assert np.allclose(first_real, real)
        all_perm_ids.extend(perm_ids.tolist())

    assert sorted(all_perm_ids) == list(range(200))
