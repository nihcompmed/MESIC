from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STEP03_RESULTS = ROOT / "results" / "step03_horn_parallel_analysis"
EXPECTED_OUTPUTS = STEP03_RESULTS / "expected_outputs.json"
HORN_JSON = STEP03_RESULTS / "summary" / "pubmedbert_clean_n21788_horn_result.json"
HORN_TSV = STEP03_RESULTS / "summary" / "pubmedbert_clean_n21788_horn_result.tsv"
HORN_NPZ = STEP03_RESULTS / "summary" / "pubmedbert_clean_n21788_horn_result.npz"
CHUNK_DIR = STEP03_RESULTS / "chunks"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def test_step03_manifest_and_tracked_summary_are_consistent() -> None:
    assert EXPECTED_OUTPUTS.exists()
    assert HORN_JSON.exists()
    assert HORN_TSV.exists()

    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    summary = json.loads(HORN_JSON.read_text())

    assert expected["step"] == "step03_horn_parallel_analysis"
    assert expected["input_npz"]["n_genes"] == 21788
    assert expected["input_npz"]["embedding_dim"] == 768
    assert expected["configuration"]["n_chunks"] == 20
    assert expected["configuration"]["n_perm"] == 200
    assert expected["configuration"]["seed"] == 2023
    assert expected["configuration"]["percentile"] == 95.0

    selected = expected["selected_dimension"]
    assert summary["embedding_path"] == expected["input_npz"]["path"]
    assert summary["input_npz_sha256"] == expected["input_npz"]["observed_sha256"]
    assert summary["n_chunks_found"] == expected["configuration"]["n_chunks"]
    assert summary["n_perm"] == expected["configuration"]["n_perm"]
    assert summary["seed"] == expected["configuration"]["seed"]
    assert summary["percentile"] == expected["configuration"]["percentile"]
    assert summary["k"] == selected["k"] == 50
    assert summary["k_cross"] == selected["k_cross"]
    assert summary["k_count"] == selected["k_count"]
    assert summary["k_mean"] == selected["k_mean"]
    assert summary["d80"] == selected["d80"] == 43
    assert summary["d90"] == selected["d90"] == 99
    assert (
        summary["variance_explained_by_horn_k"]
        == selected["variance_explained_by_horn_k"]
    )

    for relative_path, facts in expected["tracked_outputs"].items():
        path = ROOT / relative_path
        assert path.exists(), f"Missing tracked Step03 output: {relative_path}"
        assert path.stat().st_size == facts["bytes"]
        assert sha256_file(path) == facts["sha256"]


def test_step03_tsv_matches_json() -> None:
    summary = json.loads(HORN_JSON.read_text())
    with HORN_TSV.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    assert len(rows) == 1
    row = rows[0]
    for key, value in summary.items():
        assert row[key] == str(value)


def test_step03_local_npz_if_present_matches_summary() -> None:
    if not HORN_NPZ.exists():
        return

    try:
        import numpy as np
    except ModuleNotFoundError:
        return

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
        return

    try:
        import numpy as np
    except ModuleNotFoundError:
        return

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
