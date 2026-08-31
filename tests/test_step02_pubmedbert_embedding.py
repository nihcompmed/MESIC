from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STEP02_RESULTS = ROOT / "results" / "step02_pubmedbert_embedding"
EXPECTED_OUTPUTS = STEP02_RESULTS / "expected_outputs.json"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def test_step02_manifest_exists_and_names_expected_outputs() -> None:
    assert EXPECTED_OUTPUTS.exists()
    expected = json.loads(EXPECTED_OUTPUTS.read_text())

    assert expected["step"] == "step02_pubmedbert_embedding"
    assert expected["input_tsv"]["rows"] == 21788
    assert (
        expected["model"]["revision"]
        == "e1354b7a3a09615f6aba48dfad4b7a613eef7062"
    )
    assert expected["model"]["n_chunks"] == 20
    assert expected["model"]["max_length"] == 512
    assert expected["model"]["batch_size"] == 32
    assert expected["merged_npz"]["n_genes"] == 21788
    assert expected["merged_npz"]["embedding_dim"] == 768
    assert expected["merged_npz"]["dtype"] == "float32"
    assert len(expected["chunks"]) == 20
    assert sum(chunk["n_rows"] for chunk in expected["chunks"]) == 21788


def test_step02_local_npz_if_present_matches_manifest() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    input_tsv = ROOT / expected["input_tsv"]["path"]
    npz_path = ROOT / expected["merged_npz"]["path"]

    if not npz_path.exists():
        return

    try:
        import numpy as np
    except ModuleNotFoundError:
        return

    assert input_tsv.exists()
    assert sha256_file(input_tsv) == expected["input_tsv"]["sha256"]

    with input_tsv.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        input_genes = [row["gene_name"] for row in reader]

    loaded = np.load(npz_path, allow_pickle=True)
    embeddings = loaded["embeddings"]
    genes = np.asarray(loaded["genes"]).astype(str).tolist()
    token_lengths = loaded["token_lengths"]

    assert embeddings.shape == (
        expected["merged_npz"]["n_genes"],
        expected["merged_npz"]["embedding_dim"],
    )
    assert str(embeddings.dtype) == expected["merged_npz"]["dtype"]
    assert genes == input_genes
    assert np.isfinite(embeddings).all()
    assert int(token_lengths.min()) == expected["merged_npz"]["token_length_min"]
    assert float(np.median(token_lengths)) == expected["merged_npz"]["token_length_median"]
    assert int(token_lengths.max()) == expected["merged_npz"]["token_length_max"]
