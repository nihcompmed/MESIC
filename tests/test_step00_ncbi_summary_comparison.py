from __future__ import annotations

import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STEP00B_RESULTS = ROOT / "results" / "step00_ncbi_summary_sources"
STEP00B_SCRIPT = (
    ROOT
    / "pipeline"
    / "step00_ncbi_summary_sources"
    / "scripts"
    / "build_ncbi_summary_comparison.py"
)
SOURCE_TSV = (
    ROOT
    / "supplemental_data"
    / "ncbi_summary_pubmedbert_input"
    / "data"
    / "01_july2026_genept_vs_ncbi_gene_summary_snapshot_n33703.tsv.gz"
)
FROZEN_TSV = (
    STEP00B_RESULTS
    / "gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv.gz"
)
EXPECTED_SOURCE_SHA256 = "04403644023f10b671f70a62136fbdb308eb4552af7fc80cb23b4a893fbb9078"
EXPECTED_FROZEN_SHA256 = "772d3143a2f7cc333c2bf9bcbd7a850055cbd3d665b9d70cd2cdacf2533f579f"
EXPECTED_FROZEN_PAYLOAD_SHA256 = "3e8b4a38da1b9a99c1004faf1fd21a48f7933afb25dde3a98985065bf59d908f"
EXPECTED_COUNTS = {
    "n_genes": 33703,
    "n_genePT_collected_has_summary": 20593,
    "n_geneSPAR_collected_2026_has_summary": 21788,
    "n_both_have_summary": 20391,
    "n_genePT_only_has_summary": 202,
    "n_geneSPAR_2026_only_has_summary": 1397,
    "n_neither_has_summary": 11713,
    "n_cleaned_summary_equal": 26742,
    "n_cleaned_summary_different": 6961,
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_gzip_payload(path: Path) -> str:
    digest = hashlib.sha256()
    with gzip.open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def test_step00_ncbi_summary_comparison_rebuilds_frozen_step01_input() -> None:
    subprocess.run([sys.executable, str(STEP00B_SCRIPT)], cwd=ROOT, check=True)

    metadata_path = STEP00B_RESULTS / "step00_ncbi_summary_comparison_metadata.json"
    summary_path = STEP00B_RESULTS / "step00_ncbi_summary_comparison_summary.tsv"
    checksums_path = STEP00B_RESULTS / "step00_ncbi_summary_comparison_checksums.sha256"

    for path in [SOURCE_TSV, FROZEN_TSV, metadata_path, summary_path, checksums_path]:
        assert path.exists(), f"Missing Step00 comparison output: {path}"

    assert sha256_file(SOURCE_TSV) == EXPECTED_SOURCE_SHA256
    assert sha256_file(FROZEN_TSV) == EXPECTED_FROZEN_SHA256
    assert sha256_gzip_payload(FROZEN_TSV) == EXPECTED_FROZEN_PAYLOAD_SHA256

    metadata = json.loads(metadata_path.read_text())
    assert metadata["step"] == "step00_ncbi_summary_sources"
    assert metadata["counts"] == EXPECTED_COUNTS
    assert metadata["source_archived_comparison_tsv_sha256"] == EXPECTED_SOURCE_SHA256
    assert metadata["frozen_output_gzip_sha256"] == EXPECTED_FROZEN_SHA256
    assert metadata["frozen_output_uncompressed_sha256"] == EXPECTED_FROZEN_PAYLOAD_SHA256
