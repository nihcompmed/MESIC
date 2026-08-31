from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STEP01_RESULTS = ROOT / "results" / "step01_ncbi_summary_texts"
STEP01_SCRIPT = (
    ROOT
    / "pipeline"
    / "step01_ncbi_summary_texts"
    / "scripts"
    / "build_step01_summary_texts.py"
)
FINAL_TSV = (
    STEP01_RESULTS
    / "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv"
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def test_step01_summary_text_outputs_are_consistent() -> None:
    if not FINAL_TSV.exists():
        subprocess.run([sys.executable, str(STEP01_SCRIPT)], cwd=ROOT, check=True)

    metadata_json = STEP01_RESULTS / "step01_ncbi_summary_texts_metadata.json"
    checksums_txt = STEP01_RESULTS / "step01_checksums.sha256"
    cleaning_report = STEP01_RESULTS / "external_download_43genes_cleaning_report.tsv"
    expected_outputs_json = STEP01_RESULTS / "expected_outputs.json"

    for path in [
        FINAL_TSV,
        metadata_json,
        checksums_txt,
        cleaning_report,
        expected_outputs_json,
    ]:
        assert path.exists(), f"Missing Step01 output: {path}"

    with FINAL_TSV.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 21788
    assert len({row["gene_name"] for row in rows}) == 21788
    assert rows[0]["gene_name"] == "LINC00115"

    bad_patterns = [
        "your package will include",
        "download datasets",
        "file name download summary",
        "tsv and jsonl",
        "gene sequences (fasta)",
    ]
    for row in rows:
        text = row["embedding_text_summary_only"].lower()
        assert not any(pattern in text for pattern in bad_patterns)

    with cleaning_report.open(newline="") as handle:
        changed_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(changed_rows) == 43

    metadata = json.loads(metadata_json.read_text())
    assert metadata["n_total_comparison_rows"] == 33703
    assert metadata["n_final_summary_rows"] == 21788
    assert metadata["external_download_cleaning"]["n_changed_rows"] == 43
    assert metadata["split_group_counts"] == {
        "both_have_summary_identical_texts": 15029,
        "genePT_empty_geneSPAR_2026_summary": 1397,
        "both_have_summary_different_texts": 5362,
        "genePT_summary_geneSPAR_2026_empty": 202,
        "both_empty_symbol_only": 11713,
    }

    expected = json.loads(expected_outputs_json.read_text())
    assert sha256_file(ROOT / expected["tracked_source_input"]["path"]) == expected[
        "tracked_source_input"
    ]["sha256"]
    for relative_path, facts in expected["generated_locally_not_tracked"].items():
        generated_path = ROOT / relative_path
        assert generated_path.exists(), f"Expected generated file missing: {relative_path}"
        assert sha256_file(generated_path) == facts["sha256"]
