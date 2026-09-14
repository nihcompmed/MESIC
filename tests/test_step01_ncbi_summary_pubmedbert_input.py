from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STEP01_RESULTS = ROOT / "results" / "step01_ncbi_summary_pubmedbert_input"
STEP01_SCRIPT = (
    ROOT
    / "pipeline"
    / "step01_ncbi_summary_pubmedbert_input"
    / "scripts"
    / "build_frozen_ncbi_summary_pubmedbert_input.py"
)
STEP00_SCRIPT = (
    ROOT
    / "pipeline"
    / "step00_ncbi_summary_sources"
    / "scripts"
    / "build_gene_universe.py"
)
STEP00C_SCRIPT = (
    ROOT
    / "pipeline"
    / "step00_ncbi_summary_sources"
    / "scripts"
    / "build_ncbi_summary_comparison.py"
)
FINAL_TSV = (
    STEP01_RESULTS
    / "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv"
)
EXPECTED_FINAL_TSV_SHA256 = "65fc3b5b4a7158835d6a75c15f2f1b841668148393e90b06574cfc48034c854a"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def test_step01_summary_text_outputs_are_consistent() -> None:
    if not FINAL_TSV.exists():
        subprocess.run([sys.executable, str(STEP00_SCRIPT)], cwd=ROOT, check=True)
        subprocess.run([sys.executable, str(STEP00C_SCRIPT)], cwd=ROOT, check=True)
        subprocess.run([sys.executable, str(STEP01_SCRIPT)], cwd=ROOT, check=True)

    metadata_json = STEP01_RESULTS / "step01_ncbi_summary_pubmedbert_input_metadata.json"
    checksums_txt = STEP01_RESULTS / "step01_checksums.sha256"
    cleaning_report = STEP01_RESULTS / "external_download_43genes_cleaning_report.tsv"

    for path in [
        FINAL_TSV,
        metadata_json,
        checksums_txt,
        cleaning_report,
    ]:
        assert path.exists(), f"Missing Step01 output: {path}"

    with FINAL_TSV.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 21788
    assert sha256_file(FINAL_TSV) == EXPECTED_FINAL_TSV_SHA256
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
    assert metadata["step"] == "step01_ncbi_summary_pubmedbert_input"
    assert metadata["phase"] == "frozen_july2026"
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


def test_step01_can_build_frozen_input_directly_from_supplemental_data(
    tmp_path: Path,
) -> None:
    supplemental_comparison = (
        ROOT
        / "supplemental_data"
        / "ncbi_summary_pubmedbert_input"
        / "data"
        / "02_cleaned_genept_vs_july2026_ncbi_summary_comparison_n33703.tsv.gz"
    )
    supplemental_genept_json = (
        ROOT
        / "supplemental_data"
        / "ncbi_summary_pubmedbert_input"
        / "data"
        / "00_genept_released_ncbi_summary_snapshot_n33703.json.gz"
    )

    subprocess.run(
        [
            sys.executable,
            str(STEP01_SCRIPT),
            "--comparison-tsv",
            str(supplemental_comparison),
            "--genept-json",
            str(supplemental_genept_json),
            "--gene-universe",
            str(tmp_path / "missing_step00_symbols.txt"),
            "--output-dir",
            str(tmp_path / "step01_direct_supplemental"),
        ],
        cwd=ROOT,
        check=True,
    )

    direct_final = (
        tmp_path
        / "step01_direct_supplemental"
        / "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv"
    )
    direct_metadata = (
        tmp_path
        / "step01_direct_supplemental"
        / "step01_ncbi_summary_pubmedbert_input_metadata.json"
    )
    assert sha256_file(direct_final) == EXPECTED_FINAL_TSV_SHA256
    metadata = json.loads(direct_metadata.read_text())
    assert metadata["gene_universe_source_type"] == "supplemental_genept_json"
