from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STEP00_RESULTS = ROOT / "results" / "step00_ncbi_summary_sources"
STEP00_SCRIPT = (
    ROOT
    / "pipeline"
    / "step00_ncbi_summary_sources"
    / "scripts"
    / "build_gene_universe.py"
)
EXPECTED_INPUT_FILE_SHA256 = "e45b08aa64e8039635267c93e9f5a8be48da64b19547f92d575256cce3d037d8"
EXPECTED_INPUT_JSON_SHA256 = "3db721b7cfbc35795428c6a7ab4e8a9c59fb5f5ccb8c64af50dd3c97c2d4de2e"


def test_step00_symbol_universe_outputs_are_consistent() -> None:
    subprocess.run([sys.executable, str(STEP00_SCRIPT)], cwd=ROOT, check=True)

    symbols_txt = STEP00_RESULTS / "gene_universe_n33703_symbols.txt"
    symbols_tsv = STEP00_RESULTS / "gene_universe_n33703_symbols.tsv"
    metadata_json = STEP00_RESULTS / "step00_gene_universe_metadata.json"
    checksums_txt = STEP00_RESULTS / "step00_gene_universe_checksums.sha256"

    for path in [symbols_txt, symbols_tsv, metadata_json, checksums_txt]:
        assert path.exists(), f"Missing Step00 output: {path}"

    symbols = symbols_txt.read_text().splitlines()
    assert len(symbols) == 33703
    assert len(set(symbols)) == 33703
    assert all(symbol.strip() == symbol and symbol for symbol in symbols)

    with symbols_tsv.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(rows) == 33703
    assert [row["gene_symbol"] for row in rows] == symbols
    assert rows[0]["gene_symbol"] == "LINC01409"

    metadata = json.loads(metadata_json.read_text())
    assert metadata["step"] == "step00_ncbi_summary_sources"
    assert metadata["n_gene_symbols"] == 33703
    assert metadata["n_symbols_with_summary_beyond_gene_symbol"] == 20593
    assert metadata["n_symbol_only_or_empty_text"] == 13110
    assert metadata["input_file_sha256"] == EXPECTED_INPUT_FILE_SHA256
    assert metadata["input_json_sha256"] == EXPECTED_INPUT_JSON_SHA256
