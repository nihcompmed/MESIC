from __future__ import annotations

import csv
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STEP00_RESULTS = ROOT / "results" / "step00_gene_universe"


def test_step00_symbol_universe_outputs_are_consistent() -> None:
    symbols_txt = STEP00_RESULTS / "gene_universe_n33703_symbols.txt"
    symbols_tsv = STEP00_RESULTS / "gene_universe_n33703_symbols.tsv"
    metadata_json = STEP00_RESULTS / "step00_gene_universe_metadata.json"
    checksums_txt = STEP00_RESULTS / "step00_checksums.sha256"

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
    assert metadata["n_gene_symbols"] == 33703
    assert metadata["n_symbols_with_summary_beyond_gene_symbol"] == 20593
    assert metadata["n_symbol_only_or_empty_text"] == 13110
    assert metadata["input_json_sha256"]

