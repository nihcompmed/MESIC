from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = (
    ROOT
    / "pipeline"
    / "step01_ncbi_summary_pubmedbert_input"
    / "scripts"
    / "build_current_html_pubmedbert_input.py"
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_build_current_html_pubmedbert_input_applies_step01_selection_rules(
    tmp_path: Path,
) -> None:
    released_json = tmp_path / "released.json"
    current_tsv = tmp_path / "current.tsv"
    outdir = tmp_path / "out"

    released_json.write_text(
        json.dumps(
            {
                "GENEA": "Gene Symbol GENEA Alpha summary.",
                "GENEB": "Gene Symbol GENEB",
                "GENEC": "Gene Symbol GENEC GenePT-only summary.",
                "GENED": "Gene Symbol GENED",
                "GENEE": "Gene Symbol GENEE",
            }
        )
        + "\n"
    )
    with current_tsv.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "gene_name",
                "present_current",
                "current_has_summary",
                "current_summary_length_chars",
                "current_text",
                "current_summary_text",
            ],
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(
            [
                {
                    "gene_name": "GENEA",
                    "present_current": "True",
                    "current_has_summary": "True",
                    "current_summary_length_chars": "38",
                    "current_text": "Gene Symbol GENEA Alpha summary. [provided by RefSeq, Jul 2026]",
                    "current_summary_text": "Alpha summary. [provided by RefSeq, Jul 2026]",
                },
                {
                    "gene_name": "GENEB",
                    "present_current": "True",
                    "current_has_summary": "True",
                    "current_summary_length_chars": "72",
                    "current_text": "Gene Symbol GENEB Beta summary Gene page Transcripts and proteins table",
                    "current_summary_text": "Beta summary Gene page Transcripts and proteins table",
                },
                {
                    "gene_name": "GENEC",
                    "present_current": "True",
                    "current_has_summary": "False",
                    "current_summary_length_chars": "0",
                    "current_text": "Gene Symbol GENEC",
                    "current_summary_text": "",
                },
                {
                    "gene_name": "GENED",
                    "present_current": "True",
                    "current_has_summary": "False",
                    "current_summary_length_chars": "0",
                    "current_text": "Gene Symbol GENED",
                    "current_summary_text": "",
                },
                {
                    "gene_name": "GENEE",
                    "present_current": "True",
                    "current_has_summary": "True",
                    "current_summary_length_chars": "120",
                    "current_text": (
                        "Gene Symbol GENEE Epsilon title [ Homo sapiens (human) ] "
                        "Gene ID: 123 Download Datasets Gene Sequences"
                    ),
                    "current_summary_text": (
                        "Epsilon title [ Homo sapiens (human) ] Gene ID: 123 "
                        "Download Datasets Gene Sequences"
                    ),
                },
            ]
        )

    subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--released-json",
            str(released_json),
            "--current-tsv",
            str(current_tsv),
            "--outdir",
            str(outdir),
            "--output-prefix",
            "test_current",
        ],
        cwd=ROOT,
        check=True,
    )

    metadata = json.loads((outdir / "n3_test_current_metadata.json").read_text())
    assert metadata["n_gene_symbols"] == 5
    assert metadata["n_final_summary_rows"] == 3
    assert metadata["n_external_download_cleaned_rows"] == 1
    assert metadata["group_counts"] == {
        "both_summary_identical_texts": 1,
        "genePT_empty_current_ncbi_summary": 2,
        "excluded_genePT_summary_current_ncbi_empty": 1,
        "excluded_both_empty_symbol_only": 1,
    }

    final_rows = read_tsv(outdir / "n3_test_current.tsv")
    assert [row["gene_name"] for row in final_rows] == ["GENEA", "GENEB", "GENEE"]
    assert final_rows[0]["embedding_text_summary_only"] == "Alpha summary."
    assert final_rows[1]["embedding_text_summary_only"] == "Beta summary"
    assert final_rows[2]["embedding_text_summary_only"] == "Epsilon title"
