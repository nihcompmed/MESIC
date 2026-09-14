from __future__ import annotations

import csv
import gzip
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
    / "build_current_ncbi_ftp_pubmedbert_input.py"
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_build_current_ftp_pubmedbert_input_uses_step00_source_table(
    tmp_path: Path,
) -> None:
    source_tsv = tmp_path / "current_source.tsv"
    frozen_final = tmp_path / "frozen.tsv.gz"
    outdir = tmp_path / "out"

    source_fields = [
        "gene_name",
        "current_ncbi_ftp_cleaned_summary_text",
        "current_source_group_vs_genePT_released",
        "genePT_released_cleaned_summary_text",
        "mapping_status",
        "ncbi_gene_id",
        "ncbi_symbol",
        "summary_source",
        "ncbi_gene_info_modification_date",
    ]
    with source_tsv.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, delimiter="\t", fieldnames=source_fields, lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(
            [
                {
                    "gene_name": "GENEA",
                    "current_ncbi_ftp_cleaned_summary_text": "Alpha summary.",
                    "current_source_group_vs_genePT_released": "both_summary_identical_texts",
                    "genePT_released_cleaned_summary_text": "Alpha summary.",
                    "mapping_status": "exact_symbol_unique",
                    "ncbi_gene_id": "1",
                    "ncbi_symbol": "GENEA",
                    "summary_source": "RefSeq",
                    "ncbi_gene_info_modification_date": "20260904",
                },
                {
                    "gene_name": "GENEB",
                    "current_ncbi_ftp_cleaned_summary_text": "",
                    "current_source_group_vs_genePT_released": "excluded_both_empty_symbol_only",
                    "genePT_released_cleaned_summary_text": "",
                    "mapping_status": "exact_symbol_unique",
                    "ncbi_gene_id": "2",
                    "ncbi_symbol": "GENEB",
                    "summary_source": "",
                    "ncbi_gene_info_modification_date": "20260904",
                },
                {
                    "gene_name": "GENEC",
                    "current_ncbi_ftp_cleaned_summary_text": "Gamma current.",
                    "current_source_group_vs_genePT_released": "both_summary_different_texts",
                    "genePT_released_cleaned_summary_text": "Gamma old.",
                    "mapping_status": "exact_symbol_unique",
                    "ncbi_gene_id": "3",
                    "ncbi_symbol": "GENEC",
                    "summary_source": "Alliance of Genome Resources",
                    "ncbi_gene_info_modification_date": "20260904",
                },
            ]
        )

    with gzip.open(frozen_final, "wt", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=["gene_name", "embedding_text_summary_only"],
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(
            [
                {
                    "gene_name": "GENEA",
                    "embedding_text_summary_only": "Alpha summary.",
                },
                {
                    "gene_name": "GENED",
                    "embedding_text_summary_only": "Delta frozen.",
                },
            ]
        )

    subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--source-tsv",
            str(source_tsv),
            "--frozen-final",
            str(frozen_final),
            "--outdir",
            str(outdir),
            "--expected-source-rows",
            "3",
            "--expected-frozen-rows",
            "2",
            "--output-prefix",
            "test_current_ftp",
        ],
        cwd=ROOT,
        check=True,
    )

    final_rows = read_tsv(outdir / "n2_test_current_ftp.tsv")
    assert [row["gene_name"] for row in final_rows] == ["GENEA", "GENEC"]
    assert final_rows[0]["embedding_text_summary_only"] == "Alpha summary."
    assert final_rows[1]["genePT_collected_summary_text"] == "Gamma old."

    metadata = json.loads(
        (outdir / "current_ncbi_ftp_pubmedbert_input_metadata.json").read_text()
    )
    assert metadata["step"] == "step01_ncbi_summary_pubmedbert_input"
    assert metadata["phase"] == "current_ncbi_ftp"
    assert metadata["n_current_pubmedbert_input_rows"] == 2
    assert metadata["current_vs_frozen_final_overlap_summary"]["n_overlap_genes"] == 1
