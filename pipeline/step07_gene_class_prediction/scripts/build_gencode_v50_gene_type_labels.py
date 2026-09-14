#!/usr/bin/env python
"""Build the Step07 GENCODE v50 gene-type label table from a raw GTF.

This provenance script converts the public raw GENCODE
`gencode.v50.annotation.gtf.gz` file into the generated 21,788-row label TSV
used by the Step07 gene-class prediction benchmark. The full GTF is a
versioned external download rather than a Supplemental Data upload. This script
also reads the generated Step05 selected MESIC basis NPZ so the output table
follows the exact Step05 gene order.

Only GTF rows where `feature == gene` are used. The script matches MESIC gene
symbols exactly to the GENCODE `gene_name` attribute, assigns `gene_type` (or
`gene_biotype` if needed), chooses the most frequent type when multiple gene
records share a symbol, resolves frequency ties lexicographically, and labels
unmatched symbols as `MISSING_GENCODE_LABEL`.

Default outputs are written to
`results/step07_gene_class_prediction/label_input/`.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_BASIS_NPZ = (
    ROOT
    / "results"
    / "step05_selected_basis"
    / "genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz"
)
DEFAULT_LABEL_OUTDIR = (
    ROOT
    / "results"
    / "step07_gene_class_prediction"
    / "label_input"
)
DEFAULT_GENCODE_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/"
    "gencode.v50.annotation.gtf.gz"
)


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description=(
            "Build exact-symbol GENCODE v50 / Ensembl 116 gene_type labels for "
            "the MESIC n=21788 gene order."
        )
    )
    ap.add_argument("--basis-npz", default=str(DEFAULT_BASIS_NPZ))
    ap.add_argument(
        "--gencode-gtf",
        required=True,
        help="Path to gencode.v50.annotation.gtf.gz.",
    )
    ap.add_argument("--outdir", default=str(DEFAULT_LABEL_OUTDIR))
    return ap.parse_args()


def repo_path(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def read_genes(path: Path) -> list[str]:
    with np.load(path, allow_pickle=False) as npz:
        genes = [str(value) for value in npz["genes"]]
    if len(genes) != len(set(genes)):
        raise SystemExit(f"{path} contains duplicated genes")
    return genes


def parse_gtf_attributes(attr_text: str) -> dict[str, str]:
    return {key: value for key, value in re.findall(r'(\S+) "([^"]*)"', attr_text)}


def assign_most_common(counter: Counter[str], missing_label: str) -> tuple[str, str, int]:
    if not counter:
        return missing_label, "", 0
    top_count = max(counter.values())
    top_types = sorted(key for key, value in counter.items() if value == top_count)
    assigned = top_types[0]
    all_types = "|".join(f"{key}:{counter[key]}" for key in sorted(counter))
    return assigned, all_types, sum(counter.values())


def gencode_gene_type_rows(genes: list[str], gtf_path: Path) -> tuple[Counter[str], list[dict[str, object]], list[str]]:
    by_symbol: defaultdict[str, Counter[str]] = defaultdict(Counter)
    header_lines: list[str] = []
    with gzip.open(gtf_path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                header_lines.append(line.rstrip("\n"))
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            attrs = parse_gtf_attributes(parts[8])
            gene_name = attrs.get("gene_name")
            gene_type = attrs.get("gene_type") or attrs.get("gene_biotype")
            if gene_name and gene_type:
                by_symbol[gene_name][gene_type] += 1

    counts: Counter[str] = Counter()
    rows: list[dict[str, object]] = []
    for gene in genes:
        assigned, all_types, n_records = assign_most_common(
            by_symbol.get(gene, Counter()),
            "MISSING_GENCODE_LABEL",
        )
        counts[assigned] += 1
        rows.append(
            {
                "gene": gene,
                "gencode_v50_gene_type": assigned,
                "all_gencode_gene_type_counts": all_types,
                "n_gencode_gene_records": n_records,
            }
        )
    return counts, rows, header_lines[:5]


def write_counts(path: Path, counts: Counter[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["type", "n"])
        for key, value in counts.most_common():
            writer.writerow([key, value])


def write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "gene",
                "gencode_v50_gene_type",
                "all_gencode_gene_type_counts",
                "n_gencode_gene_records",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    args = parse_args()
    basis_npz = Path(args.basis_npz)
    gencode_gtf = Path(args.gencode_gtf)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    genes = read_genes(basis_npz)
    counts, rows, gencode_header = gencode_gene_type_rows(genes, gencode_gtf)

    count_path = outdir / "gencode_v50_ensembl116_gene_type_counts_for_mesic_n21788.tsv"
    label_path = outdir / "mesic_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv"
    write_counts(count_path, counts)
    write_rows(label_path, rows)

    retained_counts = {
        label: int(n)
        for label, n in counts.items()
        if not label.startswith("MISSING_") and int(n) >= 20
    }

    metadata = {
        "package": "gencode_v50_gene_type_labels",
        "purpose": (
            "Step07-generated GENCODE v50 / Ensembl 116 gene_type labels for "
            "the 21788-gene MESIC Step05 basis order, generated from the raw "
            "versioned external GENCODE GTF for Step07 gene-class prediction."
        ),
        "raw_external_source": {
            "filename": gencode_gtf.name,
            "path_used": repo_path(gencode_gtf),
            "sha256": sha256_file(gencode_gtf),
            "size_bytes": gencode_gtf.stat().st_size,
            "url": DEFAULT_GENCODE_URL,
            "release": "GENCODE v50",
            "ensembl_release": "Ensembl 116",
            "genome_build": "GRCh38",
            "header_lines": gencode_header,
        },
        "upstream_pipeline_input": {
            "path": repo_path(basis_npz),
            "selected_fit_tag": "k50_ls1_seed021_random_normalized",
            "n_genes": len(genes),
            "gene_array": "genes",
        },
        "rebuild_script": "pipeline/step07_gene_class_prediction/scripts/build_gencode_v50_gene_type_labels.py",
        "derivation_script": "pipeline/step07_gene_class_prediction/scripts/build_gencode_v50_gene_type_labels.py",
        "assignment_rule": (
            "Exact MESIC gene symbol to GENCODE gene_name on GTF records where "
            "feature == gene. The script reads gene_type, or gene_biotype if "
            "gene_type is absent. If multiple gene records match a symbol, "
            "assign the most frequent gene_type; ties are resolved "
            "lexicographically. If no record matches, assign MISSING_GENCODE_LABEL."
        ),
        "derived_outputs": {
            "label_table": {
                "path": repo_path(label_path),
                "sha256": sha256_file(label_path),
                "rows_including_header": len(rows) + 1,
                "columns": [
                    "gene",
                    "gencode_v50_gene_type",
                    "all_gencode_gene_type_counts",
                    "n_gencode_gene_records",
                ],
            },
            "count_table": {
                "path": repo_path(count_path),
                "sha256": sha256_file(count_path),
                "rows_including_header": len(counts) + 1,
                "columns": ["type", "n"],
            },
        },
        "step07_filtering": {
            "remove_labels_matching_prefix": "MISSING_",
            "min_class_count": 20,
            "top_n_classes": 0,
            "n_clean_labeled_genes": int(sum(retained_counts.values())),
            "n_classes": len(retained_counts),
            "ambiguous_genes_removed_after_filtering": 0,
        },
    }
    (outdir / "gencode_v50_gene_type_label_provenance.json").write_text(
        json.dumps(metadata, indent=2) + "\n"
    )

    print(json.dumps({"n_genes": len(genes), "n_types": len(counts), "counts": counts}, indent=2))


if __name__ == "__main__":
    main()
