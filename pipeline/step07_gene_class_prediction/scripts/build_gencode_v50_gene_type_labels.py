#!/usr/bin/env python
from __future__ import annotations

import argparse
import csv
import gzip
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
DEFAULT_OUTDIR = ROOT / "pipeline" / "step07_gene_class_prediction" / "input_data"
DEFAULT_GENCODE_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/"
    "gencode.v50.annotation.gtf.gz"
)


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description=(
            "Build exact-symbol GENCODE v50 / Ensembl 116 gene_type labels for "
            "the GeneSPAR n=21788 gene order."
        )
    )
    ap.add_argument("--basis-npz", default=str(DEFAULT_BASIS_NPZ))
    ap.add_argument(
        "--gencode-gtf",
        required=True,
        help="Path to gencode.v50.annotation.gtf.gz.",
    )
    ap.add_argument("--outdir", default=str(DEFAULT_OUTDIR))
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


def main() -> None:
    args = parse_args()
    basis_npz = Path(args.basis_npz)
    gencode_gtf = Path(args.gencode_gtf)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    genes = read_genes(basis_npz)
    counts, rows, gencode_header = gencode_gene_type_rows(genes, gencode_gtf)

    write_counts(
        outdir / "gencode_v50_ensembl116_gene_type_counts_for_genespar_n21788.tsv",
        counts,
    )
    write_rows(
        outdir / "genespar_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv",
        rows,
    )

    metadata = {
        "gene_universe_source": repo_path(basis_npz),
        "n_genes": len(genes),
        "gencode_source": repo_path(gencode_gtf),
        "gencode_expected_url": DEFAULT_GENCODE_URL,
        "gencode_release_header": gencode_header,
        "gencode_assignment": (
            "Exact GeneSPAR symbol to GENCODE gene_name on gene records. If "
            "multiple gene records matched a symbol, assign the most frequent "
            "gene_type; ties are resolved lexicographically."
        ),
        "validation_note": (
            "The tracked Step07 label table was revalidated against the Step05 "
            "seed021 basis gene order during repository migration."
        ),
    }
    (outdir / "annotation_count_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")

    print(json.dumps({"n_genes": len(genes), "n_types": len(counts), "counts": counts}, indent=2))


if __name__ == "__main__":
    main()
