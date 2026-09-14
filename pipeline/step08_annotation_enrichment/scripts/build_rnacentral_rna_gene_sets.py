#!/usr/bin/env python3
"""Build RNAcentral-derived RNA gene sets for Step08 component interpretation.

The RNAcentral id_mapping/database_mappings files use RNAcentral URS identifiers
as their common key. This provenance script joins source-specific RNAcentral
mappings through the human HGNC mapping and writes a GMT in modeled gene-symbol
space. It also writes an audit table so each retained set can be traced back to
the downloaded source files.

Required raw RNAcentral mapping files are `hgnc.tsv`, `mirbase.tsv`,
`mirgenedb.tsv`, `snodb.tsv`, `snopy.tsv`, and `snornadb.tsv`, downloaded from
the RNAcentral release `id_mapping/database_mappings/` directory. The modeled
gene background should be the Step06
`selected_n21788_modeled_gene_background.txt` output.
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_RNACENTRAL_DIR = ROOT / "external_artifacts" / "rnacentral_database_mappings"
DEFAULT_BACKGROUND = (
    ROOT
    / "results"
    / "step06_component_core_genes"
    / "selected_n21788_modeled_gene_background.txt"
)
DEFAULT_OUTDIR = (
    ROOT
    / "supplemental_data"
    / "step08_annotation_gene_sets"
    / "data"
    / "rnacentral"
)

HUMAN_TAXID = "9606"


def clean_gene(value: str) -> str:
    return value.strip().upper()


def display_biotype(biotype: str) -> str:
    labels = {
        "pre_miRNA": "pre-miRNA",
        "miRNA": "miRNA",
        "snoRNA": "snoRNA",
        "scaRNA": "scaRNA",
        "snRNA": "snRNA",
        "rRNA": "rRNA",
        "vault_RNA": "vault RNA",
        "telomerase_RNA": "telomerase RNA",
        "sRNA": "small RNA",
        "lncRNA": "lncRNA",
    }
    return labels.get(biotype, biotype.replace("_", " "))


def read_background(path: Path) -> set[str]:
    genes = {clean_gene(line) for line in path.read_text().splitlines() if line.strip()}
    if not genes:
        raise RuntimeError(f"No modeled background genes were read from {path}")
    return genes


def read_hgnc_bridge(rnacentral_dir: Path, background: set[str]) -> tuple[dict[str, set[str]], dict[str, set[str]]]:
    urs_to_symbols: dict[str, set[str]] = defaultdict(set)
    biotype_to_symbols: dict[str, set[str]] = defaultdict(set)
    path = rnacentral_dir / "hgnc.tsv"
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        for row in reader:
            if len(row) < 6:
                continue
            urs, _db, _acc, taxid, biotype, symbol = row[:6]
            if taxid != HUMAN_TAXID or not symbol:
                continue
            gene = clean_gene(symbol)
            if gene not in background:
                continue
            urs_to_symbols[urs].add(gene)
            biotype_to_symbols[biotype].add(gene)
    return urs_to_symbols, biotype_to_symbols


def read_source_file(path: Path, urs_to_symbols: dict[str, set[str]]) -> dict[str, set[str]]:
    biotype_to_symbols: dict[str, set[str]] = defaultdict(set)
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        for row in reader:
            if len(row) < 6:
                continue
            urs, _db, _acc, taxid, biotype, _name = row[:6]
            if taxid != HUMAN_TAXID:
                continue
            for gene in urs_to_symbols.get(urs, set()):
                biotype_to_symbols[biotype].add(gene)
    return biotype_to_symbols


def write_gmt(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for row in rows:
            genes = sorted(set(row["genes"]))
            if len(genes) < 2:
                continue
            handle.write("\t".join([str(row["term"]), str(row["description"]), *genes]) + "\n")


def write_audit(path: Path, rows: list[dict[str, object]]) -> None:
    fields = [
        "term",
        "description",
        "source_files",
        "selection_rule",
        "modeled_gene_count",
        "modeled_genes_preview",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        for row in rows:
            genes = sorted(set(row["genes"]))
            writer.writerow(
                {
                    "term": row["term"],
                    "description": row["description"],
                    "source_files": row["source_files"],
                    "selection_rule": row["selection_rule"],
                    "modeled_gene_count": len(genes),
                    "modeled_genes_preview": ",".join(genes[:40]),
                }
            )


def add_row(
    rows: list[dict[str, object]],
    term_id: str,
    term_name: str,
    description: str,
    source_files: str,
    selection_rule: str,
    genes: set[str],
) -> None:
    if len(genes) < 2:
        return
    rows.append(
        {
            "term": f"{term_id}|{term_name}",
            "description": description,
            "source_files": source_files,
            "selection_rule": selection_rule,
            "genes": set(genes),
        }
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rnacentral-dir", type=Path, default=DEFAULT_RNACENTRAL_DIR)
    parser.add_argument("--background", type=Path, default=DEFAULT_BACKGROUND)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    rnacentral_dir = args.rnacentral_dir
    outdir = args.outdir
    background = read_background(args.background)
    urs_to_symbols, hgnc_biotypes = read_hgnc_bridge(rnacentral_dir, background)
    source_biotypes = {
        "snoDB": read_source_file(rnacentral_dir / "snodb.tsv", urs_to_symbols),
        "snOPY": read_source_file(rnacentral_dir / "snopy.tsv", urs_to_symbols),
        "snoRNA_DB": read_source_file(rnacentral_dir / "snornadb.tsv", urs_to_symbols),
        "miRBase": read_source_file(rnacentral_dir / "mirbase.tsv", urs_to_symbols),
        "MirGeneDB": read_source_file(rnacentral_dir / "mirgenedb.tsv", urs_to_symbols),
    }

    rows: list[dict[str, object]] = []
    for biotype in sorted(hgnc_biotypes):
        if biotype in {"pre_miRNA", "miRNA", "snoRNA", "scaRNA", "snRNA", "rRNA", "vault_RNA", "telomerase_RNA"}:
            label = display_biotype(biotype)
            add_row(
                rows,
                f"RNACENTRAL_HGNC_BIOTYPE_{biotype.upper()}",
                f"{label} genes",
                f"Human RNAcentral HGNC mappings with biotype {biotype}.",
                "hgnc.tsv",
                f"taxid == 9606, HGNC symbol in modeled background, biotype == {biotype}",
                hgnc_biotypes[biotype],
            )

    for source, by_type in source_biotypes.items():
        for biotype, genes in sorted(by_type.items()):
            if biotype not in {"snoRNA", "scaRNA", "snRNA", "telomerase_RNA"}:
                continue
            label = display_biotype(biotype)
            add_row(
                rows,
                f"RNACENTRAL_{source.upper()}_{biotype.upper()}",
                f"{source} {label} genes",
                f"Human {source} mappings joined to modeled HGNC symbols through RNAcentral URS identifiers.",
                f"{source.lower().replace('snorna_db', 'snornadb')}.tsv,hgnc.tsv",
                f"{source} taxid == 9606, HGNC symbol in modeled background, source biotype == {biotype}",
                genes,
            )

    sno_sca_genes: set[str] = set()
    for source in ("snoDB", "snOPY", "snoRNA_DB"):
        for biotype in ("snoRNA", "scaRNA"):
            sno_sca_genes.update(source_biotypes[source].get(biotype, set()))
    add_row(
        rows,
        "RNACENTRAL_SNODB_SNOPY_SNO_SCA",
        "snoRNA and scaRNA genes",
        "Union of human snoRNA and scaRNA mappings from downloaded RNAcentral snoDB, snOPY, and snoRNA_DB files.",
        "snodb.tsv,snopy.tsv,snornadb.tsv,hgnc.tsv",
        "taxid == 9606, joined through RNAcentral URS to modeled HGNC symbols, source biotype in {snoRNA, scaRNA}",
        sno_sca_genes,
    )

    rows.sort(key=lambda row: (str(row["term"]), len(set(row["genes"]))))
    out_gmt = outdir / "rnacentral_hgnc_joined_rna_gene_sets.gmt"
    out_audit = outdir / "rnacentral_hgnc_joined_rna_gene_sets_audit.tsv"
    write_gmt(out_gmt, rows)
    write_audit(out_audit, rows)
    print(f"Wrote {out_gmt}")
    print(f"Wrote {out_audit}")
    for row in rows:
        print(f"{row['term']}\t{len(set(row['genes']))}")


if __name__ == "__main__":
    main()
