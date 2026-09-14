#!/usr/bin/env python3
"""Convert official GO human GAF + OBO files into BP/MF/CC GMT files.

The conversion is deterministic and source-driven:
  * reads gene-to-GO annotations from a GAF file
  * ignores annotations with a NOT qualifier
  * optionally excludes IEA annotations
  * propagates each annotation to GO ancestors through is_a and part_of links
  * writes one GMT per GO namespace
"""

from __future__ import annotations

import argparse
import gzip
from collections import defaultdict, deque
from pathlib import Path


NAMESPACE_TO_FILE = {
    "biological_process": "go_bp_human_from_gaf.gmt",
    "molecular_function": "go_mf_human_from_gaf.gmt",
    "cellular_component": "go_cc_human_from_gaf.gmt",
}


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def parse_obo(path: Path):
    names: dict[str, str] = {}
    namespaces: dict[str, str] = {}
    parents: dict[str, set[str]] = defaultdict(set)
    obsolete: set[str] = set()

    current: dict[str, list[str] | str | bool] | None = None
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if line == "[Term]":
                if current and "id" in current:
                    store_term(current, names, namespaces, parents, obsolete)
                current = {}
                continue
            if line.startswith("["):
                if current and "id" in current:
                    store_term(current, names, namespaces, parents, obsolete)
                current = None
                continue
            if current is None or not line or line.startswith("!"):
                continue
            if line.startswith("id: "):
                current["id"] = line[4:].strip()
            elif line.startswith("name: "):
                current["name"] = line[6:].strip()
            elif line.startswith("namespace: "):
                current["namespace"] = line[11:].strip()
            elif line.startswith("is_a: "):
                parent = line[6:].split()[0]
                current.setdefault("parents", []).append(parent)
            elif line.startswith("relationship: part_of "):
                parent = line.split()[2]
                current.setdefault("parents", []).append(parent)
            elif line == "is_obsolete: true":
                current["obsolete"] = True

    if current and "id" in current:
        store_term(current, names, namespaces, parents, obsolete)
    return names, namespaces, parents, obsolete


def store_term(current, names, namespaces, parents, obsolete):
    go_id = str(current["id"])
    names[go_id] = str(current.get("name", go_id))
    namespaces[go_id] = str(current.get("namespace", ""))
    parents[go_id].update(current.get("parents", []))
    if current.get("obsolete"):
        obsolete.add(go_id)


def ancestors(go_id: str, parents: dict[str, set[str]], cache: dict[str, set[str]]) -> set[str]:
    if go_id in cache:
        return cache[go_id]
    out = {go_id}
    queue = deque([go_id])
    while queue:
        node = queue.popleft()
        for parent in parents.get(node, set()):
            if parent not in out:
                out.add(parent)
                queue.append(parent)
    cache[go_id] = out
    return out


def parse_gaf(path: Path, exclude_iea: bool) -> tuple[dict[str, set[str]], dict[str, str]]:
    term_to_genes: dict[str, set[str]] = defaultdict(set)
    header: dict[str, str] = {}
    with open_text(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("!"):
                if ":" in line:
                    key, value = line[1:].split(":", 1)
                    header[key.strip()] = value.strip()
                continue
            fields = line.split("\t")
            if len(fields) < 7:
                continue
            qualifier = fields[3]
            if "NOT" in qualifier.split("|"):
                continue
            evidence = fields[6]
            if exclude_iea and evidence == "IEA":
                continue
            gene_symbol = fields[2].strip()
            go_id = fields[4].strip()
            if gene_symbol and go_id:
                term_to_genes[go_id].add(gene_symbol.upper())
    return term_to_genes, header


def write_gmts(args: argparse.Namespace) -> None:
    names, namespaces, parents, obsolete = parse_obo(Path(args.obo))
    direct, header = parse_gaf(Path(args.gaf), args.exclude_iea)
    ancestor_cache: dict[str, set[str]] = {}
    propagated: dict[str, set[str]] = defaultdict(set)

    for go_id, genes in direct.items():
        if go_id in obsolete:
            continue
        for term_id in ancestors(go_id, parents, ancestor_cache):
            if term_id not in obsolete and term_id in namespaces:
                propagated[term_id].update(genes)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    suffix = ".no_iea" if args.exclude_iea else ""
    counts: dict[str, int] = {}

    for namespace, filename in NAMESPACE_TO_FILE.items():
        out_path = outdir / filename.replace(".gmt", f"{suffix}.gmt")
        n_terms = 0
        with out_path.open("w") as out:
            for term_id in sorted(propagated, key=lambda x: (namespaces.get(x, ""), names.get(x, x), x)):
                if namespaces.get(term_id) != namespace:
                    continue
                genes = sorted(propagated[term_id])
                if not (args.min_genes <= len(genes) <= args.max_genes):
                    continue
                term_name = names.get(term_id, term_id)
                description = (
                    f"GO {namespace}; propagated from {Path(args.gaf).name}; "
                    f"gaf-date={header.get('date-generated', 'unknown')}; "
                    f"exclude_iea={args.exclude_iea}"
                )
                out.write(f"{term_id}|{term_name}\t{description}\t" + "\t".join(genes) + "\n")
                n_terms += 1
        counts[namespace] = n_terms
        print(f"Wrote {out_path} ({n_terms} terms)")

    meta_path = outdir / f"go_gmt_conversion_metadata{suffix}.txt"
    with meta_path.open("w") as out:
        out.write(f"gaf={args.gaf}\n")
        out.write(f"obo={args.obo}\n")
        out.write(f"exclude_iea={args.exclude_iea}\n")
        out.write(f"min_genes={args.min_genes}\n")
        out.write(f"max_genes={args.max_genes}\n")
        for key in sorted(header):
            out.write(f"gaf_header_{key}={header[key]}\n")
        for namespace, count in sorted(counts.items()):
            out.write(f"n_terms_{namespace}={count}\n")
    print(f"Wrote {meta_path}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gaf", required=True)
    parser.add_argument("--obo", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--exclude-iea", action="store_true")
    parser.add_argument("--min-genes", type=int, default=5)
    parser.add_argument("--max-genes", type=int, default=2000)
    return parser


if __name__ == "__main__":
    write_gmts(build_parser().parse_args())
