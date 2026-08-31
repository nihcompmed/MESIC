#!/usr/bin/env python3
"""Assign reproducible gene-set themes to fixed-point PR component cores.

This script is intended for manuscript-facing component interpretation. It does
not hand-pick representative genes. Every fixed-point PR core gene is treated as
an equal member of the component core, carried into the output ledger, and
assigned to either one or more statistically supported gene-set theme clusters or
to an explicit unresolved bucket.

Inputs are intentionally plain files:
  * component cores as a TSV, GMT, or directory of component_*_genes.tsv files
  * one or more external gene-set libraries in GMT format
  * an optional modeled-gene background list

The script uses a hypergeometric over-representation test, Benjamini-Hochberg
correction, and a deterministic redundancy-collapse step based on gene overlap
among enriched terms.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


UNRESOLVED_THEME = "Unresolved by selected gene-set libraries"


@dataclass(frozen=True)
class CoreGene:
    component_0based: int
    component_1based: int
    gene: str
    rank: int | None = None


@dataclass(frozen=True)
class GeneSet:
    source: str
    term_id: str
    term_name: str
    description: str
    genes: frozenset[str]

    @property
    def label(self) -> str:
        return f"{self.source}:{self.term_name}"


def clean_gene(gene: str) -> str:
    return gene.strip().upper()


def split_gene_list(value: str) -> list[str]:
    if not value:
        return []
    return [clean_gene(x) for x in re.split(r"[,;\s]+", value) if clean_gene(x)]


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def parse_component_from_filename(path: Path) -> int | None:
    match = re.search(r"component_(\d+)", path.name)
    if not match:
        return None
    return int(match.group(1))


def read_core_dir(path: Path) -> list[CoreGene]:
    rows: list[CoreGene] = []
    for file_path in sorted(path.glob("component_*_genes.tsv")):
        component = parse_component_from_filename(file_path)
        if component is None:
            continue
        _, table = read_tsv(file_path)
        for i, row in enumerate(table, start=1):
            gene = clean_gene(row.get("gene", row.get("gene_symbol", "")))
            if not gene:
                continue
            rank = int(row.get("rank") or i)
            rows.append(
                CoreGene(
                    component_0based=component,
                    component_1based=component + 1,
                    gene=gene,
                    rank=rank,
                )
            )
    return rows


def read_core_gmt(path: Path) -> list[CoreGene]:
    rows: list[CoreGene] = []
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            name = fields[0]
            match = re.search(r"(\d+)", name)
            if not match:
                raise ValueError(f"Could not infer component number from GMT row: {name}")
            component = int(match.group(1))
            if component > 0 and "component_" not in name:
                component_0based = component - 1
            else:
                component_0based = component
            for rank, gene in enumerate(fields[2:], start=1):
                gene_clean = clean_gene(gene)
                if gene_clean:
                    rows.append(
                        CoreGene(
                            component_0based=component_0based,
                            component_1based=component_0based + 1,
                            gene=gene_clean,
                            rank=rank,
                        )
                    )
    return rows


def read_core_tsv(path: Path) -> list[CoreGene]:
    fieldnames, table = read_tsv(path)
    fieldset = set(fieldnames)
    rows: list[CoreGene] = []

    if "gene_symbols" in fieldset:
        for row in table:
            component_0based = int(row.get("component_0based", row.get("component", "0")))
            for rank, gene in enumerate(split_gene_list(row["gene_symbols"]), start=1):
                rows.append(
                    CoreGene(
                        component_0based=component_0based,
                        component_1based=int(row.get("component_1based") or component_0based + 1),
                        gene=gene,
                        rank=rank,
                    )
                )
        return rows

    gene_col = "gene" if "gene" in fieldset else "gene_symbol" if "gene_symbol" in fieldset else None
    if gene_col is None:
        raise ValueError(f"Could not find gene column in {path}")
    for i, row in enumerate(table, start=1):
        gene = clean_gene(row[gene_col])
        if not gene:
            continue
        component_0based = int(row.get("component_0based", row.get("component", "0")))
        rank = int(row.get("rank") or i)
        rows.append(
            CoreGene(
                component_0based=component_0based,
                component_1based=int(row.get("component_1based") or component_0based + 1),
                gene=gene,
                rank=rank,
            )
        )
    return rows


def read_core(path: Path) -> list[CoreGene]:
    if path.is_dir():
        rows = read_core_dir(path)
    elif path.suffix.lower() == ".gmt":
        rows = read_core_gmt(path)
    else:
        rows = read_core_tsv(path)
    if not rows:
        raise ValueError(f"No core genes were read from {path}")
    return rows


def parse_source_path(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        source, path = spec.split("=", 1)
        return source.strip(), Path(path)
    path = Path(spec)
    return path.stem, path


def read_gmt(spec: str) -> list[GeneSet]:
    source, path = parse_source_path(spec)
    if is_disallowed_internal_source(source, path):
        raise ValueError(
            "Refusing internal/LLM-generated gene-set source by default: "
            f"{source}={path}. Use peer-reviewed or database-derived GMTs "
            "such as GO, Reactome, or MSigDB for manuscript theme assignment."
        )
    gene_sets: list[GeneSet] = []
    with path.open() as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            term_id = fields[0].strip()
            description = fields[1].strip()
            term_name = term_id
            if "|" in term_id:
                possible_id, possible_name = term_id.split("|", 1)
                term_id = possible_id.strip()
                term_name = possible_name.strip() or term_id
            genes = frozenset(clean_gene(g) for g in fields[2:] if clean_gene(g))
            if genes:
                gene_sets.append(GeneSet(source, term_id, term_name, description, genes))
            else:
                print(f"Warning: empty gene set at {path}:{line_number}")
    return gene_sets


def is_disallowed_internal_source(source: str, path: Path) -> bool:
    text = f"{source} {path.name}".lower()
    if "biobasis" in text or "biofunction16" in text:
        return True
    return re.search(r"(^|[^a-z0-9])llm([^a-z0-9]|$)", text) is not None


def read_background(path: Path | None, cores: Iterable[CoreGene], gene_sets: Iterable[GeneSet]) -> set[str]:
    if path is None:
        background = {row.gene for row in cores}
        for gs in gene_sets:
            background.update(gs.genes)
        print(
            "Warning: no --background supplied; using union of core and gene-set genes. "
            "For manuscript analyses, pass the full modeled gene universe."
        )
        return background

    genes: set[str] = set()
    with path.open(newline="") as handle:
        sample = handle.read(4096)
        handle.seek(0)
        delimiter = "\t" if "\t" in sample else ","
        first = handle.readline().strip()
        handle.seek(0)
        if delimiter in first and any(x in first.lower() for x in ["gene", "symbol"]):
            reader = csv.DictReader(handle, delimiter=delimiter)
            fieldnames = reader.fieldnames or []
            gene_col = next((x for x in fieldnames if x.lower() in {"gene", "gene_symbol", "symbol"}), fieldnames[0])
            for row in reader:
                gene = clean_gene(row.get(gene_col, ""))
                if gene:
                    genes.add(gene)
        else:
            for line in handle:
                first_token = re.split(r"[\t,\s]+", line.strip())[0]
                gene = clean_gene(first_token)
                if gene:
                    genes.add(gene)
    if not genes:
        raise ValueError(f"No background genes were read from {path}")
    return genes


def log_choose(n: int, k: int) -> float:
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def logsumexp(values: list[float]) -> float:
    finite = [v for v in values if not math.isinf(v)]
    if not finite:
        return float("-inf")
    m = max(finite)
    return m + math.log(sum(math.exp(v - m) for v in finite))


def hypergeom_tail(k: int, n: int, K: int, N: int) -> float:
    if k <= 0:
        return 1.0
    lower = max(k, n - (N - K))
    upper = min(K, n)
    if lower > upper:
        return 1.0
    denom = log_choose(N, n)
    terms = [log_choose(K, i) + log_choose(N - K, n - i) - denom for i in range(lower, upper + 1)]
    return min(1.0, math.exp(logsumexp(terms)))


def bh_adjust(pvalues: list[float]) -> list[float]:
    if not pvalues:
        return []
    order = sorted(range(len(pvalues)), key=lambda i: pvalues[i])
    qvalues = [1.0] * len(pvalues)
    running = 1.0
    m = len(pvalues)
    for rank, idx in reversed(list(enumerate(order, start=1))):
        running = min(running, pvalues[idx] * m / rank)
        qvalues[idx] = min(1.0, running)
    return qvalues


def jaccard(a: set[str], b: set[str]) -> float:
    if not a and not b:
        return 1.0
    return len(a & b) / len(a | b)


def overlap_coefficient(a: set[str], b: set[str]) -> float:
    denom = min(len(a), len(b))
    if denom == 0:
        return 0.0
    return len(a & b) / denom


def compact_term_list(rows: list[dict[str, object]], max_terms: int) -> str:
    labels = []
    for row in rows[:max_terms]:
        labels.append(f"{row['source']}:{row['term_name']}[{row['overlap_count']}/{row['term_size_in_background']}]")
    return "; ".join(labels)


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fieldnames})


def format_genes(genes: Iterable[str], max_genes: int) -> str:
    ordered = sorted(genes)
    if len(ordered) <= max_genes:
        return ",".join(ordered)
    return ",".join(ordered[:max_genes]) + f",...(+{len(ordered) - max_genes})"


def format_number(value: object) -> str:
    if value == "":
        return ""
    return f"{float(value):.6g}"


def parse_source_max_term_sizes(values: list[str] | None) -> dict[str, int]:
    source_limits: dict[str, int] = {}
    for value in values or []:
        if "=" not in value:
            raise ValueError(f"Expected SOURCE=MAX for --source-max-term-size, got {value!r}")
        source, limit = value.split("=", 1)
        source = source.strip()
        if not source:
            raise ValueError(f"Missing source in --source-max-term-size {value!r}")
        source_limits[source] = int(limit)
    return source_limits


def unresolved_note(best_row: dict[str, object] | None, n_input_annotated: int, n_tested_annotated: int) -> str:
    if n_input_annotated == 0:
        return "No core genes were present in any supplied gene-set library after background matching."
    if n_tested_annotated == 0:
        return "Core genes were present in supplied libraries, but only in terms outside the term-size filters."
    if best_row is None:
        return "No tested term reached the minimum overlap threshold."
    return "Best overlapping tested term did not pass the prespecified adjusted-q threshold."


def run(args: argparse.Namespace) -> None:
    core_rows = read_core(Path(args.core))
    gene_sets = [gs for spec in args.gmt for gs in read_gmt(spec)]
    if not gene_sets:
        raise ValueError("At least one non-empty GMT gene-set library is required")

    background = read_background(Path(args.background) if args.background else None, core_rows, gene_sets)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    source_max_term_sizes = parse_source_max_term_sizes(args.source_max_term_size)

    component_genes: dict[int, set[str]] = defaultdict(set)
    component_gene_rows: dict[int, list[CoreGene]] = defaultdict(list)
    for row in core_rows:
        if row.gene in background:
            component_genes[row.component_0based].add(row.gene)
            component_gene_rows[row.component_0based].append(row)

    filtered_gene_sets: list[GeneSet] = []
    for gs in gene_sets:
        term_genes = frozenset(g for g in gs.genes if g in background)
        max_term_size = source_max_term_sizes.get(gs.source, args.max_term_size)
        if args.min_term_size <= len(term_genes) <= max_term_size:
            filtered_gene_sets.append(
                GeneSet(gs.source, gs.term_id, gs.term_name, gs.description, term_genes)
            )
    input_gene_set_genes = set().union(*(set(gs.genes) & background for gs in gene_sets)) if gene_sets else set()
    tested_gene_set_genes = set().union(*(set(gs.genes) for gs in filtered_gene_sets)) if filtered_gene_sets else set()
    annotation_coverage_rows: list[dict[str, object]] = []
    for component in sorted(component_genes):
        core = component_genes[component]
        n_input_annotated = len(core & input_gene_set_genes)
        n_tested_annotated = len(core & tested_gene_set_genes)
        n_core = len(core)
        annotation_coverage_rows.append(
            {
                "component_0based": component,
                "component_1based": component + 1,
                "core_gene_count": n_core,
                "n_core_genes_in_any_input_gene_set": n_input_annotated,
                "n_core_genes_without_any_input_gene_set": n_core - n_input_annotated,
                "pct_core_genes_without_any_input_gene_set": 100.0 * (n_core - n_input_annotated) / n_core if n_core else 0.0,
                "n_core_genes_in_any_tested_gene_set": n_tested_annotated,
                "n_core_genes_without_any_tested_gene_set": n_core - n_tested_annotated,
                "pct_core_genes_without_any_tested_gene_set": 100.0 * (n_core - n_tested_annotated) / n_core if n_core else 0.0,
            }
        )

    enrichment_rows: list[dict[str, object]] = []
    N = len(background)
    for component in sorted(component_genes):
        core = component_genes[component]
        n = len(core)
        for gs in filtered_gene_sets:
            overlap = core & set(gs.genes)
            k = len(overlap)
            if k < args.min_overlap:
                continue
            pvalue = hypergeom_tail(k=k, n=n, K=len(gs.genes), N=N)
            enrichment_rows.append(
                {
                    "component_0based": component,
                    "component_1based": component + 1,
                    "source": gs.source,
                    "term_id": gs.term_id,
                    "term_name": gs.term_name,
                    "description": gs.description,
                    "core_size": n,
                    "term_size_in_background": len(gs.genes),
                    "overlap_count": k,
                    "overlap_fraction_of_core": k / n if n else 0.0,
                    "overlap_fraction_of_term": k / len(gs.genes) if gs.genes else 0.0,
                    "pvalue": pvalue,
                    "overlap_genes": ",".join(sorted(overlap)),
                    "_term_genes": set(gs.genes),
                    "_overlap_set": set(overlap),
                }
            )

    q_global = bh_adjust([float(row["pvalue"]) for row in enrichment_rows])
    for row, q in zip(enrichment_rows, q_global):
        row["q_global_bh"] = q
    by_component: dict[int, list[int]] = defaultdict(list)
    for i, row in enumerate(enrichment_rows):
        by_component[int(row["component_0based"])].append(i)
    for indices in by_component.values():
        q_component = bh_adjust([float(enrichment_rows[i]["pvalue"]) for i in indices])
        for i, q in zip(indices, q_component):
            enrichment_rows[i]["q_component_bh"] = q

    theme_rows: list[dict[str, object]] = []
    gene_ledger_rows: list[dict[str, object]] = []
    label_rows: list[dict[str, object]] = []
    unresolved_diagnostic_rows: list[dict[str, object]] = []

    theme_lookup: dict[int, list[dict[str, object]]] = {}
    for component in sorted(component_genes):
        candidates = [
            row
            for row in enrichment_rows
            if int(row["component_0based"]) == component
            and (
                args.filter_q == "none"
                or float(row[f"q_{args.filter_q}_bh"]) <= args.q_threshold
            )
        ]
        candidates.sort(
            key=lambda row: (
                float(row.get(f"q_{args.filter_q}_bh", row["pvalue"])) if args.filter_q != "none" else float(row["pvalue"]),
                float(row["pvalue"]),
                -int(row["overlap_count"]),
                str(row["source"]),
                str(row["term_name"]),
            )
        )

        clusters: list[list[dict[str, object]]] = []
        cluster_genes: list[set[str]] = []
        for row in candidates:
            overlap_set = set(row["_overlap_set"])
            assigned = False
            for i, genes in enumerate(cluster_genes):
                if (
                    jaccard(overlap_set, genes) >= args.cluster_jaccard
                    or overlap_coefficient(overlap_set, genes) >= args.cluster_overlap_coeff
                ):
                    clusters[i].append(row)
                    genes.update(overlap_set)
                    assigned = True
                    break
            if not assigned:
                clusters.append([row])
                cluster_genes.append(set(overlap_set))

        if args.max_themes_per_component > 0:
            clusters = clusters[: args.max_themes_per_component]
            cluster_genes = cluster_genes[: args.max_themes_per_component]

        component_theme_records: list[dict[str, object]] = []
        for theme_rank, (cluster, genes) in enumerate(zip(clusters, cluster_genes), start=1):
            seed = cluster[0]
            genes_in_theme = genes & component_genes[component]
            record = {
                "component_0based": component,
                "component_1based": component + 1,
                "theme_rank": theme_rank,
                "theme_label": seed["term_name"],
                "theme_source": seed["source"],
                "seed_term_id": seed["term_id"],
                "seed_term_name": seed["term_name"],
                "seed_term_pvalue": f"{float(seed['pvalue']):.6g}",
                "seed_term_q_component_bh": f"{float(seed['q_component_bh']):.6g}",
                "seed_term_q_global_bh": f"{float(seed['q_global_bh']):.6g}",
                "theme_gene_count": len(genes_in_theme),
                "theme_fraction_of_core_genes": f"{len(genes_in_theme) / len(component_genes[component]):.6g}",
                "theme_genes": format_genes(genes_in_theme, args.max_genes_reported),
                "_theme_gene_set": set(genes_in_theme),
                "supporting_terms": compact_term_list(cluster, args.max_terms_reported),
                "n_supporting_terms": len(cluster),
            }
            component_theme_records.append(record)
            theme_rows.append(record)

        theme_lookup[component] = component_theme_records

        covered = (
            set().union(*(set(r["_theme_gene_set"]) for r in component_theme_records))
            if component_theme_records
            else set()
        )
        unresolved = component_genes[component] - covered
        label_rows.append(
            {
                "component_0based": component,
                "component_1based": component + 1,
                "core_gene_count": len(component_genes[component]),
                "n_supported_themes": len(component_theme_records),
                "suggested_component_label": " + ".join(
                    str(r["theme_label"]) for r in component_theme_records[: args.label_top_themes]
                )
                or UNRESOLVED_THEME,
                "top_theme_fraction_of_core_genes": component_theme_records[0]["theme_fraction_of_core_genes"] if component_theme_records else "0",
                "unresolved_gene_count": len(unresolved),
                "unresolved_fraction_of_core_genes": f"{len(unresolved) / len(component_genes[component]):.6g}",
            }
        )

        if not component_theme_records:
            core = component_genes[component]
            component_enrichment_rows = [
                row for row in enrichment_rows if int(row["component_0based"]) == component
            ]
            best_row = min(
                component_enrichment_rows,
                key=lambda row: (
                    float(row["pvalue"]),
                    float(row["q_component_bh"]),
                    -int(row["overlap_count"]),
                    str(row["source"]),
                    str(row["term_name"]),
                ),
                default=None,
            )
            n_input_annotated = len(core & input_gene_set_genes)
            n_tested_annotated = len(core & tested_gene_set_genes)
            unresolved_diagnostic_rows.append(
                {
                    "component_0based": component,
                    "component_1based": component + 1,
                    "core_gene_count": len(core),
                    "n_core_genes_in_any_input_gene_set": n_input_annotated,
                    "fraction_core_genes_in_any_input_gene_set": f"{n_input_annotated / len(core):.6g}",
                    "n_core_genes_in_any_tested_gene_set": n_tested_annotated,
                    "fraction_core_genes_in_any_tested_gene_set": f"{n_tested_annotated / len(core):.6g}",
                    "n_terms_with_min_overlap": len(component_enrichment_rows),
                    "best_nominal_source": best_row["source"] if best_row else "",
                    "best_nominal_term_id": best_row["term_id"] if best_row else "",
                    "best_nominal_term_name": best_row["term_name"] if best_row else "",
                    "best_nominal_term_size_in_background": best_row["term_size_in_background"] if best_row else "",
                    "best_nominal_overlap_count": best_row["overlap_count"] if best_row else "",
                    "best_nominal_overlap_fraction_of_core": format_number(best_row["overlap_fraction_of_core"]) if best_row else "",
                    "best_nominal_pvalue": format_number(best_row["pvalue"]) if best_row else "",
                    "best_nominal_q_component_bh": format_number(best_row["q_component_bh"]) if best_row else "",
                    "best_nominal_q_global_bh": format_number(best_row["q_global_bh"]) if best_row else "",
                    "best_nominal_overlap_genes": best_row["overlap_genes"] if best_row else "",
                    "diagnostic_note": unresolved_note(best_row, n_input_annotated, n_tested_annotated),
                }
            )

    for component in sorted(component_genes):
        records = theme_lookup.get(component, [])
        gene_to_themes: dict[str, list[dict[str, object]]] = defaultdict(list)
        for record in records:
            for gene in record["_theme_gene_set"]:
                gene_to_themes[gene].append(record)
        for row in sorted(component_gene_rows[component], key=lambda r: (r.rank is None, r.rank or 0, r.gene)):
            themes = gene_to_themes.get(row.gene, [])
            if not themes:
                gene_ledger_rows.append(
                    {
                        "component_0based": component,
                        "component_1based": component + 1,
                        "gene": row.gene,
                        "rank": row.rank or "",
                        "theme_rank": "",
                        "theme_label": UNRESOLVED_THEME,
                        "theme_source": "",
                        "assignment_type": "unresolved",
                    }
                )
            else:
                for theme in themes:
                    gene_ledger_rows.append(
                        {
                            "component_0based": component,
                            "component_1based": component + 1,
                            "gene": row.gene,
                            "rank": row.rank or "",
                            "theme_rank": theme["theme_rank"],
                            "theme_label": theme["theme_label"],
                            "theme_source": theme["theme_source"],
                            "assignment_type": "supported",
                        }
                    )

    enrichment_out = [
        {k: v for k, v in row.items() if not k.startswith("_")}
        for row in sorted(
            enrichment_rows,
            key=lambda row: (
                int(row["component_0based"]),
                float(row["q_component_bh"]),
                float(row["pvalue"]),
                str(row["source"]),
                str(row["term_name"]),
            ),
        )
    ]

    write_tsv(
        outdir / "component_theme_enrichment_all_terms.tsv",
        enrichment_out,
        [
            "component_0based",
            "component_1based",
            "source",
            "term_id",
            "term_name",
            "description",
            "core_size",
            "term_size_in_background",
            "overlap_count",
            "overlap_fraction_of_core",
            "overlap_fraction_of_term",
            "pvalue",
            "q_component_bh",
            "q_global_bh",
            "overlap_genes",
        ],
    )
    write_tsv(
        outdir / "component_theme_summary.tsv",
        theme_rows,
        [
            "component_0based",
            "component_1based",
            "theme_rank",
            "theme_label",
            "theme_source",
            "seed_term_id",
            "seed_term_name",
            "seed_term_pvalue",
            "seed_term_q_component_bh",
            "seed_term_q_global_bh",
            "theme_gene_count",
            "theme_fraction_of_core_genes",
            "theme_genes",
            "supporting_terms",
            "n_supporting_terms",
        ],
    )
    write_tsv(
        outdir / "component_gene_theme_ledger.tsv",
        gene_ledger_rows,
        [
            "component_0based",
            "component_1based",
            "gene",
            "rank",
            "theme_rank",
            "theme_label",
            "theme_source",
            "assignment_type",
        ],
    )
    write_tsv(
        outdir / "component_label_summary.tsv",
        label_rows,
        [
            "component_0based",
            "component_1based",
            "core_gene_count",
            "n_supported_themes",
            "suggested_component_label",
            "top_theme_fraction_of_core_genes",
            "unresolved_gene_count",
            "unresolved_fraction_of_core_genes",
        ],
    )
    write_tsv(
        outdir / "unresolved_component_diagnostics.tsv",
        unresolved_diagnostic_rows,
        [
            "component_0based",
            "component_1based",
            "core_gene_count",
            "n_core_genes_in_any_input_gene_set",
            "fraction_core_genes_in_any_input_gene_set",
            "n_core_genes_in_any_tested_gene_set",
            "fraction_core_genes_in_any_tested_gene_set",
            "n_terms_with_min_overlap",
            "best_nominal_source",
            "best_nominal_term_id",
            "best_nominal_term_name",
            "best_nominal_term_size_in_background",
            "best_nominal_overlap_count",
            "best_nominal_overlap_fraction_of_core",
            "best_nominal_pvalue",
            "best_nominal_q_component_bh",
            "best_nominal_q_global_bh",
            "best_nominal_overlap_genes",
            "diagnostic_note",
        ],
    )
    write_tsv(
        outdir / "component_annotation_coverage.tsv",
        annotation_coverage_rows,
        [
            "component_0based",
            "component_1based",
            "core_gene_count",
            "n_core_genes_in_any_input_gene_set",
            "n_core_genes_without_any_input_gene_set",
            "pct_core_genes_without_any_input_gene_set",
            "n_core_genes_in_any_tested_gene_set",
            "n_core_genes_without_any_tested_gene_set",
            "pct_core_genes_without_any_tested_gene_set",
        ],
    )

    metadata = {
        "core": str(Path(args.core)),
        "gmt": args.gmt,
        "background": args.background,
        "n_background_genes": len(background),
        "n_components": len(component_genes),
        "n_core_gene_rows": len(core_rows),
        "n_unique_core_genes": len({row.gene for row in core_rows}),
        "n_gene_sets_input": len(gene_sets),
        "n_gene_sets_tested_after_background_and_size_filter": len(filtered_gene_sets),
        "n_unresolved_components": len(unresolved_diagnostic_rows),
        "min_overlap": args.min_overlap,
        "min_term_size": args.min_term_size,
        "max_term_size": args.max_term_size,
        "source_max_term_size": source_max_term_sizes,
        "q_threshold": args.q_threshold,
        "filter_q": args.filter_q,
        "cluster_jaccard": args.cluster_jaccard,
        "cluster_overlap_coeff": args.cluster_overlap_coeff,
        "max_themes_per_component": args.max_themes_per_component,
        "unresolved_theme_label": UNRESOLVED_THEME,
        "method_summary": (
            "Hypergeometric over-representation against the supplied background; "
            "Benjamini-Hochberg correction; deterministic greedy collapse of "
            "redundant enriched terms by overlap among component-core genes; "
            "all fixed-point PR core genes are analyzed as a component core set; "
            "exhaustive gene ledger with unresolved bucket for genes not covered "
            "by selected significant themes."
        ),
    }
    with (outdir / "run_metadata.json").open("w") as handle:
        json.dump(metadata, handle, indent=2, sort_keys=True)

    print(f"Wrote {outdir / 'component_theme_enrichment_all_terms.tsv'}")
    print(f"Wrote {outdir / 'component_theme_summary.tsv'}")
    print(f"Wrote {outdir / 'component_gene_theme_ledger.tsv'}")
    print(f"Wrote {outdir / 'component_label_summary.tsv'}")
    print(f"Wrote {outdir / 'unresolved_component_diagnostics.tsv'}")
    print(f"Wrote {outdir / 'component_annotation_coverage.tsv'}")
    print(f"Wrote {outdir / 'run_metadata.json'}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--core", required=True, help="Component core TSV/GMT or directory of component_*_genes.tsv files.")
    parser.add_argument(
        "--gmt",
        required=True,
        action="append",
        help="Gene-set GMT. May be repeated. Use SOURCE=/path/library.gmt to set a source label.",
    )
    parser.add_argument(
        "--background",
        help="One-column gene universe, or CSV/TSV with gene/gene_symbol/symbol column. Use the modeled genes.",
    )
    parser.add_argument("--outdir", required=True, help="Output directory.")
    parser.add_argument("--min-overlap", type=int, default=2, help="Minimum core genes overlapping a tested term.")
    parser.add_argument("--min-term-size", type=int, default=5, help="Minimum term size after background filtering.")
    parser.add_argument("--max-term-size", type=int, default=500, help="Maximum term size after background filtering.")
    parser.add_argument(
        "--source-max-term-size",
        action="append",
        help="Optional source-specific maximum term size as SOURCE=MAX. May be repeated.",
    )
    parser.add_argument("--q-threshold", type=float, default=0.05, help="Adjusted p-value threshold for theme inclusion.")
    parser.add_argument(
        "--filter-q",
        choices=["component", "global", "none"],
        default="component",
        help="Which BH q-value to use when selecting terms for theme clustering.",
    )
    parser.add_argument(
        "--cluster-jaccard",
        type=float,
        default=0.50,
        help="Greedy redundancy threshold using Jaccard overlap among component-overlap genes.",
    )
    parser.add_argument(
        "--cluster-overlap-coeff",
        type=float,
        default=0.70,
        help="Greedy redundancy threshold using overlap coefficient among component-overlap genes.",
    )
    parser.add_argument(
        "--max-themes-per-component",
        type=int,
        default=0,
        help="Optional cap on retained themes per component; 0 keeps all significant theme clusters.",
    )
    parser.add_argument("--max-genes-reported", type=int, default=80)
    parser.add_argument("--max-terms-reported", type=int, default=8)
    parser.add_argument("--label-top-themes", type=int, default=2)
    return parser


if __name__ == "__main__":
    run(build_parser().parse_args())
