#!/usr/bin/env python
"""Validate generated Step06 component-core gene outputs.

This is a file-contract and consistency check, not a recomputation of the
selected basis. It validates the Step06 output directory after
`export_selected_component_core_genes.py` has been run, checks that the
component-core tables agree with one another, confirms that the modeled
background matches the Step05 selected-basis gene order, and verifies the
documented invariants for the existing paper result.

The checker does not read `results/step06_component_core_genes/expected_outputs.json`.
`results/` is generated local output and is not part of the reviewer upload
contract.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTDIR = ROOT / "results" / "step06_component_core_genes"
DEFAULT_STEP05_NPZ = (
    ROOT
    / "results"
    / "step05_selected_basis"
    / "genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz"
)
FORBIDDEN_PATH_TOKENS = ["/data/", "/Users/", "redopipeline", "GeneSPARbiowulf"]

EXPECTED_SELECTED_FIT = "k50_ls1_seed021_random_normalized"
EXPECTED_N_GENES = 21788
EXPECTED_N_COMPONENTS = 50
EXPECTED_N_CORE_GENE_ROWS = 4412
EXPECTED_N_PREVIEW_ROWS = 813
EXPECTED_N_UNIQUE_CORE_GENES = 4165
EXPECTED_N_MULTI_COMPONENT_CORE_GENES = 223
EXPECTED_MAX_COMPONENTS_PER_GENE = 4
EXPECTED_CORE_COUNT_MIN = 6
EXPECTED_CORE_COUNT_MEDIAN = 18
EXPECTED_CORE_COUNT_MAX = 1821
EXPECTED_MEDIAN_RETAINED_ENERGY = 0.05057649003181808
EXPECTED_LARGEST_CORE_COMPONENT = 25
EXPECTED_LARGEST_CORE_GENE_COUNT = 1821

REQUIRED_OUTPUTS = [
    "selected_component_iterpr_gene_sets_simple.tsv",
    "selected_component_iterpr_gene_sets_simple.gmt",
    "selected_component_core_gene_summary.tsv",
    "selected_component_core_genes_long.tsv",
    "selected_component_core_genes_wide.tsv",
    "selected_component_core_genes_top20_preview.tsv",
    "selected_n21788_modeled_gene_background.txt",
    "step06_component_core_genes_metadata.json",
]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_gmt(path: Path) -> list[list[str]]:
    with path.open() as handle:
        return [line.rstrip("\n").split("\t") for line in handle if line.strip()]


def check_text_has_no_old_paths(path: Path) -> None:
    text = path.read_text(errors="replace")
    bad = [token for token in FORBIDDEN_PATH_TOKENS if token in text]
    if bad:
        raise SystemExit(f"{path} contains old path tokens: {bad}")


def require_columns(path: Path, rows: list[dict[str, str]], columns: list[str]) -> None:
    observed = list(rows[0]) if rows else []
    missing = [column for column in columns if column not in observed]
    if missing:
        raise SystemExit(f"{path} is missing columns: {missing}")


def check_required_outputs(outdir: Path) -> None:
    missing = [name for name in REQUIRED_OUTPUTS if not (outdir / name).exists()]
    if missing:
        raise SystemExit(f"Missing generated Step06 outputs: {missing}")
    for name in REQUIRED_OUTPUTS:
        path = outdir / name
        if path.suffix in {".json", ".tsv", ".txt", ".gmt", ".md"}:
            check_text_has_no_old_paths(path)


def check_aliases_if_present(outdir: Path) -> None:
    simple_alias = outdir / f"{EXPECTED_SELECTED_FIT}_component_iterpr_gene_sets_simple.tsv"
    gmt_alias = outdir / f"{EXPECTED_SELECTED_FIT}_component_iterpr_gene_sets_simple.gmt"
    if simple_alias.exists() and simple_alias.read_bytes() != (
        outdir / "selected_component_iterpr_gene_sets_simple.tsv"
    ).read_bytes():
        raise SystemExit("Fit-specific simple TSV alias differs from canonical simple TSV")
    if gmt_alias.exists() and gmt_alias.read_bytes() != (
        outdir / "selected_component_iterpr_gene_sets_simple.gmt"
    ).read_bytes():
        raise SystemExit("Fit-specific GMT alias differs from canonical GMT")


def check_background_matches_step05(background_path: Path, step05_npz: Path) -> None:
    if not step05_npz.exists():
        raise SystemExit(f"Missing Step05 selected basis NPZ: {step05_npz}")
    background = background_path.read_text().splitlines()
    with np.load(step05_npz, allow_pickle=False) as npz:
        genes = np.asarray(npz["genes"]).astype(str).tolist()
    if background != genes:
        raise SystemExit("Step06 modeled background does not match Step05 basis gene order")


def check_metadata(metadata: dict) -> None:
    expected_exact = {
        "fit_tag": EXPECTED_SELECTED_FIT,
        "score_matrix_key": "P",
        "n_genes": EXPECTED_N_GENES,
        "n_components": EXPECTED_N_COMPONENTS,
        "n_unique_core_genes": EXPECTED_N_UNIQUE_CORE_GENES,
        "n_core_gene_rows": EXPECTED_N_CORE_GENE_ROWS,
        "n_genes_in_multiple_component_cores": EXPECTED_N_MULTI_COMPONENT_CORE_GENES,
        "max_components_per_gene": EXPECTED_MAX_COMPONENTS_PER_GENE,
        "component_core_count_min": EXPECTED_CORE_COUNT_MIN,
        "component_core_count_max": EXPECTED_CORE_COUNT_MAX,
        "component_summary_validation": "matched",
        "validated_fit_tag": EXPECTED_SELECTED_FIT,
    }
    for key, expected in expected_exact.items():
        if metadata.get(key) != expected:
            raise SystemExit(f"Step06 metadata {key!r} mismatch: {metadata.get(key)!r} != {expected!r}")
    if int(metadata["component_core_count_median"]) != EXPECTED_CORE_COUNT_MEDIAN:
        raise SystemExit("Step06 metadata median component core count changed")
    if not math.isclose(
        float(metadata["component_retained_energy_median"]),
        EXPECTED_MEDIAN_RETAINED_ENERGY,
        rel_tol=0.0,
        abs_tol=1e-15,
    ):
        raise SystemExit("Step06 metadata median retained energy changed")


def check_component_tables(outdir: Path) -> None:
    simple_path = outdir / "selected_component_iterpr_gene_sets_simple.tsv"
    summary_path = outdir / "selected_component_core_gene_summary.tsv"
    long_path = outdir / "selected_component_core_genes_long.tsv"
    wide_path = outdir / "selected_component_core_genes_wide.tsv"
    preview_path = outdir / "selected_component_core_genes_top20_preview.tsv"
    gmt_path = outdir / "selected_component_iterpr_gene_sets_simple.gmt"
    metadata_path = outdir / "step06_component_core_genes_metadata.json"

    simple_rows = read_tsv(simple_path)
    summary_rows = read_tsv(summary_path)
    long_rows = read_tsv(long_path)
    wide_rows = read_tsv(wide_path)
    preview_rows = read_tsv(preview_path)
    gmt_rows = read_gmt(gmt_path)
    metadata = json.loads(metadata_path.read_text())

    require_columns(
        simple_path,
        simple_rows,
        [
            "component_0based",
            "component_1based",
            "iterpr_gene_count",
            "iterpr_retained_energy",
            "iterpr_steps",
            "iterpr_converged",
            "gene_symbols",
        ],
    )
    require_columns(
        long_path,
        long_rows,
        [
            "fit_tag",
            "component_code",
            "iterpr_rank",
            "gene_index_0based",
            "gene_symbol",
            "score",
            "abs_score",
            "score_sign",
            "score_squared",
            "score_energy_fraction_of_component",
            "cumulative_energy_fraction_of_component",
        ],
    )

    check_metadata(metadata)

    if len(summary_rows) != EXPECTED_N_COMPONENTS:
        raise SystemExit("Step06 component summary row count mismatch")
    if len(simple_rows) != EXPECTED_N_COMPONENTS:
        raise SystemExit("Step06 simple TSV row count mismatch")
    if len(gmt_rows) != EXPECTED_N_COMPONENTS:
        raise SystemExit("Step06 GMT row count mismatch")
    if len(long_rows) != EXPECTED_N_CORE_GENE_ROWS:
        raise SystemExit("Step06 long core-gene row count mismatch")
    if len(wide_rows) != EXPECTED_CORE_COUNT_MAX:
        raise SystemExit("Step06 wide core-gene row count mismatch")
    if len(preview_rows) != EXPECTED_N_PREVIEW_ROWS:
        raise SystemExit("Step06 preview row count mismatch")

    component_codes = [f"C{component:02d}" for component in range(1, EXPECTED_N_COMPONENTS + 1)]
    if not wide_rows or list(wide_rows[0]) != component_codes:
        raise SystemExit("Step06 wide core-gene columns do not match C01..C50")

    counts = [int(row["iterpr_gene_count"]) for row in simple_rows]
    if sum(counts) != EXPECTED_N_CORE_GENE_ROWS:
        raise SystemExit("Step06 simple counts do not sum to long-row count")
    if min(counts) != EXPECTED_CORE_COUNT_MIN:
        raise SystemExit("Step06 minimum component core size changed")
    if int(np.median(counts)) != EXPECTED_CORE_COUNT_MEDIAN:
        raise SystemExit("Step06 median component core size changed")
    if max(counts) != EXPECTED_CORE_COUNT_MAX:
        raise SystemExit("Step06 maximum component core size changed")
    if not all(row["iterpr_converged"] == "1" for row in simple_rows):
        raise SystemExit("At least one Step06 fixed-point PR iteration did not converge")

    gene_counter = Counter(row["gene_symbol"] for row in long_rows)
    if len(gene_counter) != EXPECTED_N_UNIQUE_CORE_GENES:
        raise SystemExit("Step06 unique core-gene count changed")
    if sum(count > 1 for count in gene_counter.values()) != EXPECTED_N_MULTI_COMPONENT_CORE_GENES:
        raise SystemExit("Step06 multi-component core-gene count changed")
    if max(gene_counter.values()) != EXPECTED_MAX_COMPONENTS_PER_GENE:
        raise SystemExit("Step06 maximum components per gene changed")

    for simple_row, summary_row, gmt_row in zip(simple_rows, summary_rows, gmt_rows):
        component_1based = int(simple_row["component_1based"])
        component_code = f"C{component_1based:02d}"
        if summary_row["component_code"] != component_code:
            raise SystemExit(f"Component summary label mismatch for {component_code}")
        if gmt_row[0] != component_code:
            raise SystemExit(f"GMT component label mismatch for {component_code}")
        simple_genes = simple_row["gene_symbols"].split(",") if simple_row["gene_symbols"] else []
        if len(simple_genes) != int(simple_row["iterpr_gene_count"]):
            raise SystemExit(f"Simple TSV gene count mismatch for {component_code}")
        if gmt_row[2:] != simple_genes:
            raise SystemExit(f"GMT genes do not match simple TSV for {component_code}")

    long_genes_by_component: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for row in long_rows:
        long_genes_by_component[row["component_code"]].append(
            (int(row["iterpr_rank"]), row["gene_symbol"])
        )
    for component_code, expected_count in zip(component_codes, counts):
        expected_genes = [
            gene
            for _, gene in sorted(long_genes_by_component[component_code], key=lambda item: item[0])
        ]
        observed_genes = [row[component_code] for row in wide_rows[:expected_count]]
        if observed_genes != expected_genes:
            raise SystemExit(f"Wide TSV rank order does not match long TSV for {component_code}")
        if any(row[component_code] for row in wide_rows[expected_count:]):
            raise SystemExit(f"Wide TSV has non-empty padding cells for {component_code}")

    preview_by_component = Counter(row["component_code"] for row in preview_rows)
    for component_code, core_count in zip(component_codes, counts):
        if preview_by_component[component_code] != min(20, core_count):
            raise SystemExit(f"Preview row count mismatch for {component_code}")
    if any(int(row["iterpr_rank"]) > 20 for row in preview_rows):
        raise SystemExit("Step06 preview table contains ranks greater than 20")

    selected_component = summary_rows[EXPECTED_LARGEST_CORE_COMPONENT - 1]
    if selected_component["component_code"] != f"C{EXPECTED_LARGEST_CORE_COMPONENT:02d}":
        raise SystemExit("Step06 largest-core component label changed")
    if int(selected_component["iterpr_gene_count"]) != EXPECTED_LARGEST_CORE_GENE_COUNT:
        raise SystemExit("Step06 largest core component count changed")
    if not math.isclose(
        float(metadata["component_retained_energy_median"]),
        EXPECTED_MEDIAN_RETAINED_ENERGY,
        rel_tol=0.0,
        abs_tol=1e-15,
    ):
        raise SystemExit("Step06 median retained energy changed")


def main() -> None:
    ap = argparse.ArgumentParser(description="Check Step06 component-core outputs.")
    ap.add_argument("--outdir", default=str(DEFAULT_OUTDIR))
    ap.add_argument("--step05-npz", default=str(DEFAULT_STEP05_NPZ))
    args = ap.parse_args()

    outdir = Path(args.outdir)
    check_required_outputs(outdir)
    check_aliases_if_present(outdir)
    check_component_tables(outdir)
    check_background_matches_step05(
        outdir / "selected_n21788_modeled_gene_background.txt",
        Path(args.step05_npz),
    )

    metadata = json.loads((outdir / "step06_component_core_genes_metadata.json").read_text())
    print(
        json.dumps(
            {
                "status": "ok",
                "outdir": str(outdir),
                "selected_fit_tag": metadata["fit_tag"],
                "n_components": metadata["n_components"],
                "n_core_gene_rows": metadata["n_core_gene_rows"],
                "n_unique_core_genes": metadata["n_unique_core_genes"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
