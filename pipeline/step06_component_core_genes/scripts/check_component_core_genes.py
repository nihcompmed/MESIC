#!/usr/bin/env python
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import Counter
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


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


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


def check_tracked_outputs(expected: dict) -> None:
    for relative_path, facts in expected["tracked_outputs"].items():
        path = ROOT / relative_path
        if not path.exists():
            raise SystemExit(f"Missing tracked Step06 output: {relative_path}")
        if path.stat().st_size != facts["bytes"]:
            raise SystemExit(f"Size mismatch for {relative_path}")
        if sha256_file(path) != facts["sha256"]:
            raise SystemExit(f"SHA256 mismatch for {relative_path}")
        if path.suffix in {".json", ".tsv", ".txt", ".gmt", ".md"}:
            check_text_has_no_old_paths(path)


def check_aliases_if_present(expected: dict) -> None:
    for relative_path, facts in expected["generated_locally_not_tracked"].items():
        path = ROOT / relative_path
        if not path.exists():
            continue
        if path.stat().st_size != facts["bytes"]:
            raise SystemExit(f"Size mismatch for generated alias {relative_path}")
        if sha256_file(path) != facts["sha256"]:
            raise SystemExit(f"SHA256 mismatch for generated alias {relative_path}")


def check_background_matches_step05(background_path: Path, step05_npz: Path) -> None:
    background = background_path.read_text().splitlines()
    with np.load(step05_npz, allow_pickle=False) as npz:
        genes = np.asarray(npz["genes"]).astype(str).tolist()
    if background != genes:
        raise SystemExit("Step06 modeled background does not match Step05 basis gene order")


def check_component_tables(outdir: Path, expected: dict) -> None:
    summary_rows = read_tsv(outdir / "selected_component_core_gene_summary.tsv")
    simple_rows = read_tsv(outdir / "selected_component_iterpr_gene_sets_simple.tsv")
    long_rows = read_tsv(outdir / "selected_component_core_genes_long.tsv")
    preview_rows = read_tsv(outdir / "selected_component_core_genes_top20_preview.tsv")
    gmt_rows = read_gmt(outdir / "selected_component_iterpr_gene_sets_simple.gmt")
    metadata = json.loads((outdir / "step06_component_core_genes_metadata.json").read_text())

    selected = expected["selected_fit"]
    invariants = expected["core_invariants"]
    if metadata["fit_tag"] != selected["fit_tag"]:
        raise SystemExit("Step06 metadata fit tag mismatch")
    if metadata["n_genes"] != invariants["n_genes"]:
        raise SystemExit("Step06 metadata n_genes mismatch")
    if metadata["n_components"] != invariants["n_components"]:
        raise SystemExit("Step06 metadata n_components mismatch")
    if metadata["component_summary_validation"] != "matched":
        raise SystemExit("Step06 did not validate against the Step05 component summary")

    if len(summary_rows) != invariants["n_components"]:
        raise SystemExit("Step06 component summary row count mismatch")
    if len(simple_rows) != invariants["n_components"]:
        raise SystemExit("Step06 simple TSV row count mismatch")
    if len(gmt_rows) != invariants["n_components"]:
        raise SystemExit("Step06 GMT row count mismatch")
    if len(long_rows) != invariants["n_core_gene_rows"]:
        raise SystemExit("Step06 long core-gene row count mismatch")
    if len(preview_rows) != invariants["n_preview_rows"]:
        raise SystemExit("Step06 preview row count mismatch")

    counts = [int(row["iterpr_gene_count"]) for row in simple_rows]
    if sum(counts) != invariants["n_core_gene_rows"]:
        raise SystemExit("Step06 simple counts do not sum to long-row count")
    if min(counts) != invariants["component_core_count_min"]:
        raise SystemExit("Step06 minimum component core size changed")
    if int(np.median(counts)) != invariants["component_core_count_median"]:
        raise SystemExit("Step06 median component core size changed")
    if max(counts) != invariants["component_core_count_max"]:
        raise SystemExit("Step06 maximum component core size changed")

    gene_counter = Counter(row["gene_symbol"] for row in long_rows)
    if len(gene_counter) != invariants["n_unique_core_genes"]:
        raise SystemExit("Step06 unique core-gene count changed")
    if sum(count > 1 for count in gene_counter.values()) != invariants["n_genes_in_multiple_component_cores"]:
        raise SystemExit("Step06 multi-component core-gene count changed")
    if max(gene_counter.values()) != invariants["max_components_per_gene"]:
        raise SystemExit("Step06 maximum components per gene changed")

    for simple_row, gmt_row in zip(simple_rows, gmt_rows):
        component_code = f"C{int(simple_row['component_1based']):02d}"
        if gmt_row[0] != component_code:
            raise SystemExit(f"GMT component label mismatch for {component_code}")
        simple_genes = simple_row["gene_symbols"].split(",") if simple_row["gene_symbols"] else []
        if len(simple_genes) != int(simple_row["iterpr_gene_count"]):
            raise SystemExit(f"Simple TSV gene count mismatch for {component_code}")
        if gmt_row[2:] != simple_genes:
            raise SystemExit(f"GMT genes do not match simple TSV for {component_code}")

    selected_component = summary_rows[selected["largest_core_component_1based"] - 1]
    if int(selected_component["iterpr_gene_count"]) != selected["largest_core_gene_count"]:
        raise SystemExit("Step06 largest core component count changed")
    if not math.isclose(
        float(metadata["component_retained_energy_median"]),
        selected["median_energy_retained"],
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
    expected_path = outdir / "expected_outputs.json"
    expected = json.loads(expected_path.read_text())

    check_tracked_outputs(expected)
    check_aliases_if_present(expected)
    check_component_tables(outdir, expected)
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
