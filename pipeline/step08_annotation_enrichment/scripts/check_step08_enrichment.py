#!/usr/bin/env python
from __future__ import annotations

import json
import os
import hashlib
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
OUTDIR = Path(
    os.environ.get(
        "ANNOTATION_ENRICHMENT_OUTBASE",
        ROOT / "results/step08_annotation_enrichment",
    )
)
EXPECTED_OUTPUTS = OUTDIR / "expected_outputs.json"
FORBIDDEN_PATH_TOKENS = [
    "/data/",
    "/Users/",
    "GeneSPARbiowulf",
    "seed077",
    "step07_wrapper_metadata",
    "07_annotation_enrichment",
]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_tsv(name: str) -> pd.DataFrame:
    path = OUTDIR / name
    if not path.exists():
        raise SystemExit(f"Missing required Step08 output: {path}")
    return pd.read_csv(path, sep="\t")


def check_text_has_no_forbidden_tokens(path: Path) -> None:
    text = path.read_text(errors="replace")
    bad = [token for token in FORBIDDEN_PATH_TOKENS if token in text]
    if bad:
        raise SystemExit(f"{path} contains forbidden path/version tokens: {bad}")


def check_expected_files() -> dict | None:
    if not EXPECTED_OUTPUTS.exists():
        return None
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for collection in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[collection].items():
            path = ROOT / relative_path
            if not path.exists():
                raise SystemExit(f"Missing Step08 {collection} file: {relative_path}")
            if path.stat().st_size != facts["bytes"]:
                raise SystemExit(f"Size mismatch for {relative_path}")
            if sha256_file(path) != facts["sha256"]:
                raise SystemExit(f"SHA256 mismatch for {relative_path}")
            if path.suffix in {".json", ".tsv", ".txt", ".md"}:
                check_text_has_no_forbidden_tokens(path)
    return expected


def require_components(df: pd.DataFrame, name: str) -> None:
    if "component_1based" not in df.columns:
        raise SystemExit(f"{name} is missing component_1based")
    observed = sorted(df["component_1based"].astype(int).unique().tolist())
    expected = list(range(1, 51))
    if observed != expected:
        raise SystemExit(f"{name} does not cover all 50 components: {observed}")


def main() -> None:
    expected = check_expected_files()
    metadata_path = OUTDIR / "run_metadata.json"
    wrapper_path = OUTDIR / "step08_wrapper_metadata.json"
    if not metadata_path.exists():
        raise SystemExit(f"Missing {metadata_path}")
    if not wrapper_path.exists():
        raise SystemExit(f"Missing {wrapper_path}")
    metadata = json.loads(metadata_path.read_text())
    wrapper_metadata = json.loads(wrapper_path.read_text())

    card = read_tsv("component_card_display_table.tsv")
    labels = read_tsv("component_label_summary.tsv")
    coverage = read_tsv("component_go_reactome_rnacentral_theme_coverage_summary.tsv")
    annotation = read_tsv("component_annotation_coverage.tsv")
    themes = read_tsv("component_theme_summary.tsv")
    ledger = read_tsv("component_gene_theme_ledger.tsv")
    diagnostics = read_tsv("unresolved_component_diagnostics.tsv")

    for name, df in [
        ("component_card_display_table.tsv", card),
        ("component_label_summary.tsv", labels),
        ("component_go_reactome_rnacentral_theme_coverage_summary.tsv", coverage),
        ("component_annotation_coverage.tsv", annotation),
    ]:
        require_components(df, name)
        if len(df) != 50:
            raise SystemExit(f"{name} has {len(df)} rows, expected 50")

    if int(metadata["n_components"]) != 50:
        raise SystemExit(f"run_metadata n_components={metadata['n_components']}, expected 50")
    if wrapper_metadata.get("step") != "step08_annotation_enrichment":
        raise SystemExit("step08_wrapper_metadata.json has the wrong step value")
    if len(ledger) < int(metadata["n_core_gene_rows"]):
        raise SystemExit("Gene-theme ledger has fewer rows than input core gene rows")
    unresolved_from_card = int((card["status"].astype(str) == "Unresolved").sum())
    if unresolved_from_card != int(metadata["n_unresolved_components"]):
        raise SystemExit(
            "Card unresolved count does not match metadata: "
            f"{unresolved_from_card} vs {metadata['n_unresolved_components']}"
        )
    if len(diagnostics) != unresolved_from_card:
        raise SystemExit(
            f"Unresolved diagnostics has {len(diagnostics)} rows, expected {unresolved_from_card}"
        )
    if expected is not None:
        invariants = expected["invariants"]
        for key in [
            "n_background_genes",
            "n_components",
            "n_core_gene_rows",
            "n_unique_core_genes",
            "n_gene_sets_input",
            "n_gene_sets_tested_after_background_and_size_filter",
            "n_unresolved_components",
        ]:
            if int(metadata[key]) != int(invariants[key]):
                raise SystemExit(f"run_metadata {key} changed: {metadata[key]} != {invariants[key]}")

    report = {
        "status": "ok",
        "outdir": str(OUTDIR),
        "n_components": int(metadata["n_components"]),
        "n_core_gene_rows": int(metadata["n_core_gene_rows"]),
        "n_unique_core_genes": int(metadata["n_unique_core_genes"]),
        "n_theme_rows": int(len(themes)),
        "n_gene_theme_ledger_rows": int(len(ledger)),
        "n_unresolved_components": unresolved_from_card,
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
