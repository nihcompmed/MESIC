#!/usr/bin/env python
"""Run Step08 external annotation enrichment for MESIC component cores.

Inputs:
  * Step06 component-core table:
    `results/step06_component_core_genes/selected_component_iterpr_gene_sets_simple.tsv`
  * Step06 modeled-gene background:
    `results/step06_component_core_genes/selected_n21788_modeled_gene_background.txt`
  * Frozen GO, Reactome, and RNAcentral GMT snapshots in
    `supplemental_data/step08_annotation_gene_sets/data/`

Outputs are written to `results/step08_annotation_enrichment/` by default:
  * all tested/enriched gene-set terms
  * collapsed component theme summaries
  * per-gene theme ledger
  * component label, coverage, card-display, and unresolved-diagnostic tables
  * run metadata including exact input checksums

The default GMT snapshots are checksum-locked because Step08 is intended to
reproduce the reported MESIC results, not to silently follow future database
updates from GO, Reactome, or RNAcentral.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
STEP_DIR = Path(__file__).resolve().parents[1]
EXTERNAL = Path(
    os.environ.get(
        "STEP08_GENE_SET_DIR",
        ROOT / "supplemental_data/step08_annotation_gene_sets/data",
    )
)
ASSIGN_SCRIPT = STEP_DIR / "scripts" / "assign_component_themes_from_gene_sets.py"

EXPECTED_GMT_SHA256 = {
    "GO_BP": "a7d42e7a48340ddbd5c7373e7ae3828039f181dbdbfa7f9d06731d95dfd8f82e",
    "GO_CC": "808aad756405607f2e61238d65932738e52bfc967ecc49fb9c9c61575543eabf",
    "GO_MF": "95403ef026c8118326c5fcd2465475d96b641d3836cac1b627b887f51750f1b1",
    "Reactome": "89983d5c1f0af11c52edfeee7323eb425580ac6281d387a528562ab1787ce56b",
    "RNAcentral": "aa0b4015ccbe587cb9b080a654c49e92d7c1ebf647a13ffd12bc6a6cfc8bca4d",
}


def default_path(env_name: str, relative: str) -> Path:
    value = os.environ.get(env_name)
    return Path(value) if value else ROOT / relative


CORE = default_path(
    "COMPONENT_CORE_TSV",
    "results/step06_component_core_genes/selected_component_iterpr_gene_sets_simple.tsv",
)
BACKGROUND = default_path(
    "COMPONENT_CORE_BACKGROUND",
    "results/step06_component_core_genes/selected_n21788_modeled_gene_background.txt",
)
OUTDIR = default_path(
    "ANNOTATION_ENRICHMENT_OUTBASE",
    "results/step08_annotation_enrichment",
)

DEFAULT_MAX_TERM_SIZE = 500
RNACENTRAL_MAX_TERM_SIZE = 2500
Q_THRESHOLD = 0.05
FILTER_Q = "component"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"No rows to write: {path}")
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def public_path(path: Path) -> str:
    try:
        return path.resolve().relative_to(ROOT.resolve()).as_posix()
    except ValueError:
        return str(path)


def gmt_specs() -> list[tuple[str, Path]]:
    return [
        ("GO_BP", EXTERNAL / "go" / "go_bp_human_from_gaf.gmt"),
        ("GO_MF", EXTERNAL / "go" / "go_mf_human_from_gaf.gmt"),
        ("GO_CC", EXTERNAL / "go" / "go_cc_human_from_gaf.gmt"),
        ("Reactome", EXTERNAL / "reactome" / "ReactomePathways.gmt"),
        ("RNAcentral", EXTERNAL / "rnacentral" / "rnacentral_hgnc_joined_rna_gene_sets.gmt"),
    ]


def validate_inputs(gmts: list[tuple[str, Path]]) -> None:
    missing = [CORE, BACKGROUND, ASSIGN_SCRIPT]
    missing.extend(path for _, path in gmts)
    missing = [path for path in missing if not path.exists()]
    if missing:
        raise FileNotFoundError("Missing Step08 inputs:\n" + "\n".join(str(path) for path in missing))
    for source, path in gmts:
        expected = EXPECTED_GMT_SHA256[source]
        observed = file_sha256(path)
        if observed != expected:
            raise ValueError(
                f"{public_path(path)} does not match the frozen Step08 {source} "
                f"GMT checksum: {observed} != {expected}. Exact reproduction uses "
                "the Supplemental Data Step08 GMT snapshots."
            )


def run_assignment(gmts: list[tuple[str, Path]]) -> None:
    cmd = [
        sys.executable,
        str(ASSIGN_SCRIPT),
        "--core",
        public_path(CORE),
        "--background",
        public_path(BACKGROUND),
        "--outdir",
        public_path(OUTDIR),
        "--min-overlap",
        "2",
        "--min-term-size",
        "5",
        "--max-term-size",
        str(DEFAULT_MAX_TERM_SIZE),
        "--source-max-term-size",
        f"RNAcentral={RNACENTRAL_MAX_TERM_SIZE}",
        "--q-threshold",
        str(Q_THRESHOLD),
        "--filter-q",
        FILTER_Q,
    ]
    for source, path in gmts:
        cmd.extend(["--gmt", f"{source}={public_path(path)}"])
    subprocess.run(cmd, check=True, cwd=ROOT)


def write_group_coverage_summary() -> Path:
    labels = {int(row["component_1based"]): row for row in read_tsv(OUTDIR / "component_label_summary.tsv")}
    themes = read_tsv(OUTDIR / "component_theme_summary.tsv")
    ledger = read_tsv(OUTDIR / "component_gene_theme_ledger.tsv")

    source_groups = {
        "GO_Reactome": {"GO_BP", "GO_MF", "GO_CC", "Reactome"},
        "RNAcentral": {"RNAcentral"},
    }
    rows: list[dict[str, object]] = []
    for component in range(1, 51):
        lab = labels[component]
        sub_themes = [row for row in themes if int(row["component_1based"]) == component]
        sub_ledger = [row for row in ledger if int(row["component_1based"]) == component]
        core_gene_count = int(lab["core_gene_count"])
        unresolved_gene_count = int(lab["unresolved_gene_count"])
        row: dict[str, object] = {
            "component_1based": component,
            "component_code": f"C{component:02d}",
            "core_gene_count": core_gene_count,
            "n_supported_themes_total": int(lab["n_supported_themes"]),
            "genes_in_any_retained_theme": core_gene_count - unresolved_gene_count,
            "unresolved_gene_count": unresolved_gene_count,
            "suggested_component_label": lab["suggested_component_label"],
        }
        for group, sources in source_groups.items():
            group_themes = [row for row in sub_themes if row["theme_source"] in sources]
            covered = {
                row["gene"]
                for row in sub_ledger
                if row["theme_source"] in sources and row["assignment_type"] == "supported"
            }
            row[f"n_{group}_themes"] = len(group_themes)
            row[f"n_genes_in_{group}_themes"] = len(covered)
            row[f"top_{group}_theme"] = group_themes[0]["theme_label"] if group_themes else ""
        rows.append(row)

    summary_path = OUTDIR / "component_go_reactome_rnacentral_theme_coverage_summary.tsv"
    write_tsv(summary_path, rows)
    return summary_path


def write_card_display_table() -> Path:
    labels = {int(row["component_1based"]): row for row in read_tsv(OUTDIR / "component_label_summary.tsv")}
    themes = read_tsv(OUTDIR / "component_theme_summary.tsv")
    diagnostics = {
        int(row["component_1based"]): row
        for row in read_tsv(OUTDIR / "unresolved_component_diagnostics.tsv")
    }
    themes_by_component: dict[int, list[dict[str, str]]] = {}
    for row in themes:
        component = int(row["component_1based"])
        themes_by_component.setdefault(component, []).append(row)
    for rows in themes_by_component.values():
        rows.sort(key=lambda row: int(row["theme_rank"]))

    out_rows: list[dict[str, object]] = []
    for component in range(1, 51):
        label = labels[component]
        comp_themes = themes_by_component.get(component, [])
        diagnostic = diagnostics.get(component, {})
        out_rows.append(
            {
                "component_1based": component,
                "status": "GO/Reactome/RNAcentral-supported" if comp_themes else "Unresolved",
                "core_gene_count": label["core_gene_count"],
                "n_supported_themes": label["n_supported_themes"],
                "suggested_component_label": label["suggested_component_label"],
                "unresolved_fraction_of_core_genes": label["unresolved_fraction_of_core_genes"],
                "displayed_theme_labels": " | ".join(row["theme_label"] for row in comp_themes[:2]),
                "displayed_theme_sources": " | ".join(row["theme_source"] for row in comp_themes[:2]),
                "displayed_theme_q_component_bh": " | ".join(
                    row["seed_term_q_component_bh"] for row in comp_themes[:2]
                ),
                "displayed_theme_gene_counts": " | ".join(row["theme_gene_count"] for row in comp_themes[:2]),
                "unresolved_diagnostic_note": diagnostic.get("diagnostic_note", ""),
                "best_nominal_term_name": diagnostic.get("best_nominal_term_name", ""),
                "best_nominal_q_component_bh": diagnostic.get("best_nominal_q_component_bh", ""),
            }
        )
    card_path = OUTDIR / "component_card_display_table.tsv"
    write_tsv(card_path, out_rows)
    return card_path


def write_wrapper_metadata(gmts: list[tuple[str, Path]], summary_path: Path, card_path: Path) -> None:
    metadata = {
        "step": "step08_annotation_enrichment",
        "purpose": "GO/Reactome/RNAcentral enrichment for selected Step 06 fixed-point PR component cores.",
        "core": public_path(CORE),
        "background": public_path(BACKGROUND),
        "gene_set_dir": public_path(EXTERNAL),
        "outdir": public_path(OUTDIR),
        "assign_script": public_path(ASSIGN_SCRIPT),
        "default_max_term_size": DEFAULT_MAX_TERM_SIZE,
        "source_max_term_size": {"RNAcentral": RNACENTRAL_MAX_TERM_SIZE},
        "min_overlap": 2,
        "min_term_size": 5,
        "q_threshold": Q_THRESHOLD,
        "filter_q": FILTER_Q,
        "gmt_inputs": [
            {
                "source": source,
                "path": public_path(path),
                "size_bytes": path.stat().st_size,
                "sha256": file_sha256(path),
            }
            for source, path in gmts
        ],
        "core_sha256": file_sha256(CORE),
        "background_sha256": file_sha256(BACKGROUND),
        "summary_tsv": public_path(summary_path),
        "card_display_table_tsv": public_path(card_path),
        "note": (
            "This is an external annotation enrichment layer over selected core genes; "
            "it should not be treated as proof that semantic axes are biological pathways."
        ),
    }
    (OUTDIR / "step08_wrapper_metadata.json").write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n")


def main() -> None:
    gmts = gmt_specs()
    validate_inputs(gmts)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    run_assignment(gmts)
    summary_path = write_group_coverage_summary()
    card_path = write_card_display_table()
    write_wrapper_metadata(gmts, summary_path, card_path)

    run_metadata = json.loads((OUTDIR / "run_metadata.json").read_text())
    report = {
        "status": "ok",
        "outdir": str(OUTDIR),
        "n_components": run_metadata["n_components"],
        "n_core_gene_rows": run_metadata["n_core_gene_rows"],
        "n_unique_core_genes": run_metadata["n_unique_core_genes"],
        "n_gene_sets_input": run_metadata["n_gene_sets_input"],
        "n_gene_sets_tested_after_background_and_size_filter": run_metadata[
            "n_gene_sets_tested_after_background_and_size_filter"
        ],
        "n_unresolved_components": run_metadata["n_unresolved_components"],
        "summary_tsv": str(summary_path),
        "card_display_table_tsv": str(card_path),
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
