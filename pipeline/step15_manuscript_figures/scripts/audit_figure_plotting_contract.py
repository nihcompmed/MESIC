#!/usr/bin/env python3
"""Audit the Step15 manuscript-figure plotting contract.

Step15 is a rendering and provenance layer. It does not fit models, cluster
cells, transfer labels, or create new scientific outputs. The scientific inputs
are produced by Steps 00-14; the reader-facing notebooks in ``figure_plotting``
draw figures from compact plotting tables.

This audit records, for each main-text figure, the plotting notebook, the
prepared plotting inputs, the bridge back to a numbered upstream step, and the
remaining limits of that bridge. Figure 5 has both a lightweight validation
bridge for the checked-in compact plotting inputs and a full source bridge that
rebuilds those inputs from Step12 Leiden labels, Step12h UMAP coordinates,
Step12 auxiliary spectral consensus labels, and Step09-prepared HLCA
annotations.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
from typing import Any


def find_repo_root() -> Path:
    """Find the MESIC repository root from the current working directory."""
    start = Path.cwd().resolve()
    for candidate in [start, *start.parents]:
        if (candidate / "pipeline").is_dir() and (candidate / "figure_plotting").is_dir():
            return candidate
    here = Path(__file__).resolve()
    for candidate in here.parents:
        if (candidate / "pipeline").is_dir() and (candidate / "figure_plotting").is_dir():
            return candidate
    raise RuntimeError("Could not find repository root. Run this script from the repository.")


ROOT = find_repo_root()
DEFAULT_OUTDIR = ROOT / "results" / "step15_manuscript_figures"

CONTRACTS: list[dict[str, Any]] = [
    {
        "figure": "Figure 1",
        "status": "manual_static_asset",
        "upstream_step": "manual",
        "notebook": None,
        "bridge_scripts": [],
        "metadata_json": None,
        "plotting_inputs": [],
        "source_inputs": ["results/step15_manuscript_figures/workflow260825_editable_source.pptx"],
        "source_inputs_required": True,
        "outputs": [
            "figure/Figure_1.png",
            "figure/Figure_1.tif",
            "figure/Figure_1.pdf",
            "figure/Figure_1.jpg",
        ],
        "fully_regenerated_from_steps_00_14": False,
        "panel_provenance": {"all": "Manual workflow schematic, not a computational pipeline output."},
        "caveat": "Static schematic; Step15 records the source asset but does not regenerate it from code.",
    },
    {
        "figure": "Figure 2",
        "status": "direct_step_bridge",
        "upstream_step": "Step07",
        "notebook": "figure_plotting/notebooks/figure2_gene_type_confusion_matrices.ipynb",
        "bridge_scripts": ["pipeline/step07_gene_class_prediction/scripts/export_figure2_gene_type_confusion_matrices.py"],
        "metadata_json": "figure_plotting/data/figure2_gene_type_confusion_matrices_metadata.json",
        "plotting_inputs": ["figure_plotting/data/figure2_gene_type_confusion_matrices_row_percent.tsv"],
        "source_inputs": [
            "results/step07_gene_class_prediction/predictions.tsv.gz",
            "results/step07_gene_class_prediction/metadata.json",
            "results/step07_gene_class_prediction/label_counts.tsv",
        ],
        "outputs": [
            "figure/Figure_2.png",
            "figure/Figure_2.tif",
            "figure/Figure_2.pdf",
            "figure/Figure_2.jpg",
            "figure/figure2_gene_type_xgb_confusion_matrices.png",
            "figure/figure2_gene_type_xgb_confusion_matrices.tif",
            "figure/figure2_gene_type_xgb_confusion_matrices.pdf",
            "figure/figure2_gene_type_xgb_confusion_matrices.jpg",
        ],
        "fully_regenerated_from_steps_00_14": True,
        "panel_provenance": {
            "A": "Step07 XGBoost held-out predictions for PubMedBERT M.",
            "B": "Step07 XGBoost held-out predictions for MESIC P.",
        },
        "caveat": "",
    },
    {
        "figure": "Figure 3",
        "status": "direct_step_bridge",
        "upstream_step": "Step08",
        "notebook": "figure_plotting/notebooks/figure3_component_annotation_cards_9x5.ipynb",
        "bridge_scripts": [
            "pipeline/step08_annotation_enrichment/scripts/export_figure3_component_cards_9x5_plotting_table.py"
        ],
        "metadata_json": "figure_plotting/data/figure3_component_annotation_cards_9x5_metadata.json",
        "plotting_inputs": ["figure_plotting/data/figure3_component_annotation_cards_9x5.tsv"],
        "source_inputs": ["results/step08_annotation_enrichment/component_card_display_table.tsv"],
        "outputs": [
            "figure/Figure_3.png",
            "figure/Figure_3.tif",
            "figure/Figure_3.pdf",
            "figure/Figure_3.jpg",
            "figure/fig_go_reactome_rnacentral_newP_resolved_component_cards_9x5.png",
            "figure/fig_go_reactome_rnacentral_newP_resolved_component_cards_9x5.tif",
            "figure/fig_go_reactome_rnacentral_newP_resolved_component_cards_9x5.pdf",
            "figure/fig_go_reactome_rnacentral_newP_resolved_component_cards_9x5.jpg",
        ],
        "fully_regenerated_from_steps_00_14": True,
        "panel_provenance": {"all": "Step08 component-card display table rendered as publication layout."},
        "caveat": "",
    },
    {
        "figure": "Figure 4",
        "status": "direct_step_bridge",
        "upstream_step": "Step10",
        "notebook": "figure_plotting/notebooks/figure4_hcm_outliers_hcm_subset_components.ipynb",
        "bridge_scripts": ["figure_plotting/scripts/figure4_hcm_outliers_hcm_subset_components_from_step10.py"],
        "metadata_json": "figure_plotting/data/figure4_hcm_outliers_hcm_subset_components_metadata.json",
        "plotting_inputs": ["figure_plotting/data/figure4_hcm_outliers_hcm_subset_components.tsv"],
        "source_inputs": [
            "results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_mahalanobis_ranked.tsv",
            "results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_selected_final_coefficients.tsv",
            "results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_selected_model_summary.tsv",
        ],
        "outputs": [
            "figure/Figure_4.png",
            "figure/Figure_4.tif",
            "figure/Figure_4.pdf",
            "figure/Figure_4.jpg",
            "figure/fig_hcm_outliers_hcm_subset_components.png",
            "figure/fig_hcm_outliers_hcm_subset_components.tif",
            "figure/fig_hcm_outliers_hcm_subset_components.pdf",
            "figure/fig_hcm_outliers_hcm_subset_components.jpg",
        ],
        "fully_regenerated_from_steps_00_14": True,
        "panel_provenance": {
            "A": "Step10 all-cell Mahalanobis ranking and disease labels.",
            "B": "Step10 selected elastic-net coefficient table.",
        },
        "caveat": "",
    },
    {
        "figure": "Figure 5",
        "status": "direct_step_bridge",
        "upstream_step": "Step09 plus Step12 Leiden, UMAP, and auxiliary spectral consensus",
        "notebook": "figure_plotting/notebooks/figure5_hlca_umap_consensus_spectral_annlevel2_heatmap.ipynb",
        "bridge_scripts": [
            "figure_plotting/scripts/figure5_hlca_umap_inputs_from_step12.py",
            "figure_plotting/scripts/figure5_hlca_umap_inputs_from_upstream.py",
            "pipeline/step12_hlca_leiden_consensus/scripts/compute_hlca_umap_from_step09.py",
        ],
        "metadata_json": "figure_plotting/data/figure5_hlca_umap_metadata.json",
        "plotting_inputs": [
            "figure_plotting/data/figure5_hlca_umap_points.tsv.gz",
            "figure_plotting/data/figure5_hlca_umap_category_counts.tsv",
            "figure_plotting/data/figure5_hlca_umap_panel_d_counts.tsv",
            "figure_plotting/data/figure5_hlca_ann_level_2_color_key.tsv",
        ],
        "source_inputs": [
            "results/step12_hlca_leiden_consensus/consensus/final_labels/final_consensus_labels_threshold_0p95.tsv",
            (
                "results/step12_hlca_leiden_consensus/umap/"
                "newP_corefiltered_z49_umap_nn40_min0p1_seed2023_consensus95.npz"
            ),
            (
                "results/step12_hlca_spectral_consensus/consensus/final_labels/"
                "final_consensus_labels__spectral_nn30_k06_exact6__threshold_0p95.tsv"
            ),
            (
                "external_artifacts/hlca_banovich_kropski/"
                "banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz"
            ),
        ],
        "outputs": [
            "figure/Figure_5.png",
            "figure/Figure_5.tif",
            "figure/Figure_5.pdf",
            "figure/Figure_5.jpg",
            "figure/fig_hlca_newp_z_umap_consensus_spectral_annlevel2_heatmap_four_panel_2x2_experiment.png",
            "figure/fig_hlca_newp_z_umap_consensus_spectral_annlevel2_heatmap_four_panel_2x2_experiment.tif",
            "figure/fig_hlca_newp_z_umap_consensus_spectral_annlevel2_heatmap_four_panel_2x2_experiment.pdf",
            "figure/fig_hlca_newp_z_umap_consensus_spectral_annlevel2_heatmap_four_panel_2x2_experiment.jpg",
        ],
        "fully_regenerated_from_steps_00_14": True,
        "panel_provenance": {
            "A": "Step12 Leiden labels on Step12h UMAP coordinates.",
            "B": (
                "Step12 auxiliary spectral nn=30 threshold-0.95 consensus labels on Step12h UMAP coordinates."
            ),
            "C": "Step09-prepared HLCA ann_level_2 labels on Step12h UMAP coordinates.",
            "D": "Step12 Leiden labels crossed with Step09-prepared HLCA ann_level_2 labels.",
        },
        "caveat": (
            "Full regeneration requires the heavy Step12 auxiliary spectral branch and Step12h UMAP. UMAP "
            "coordinates and rendered image bytes are not byte-stable across package/runtime versions."
        ),
    },
    {
        "figure": "Figure 6",
        "status": "direct_step_bridge",
        "upstream_step": "Step13",
        "notebook": "figure_plotting/notebooks/figure6_hlca_enet_component_weights_3x2.ipynb",
        "bridge_scripts": [
            "pipeline/step13_hlca_multiclass_enet/scripts/export_figure6_hlca_enet_weights.py",
            "figure_plotting/scripts/figure6_hlca_enet_weights_from_step13.py",
        ],
        "metadata_json": "figure_plotting/data/figure6_hlca_enet_top_component_weights_metadata.json",
        "plotting_inputs": ["figure_plotting/data/figure6_hlca_enet_top_component_weights.tsv"],
        "source_inputs": [
            "results/step13_hlca_multiclass_enet/multiclass_enet_within_0p5pp_sparse_component_coefficients_long.tsv"
        ],
        "outputs": [
            "figure/Figure_6.png",
            "figure/Figure_6.tif",
            "figure/Figure_6.pdf",
            "figure/Figure_6.jpg",
            "figure/fig_hlca_enet_multinomial_beta2_contribution_panelB_shortnames_notitle.png",
            "figure/fig_hlca_enet_multinomial_beta2_contribution_panelB_shortnames_notitle.tif",
            "figure/fig_hlca_enet_multinomial_beta2_contribution_panelB_shortnames_notitle.pdf",
            "figure/fig_hlca_enet_multinomial_beta2_contribution_panelB_shortnames_notitle.jpg",
        ],
        "fully_regenerated_from_steps_00_14": True,
        "panel_provenance": {"all": "Step13 within_0p5pp_sparse multinomial elastic-net coefficients."},
        "caveat": "The older Figure 6 notebook uses the same input table but is not the active 3x2 layout.",
    },
    {
        "figure": "Figure 7",
        "status": "direct_step_bridge",
        "upstream_step": "Step14",
        "notebook": "figure_plotting/notebooks/figure7_hlca_unknown_transfer_composition.ipynb",
        "bridge_scripts": [
            "pipeline/step14_hlca_unknown_transfer/scripts/export_figure7_hlca_unknown_transfer_composition.py"
        ],
        "metadata_json": "figure_plotting/data/figure7_hlca_unknown_transfer_composition_metadata.json",
        "plotting_inputs": [
            "figure_plotting/data/figure7_hlca_unknown_transfer_composition_segments.tsv",
            "figure_plotting/data/figure7_hlca_unknown_transfer_composition_exact_segments.tsv",
            "figure_plotting/data/figure7_hlca_unknown_transfer_l2_reference_composition.tsv",
        ],
        "source_inputs": [
            "results/step14_hlca_unknown_transfer/comparison_newP_blob_vs_scanvi_annlevel2/annlevel2_unknown_x_scanvi_annlevel2_vs_newP_blob_transfer_joined.tsv.gz",
            "results/step14_hlca_unknown_transfer/reference/reference_labels_newP_corefiltered_consensus95_and_annlevel2.tsv",
        ],
        "outputs": [
            "figure/Figure_7.png",
            "figure/Figure_7.tif",
            "figure/Figure_7.pdf",
            "figure/Figure_7.jpg",
            "figure/fig_hlca_annlevel2_unknown_newp_transfer_composition_notitle.png",
            "figure/fig_hlca_annlevel2_unknown_newp_transfer_composition_notitle.tif",
            "figure/fig_hlca_annlevel2_unknown_newp_transfer_composition_notitle.pdf",
            "figure/fig_hlca_annlevel2_unknown_newp_transfer_composition_notitle.jpg",
        ],
        "fully_regenerated_from_steps_00_14": True,
        "panel_provenance": {
            "A": "Step14 discordant-confidence transfer subsets.",
            "caption_note": "Step14/Step12-derived L2 reference composition for C2/L2.",
        },
        "caveat": (
            "Figure 7 refresh requires Step14d-generated row-level ledgers that are ignored by Git; "
            "run Step14d before using REFRESH_PLOTTING_DATA=1 REQUIRE_UPSTREAM_SOURCE_INPUTS=1."
        ),
    },
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    parser.add_argument(
        "--require-upstream-source-inputs",
        action="store_true",
        help="Fail when numbered-step source inputs listed for a bridge are absent.",
    )
    return parser.parse_args()


def repo_path(path_text: str | Path) -> Path:
    path = Path(path_text)
    return path if path.is_absolute() else ROOT / path


def display_path(path: Path) -> str:
    try:
        return path.resolve().relative_to(ROOT.resolve()).as_posix()
    except ValueError:
        return str(path)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def file_record(path_text: str, role: str, required: bool) -> dict[str, object]:
    path = repo_path(path_text)
    exists = path.exists() and path.stat().st_size > 0
    return {
        "path": display_path(path),
        "role": role,
        "required": required,
        "exists": exists,
        "size_bytes": int(path.stat().st_size) if exists else 0,
        "sha256": sha256_file(path) if exists and path.is_file() else "",
    }


def read_metadata(path_text: str | None) -> tuple[dict[str, Any] | None, dict[str, object] | None]:
    if path_text is None:
        return None, None
    record = file_record(path_text, "metadata_json", required=True)
    if not record["exists"]:
        return None, record
    with repo_path(path_text).open() as handle:
        return json.load(handle), record


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=fieldnames,
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def build_audit(require_upstream_source_inputs: bool) -> dict[str, object]:
    figure_reports = []
    input_rows: list[dict[str, object]] = []
    output_rows: list[dict[str, object]] = []
    missing_required: list[str] = []
    missing_upstream: list[str] = []

    for contract in CONTRACTS:
        note = contract["caveat"] or "none"
        metadata, metadata_record = read_metadata(contract["metadata_json"])
        notebook_record = (
            file_record(contract["notebook"], "notebook", required=True) if contract["notebook"] is not None else None
        )
        bridge_records = [
            file_record(path, "bridge_script", required=True) for path in contract.get("bridge_scripts", [])
        ]
        plotting_records = [
            file_record(path, "plotting_input", required=True) for path in contract.get("plotting_inputs", [])
        ]
        source_required = bool(contract.get("source_inputs_required", False)) or require_upstream_source_inputs
        source_records = [
            file_record(path, "upstream_source_input", required=source_required) for path in contract.get("source_inputs", [])
        ]
        optional_source_records = [
            file_record(path, "optional_upstream_source_input", required=False)
            for path in contract.get("optional_source_inputs", [])
        ]
        output_records = [
            file_record(path, "generated_output", required=False) for path in contract.get("outputs", [])
        ]

        required_records = [record for record in [metadata_record, notebook_record, *bridge_records, *plotting_records] if record]
        for record in required_records:
            if record["required"] and not record["exists"]:
                missing_required.append(str(record["path"]))
        for record in source_records:
            if not record["exists"]:
                missing_upstream.append(str(record["path"]))
                if record["required"]:
                    missing_required.append(str(record["path"]))

        for record in plotting_records:
            input_rows.append(
                {
                    "figure": contract["figure"],
                    "status": contract["status"],
                    "upstream_step": contract["upstream_step"],
                    **record,
                    "notes": note,
                }
            )
        for record in source_records:
            input_rows.append(
                {
                    "figure": contract["figure"],
                    "status": contract["status"],
                    "upstream_step": contract["upstream_step"],
                    **record,
                    "notes": note,
                }
            )
        for record in optional_source_records:
            input_rows.append(
                {
                    "figure": contract["figure"],
                    "status": contract["status"],
                    "upstream_step": contract["upstream_step"],
                    **record,
                    "notes": note,
                }
            )
        for record in output_records:
            output_rows.append(
                {
                    "figure": contract["figure"],
                    "output_file": record["path"],
                    "producer": contract["notebook"] or "manual_static_asset",
                    "exists": record["exists"],
                    "size_bytes": record["size_bytes"],
                    "sha256": record["sha256"],
                    "tracked_by_git_intent": "no",
                    "notes": note,
                }
            )

        figure_reports.append(
            {
                "figure": contract["figure"],
                "status": contract["status"],
                "upstream_step": contract["upstream_step"],
                "fully_regenerated_from_steps_00_14": contract["fully_regenerated_from_steps_00_14"],
                "notebook": notebook_record,
                "bridge_scripts": bridge_records,
                "metadata_json": metadata_record,
                "metadata_summary": {
                    "figure": metadata.get("figure") if metadata else None,
                    "sha256": metadata.get("sha256") if metadata else None,
                    "notes": metadata.get("notes") if metadata else None,
                }
                if metadata is not None
                else None,
                "plotting_inputs": plotting_records,
                "upstream_source_inputs": source_records,
                "optional_upstream_source_inputs": optional_source_records,
                "generated_outputs": output_records,
                "panel_provenance": contract["panel_provenance"],
                "caveat": contract["caveat"],
            }
        )

    direct = [report["figure"] for report in figure_reports if report["status"] == "direct_step_bridge"]
    partial = [report["figure"] for report in figure_reports if report["status"] == "partial_step_bridge"]
    manual = [report["figure"] for report in figure_reports if report["status"] == "manual_static_asset"]
    return {
        "step": "step15_manuscript_figures",
        "purpose": "Audit and run reader-facing manuscript figure plotting from figure_plotting.",
        "figure_plotting_root": "figure_plotting",
        "does_not_read_notused_step15": True,
        "prepared_plotting_inputs_are_required": True,
        "require_upstream_source_inputs": require_upstream_source_inputs,
        "summary": {
            "n_figures": len(figure_reports),
            "direct_step_bridge_figures": direct,
            "partial_step_bridge_figures": partial,
            "manual_static_figures": manual,
            "missing_required_count": len(missing_required),
            "missing_upstream_source_input_count": len(missing_upstream),
        },
        "residual_gaps": [
            "Figure 1 is a manual schematic, not a code-generated result.",
            (
                "Figure 5 full regeneration requires the heavy Step12 auxiliary spectral branch and Step12h "
                "UMAP; UMAP coordinates should not be compared byte-for-byte across package/runtime versions."
            ),
        ],
        "missing_required": missing_required,
        "missing_upstream_source_inputs": missing_upstream,
        "figures": figure_reports,
        "input_inventory_rows": input_rows,
        "output_inventory_rows": output_rows,
    }


def main() -> None:
    args = parse_args()
    outdir = repo_path(args.outdir)
    audit = build_audit(require_upstream_source_inputs=args.require_upstream_source_inputs)
    outdir.mkdir(parents=True, exist_ok=True)

    audit_json = outdir / "figure_plotting_contract_audit.json"
    input_tsv = outdir / "figure_plotting_input_inventory.tsv"
    figure_inventory_tsv = outdir / "manuscript_figure_inventory.tsv"

    json_payload = {key: value for key, value in audit.items() if not key.endswith("_rows")}
    audit_json.write_text(json.dumps(json_payload, indent=2) + "\n")
    write_tsv(
        input_tsv,
        audit["input_inventory_rows"],
        [
            "figure",
            "status",
            "upstream_step",
            "path",
            "role",
            "required",
            "exists",
            "size_bytes",
            "sha256",
            "notes",
        ],
    )
    write_tsv(
        figure_inventory_tsv,
        audit["output_inventory_rows"],
        [
            "figure",
            "output_file",
            "producer",
            "exists",
            "size_bytes",
            "sha256",
            "tracked_by_git_intent",
            "notes",
        ],
    )

    print("Step15 figure plotting contract audit complete")
    print(f"Audit JSON: {display_path(audit_json)}")
    print(f"Input inventory: {display_path(input_tsv)}")
    print(f"Figure inventory: {display_path(figure_inventory_tsv)}")
    print(f"Direct upstream bridges: {', '.join(audit['summary']['direct_step_bridge_figures'])}")
    print(f"Partial bridges: {', '.join(audit['summary']['partial_step_bridge_figures'])}")
    if audit["missing_upstream_source_inputs"]:
        print("Missing upstream source inputs in this checkout:")
        for path in audit["missing_upstream_source_inputs"]:
            print(f"  - {path}")

    if audit["missing_required"]:
        missing = "\n".join(f"  - {path}" for path in audit["missing_required"])
        raise SystemExit(f"Step15 contract audit failed; required files are missing:\n{missing}")


if __name__ == "__main__":
    main()
