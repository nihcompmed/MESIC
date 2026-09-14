from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from pandas.testing import assert_frame_equal


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "figure_plotting" / "scripts" / "figure5_hlca_umap_inputs_from_step12.py"
UPSTREAM_SCRIPT = ROOT / "figure_plotting" / "scripts" / "figure5_hlca_umap_inputs_from_upstream.py"
README = ROOT / "figure_plotting" / "README.md"
ROOT_README = ROOT / "README.md"
METADATA = ROOT / "figure_plotting" / "data" / "figure5_hlca_umap_metadata.json"
POINTS = ROOT / "figure_plotting" / "data" / "figure5_hlca_umap_points.tsv.gz"
CATEGORY_COUNTS = ROOT / "figure_plotting" / "data" / "figure5_hlca_umap_category_counts.tsv"
PANEL_D_COUNTS = ROOT / "figure_plotting" / "data" / "figure5_hlca_umap_panel_d_counts.tsv"
COLOR_KEY = ROOT / "figure_plotting" / "data" / "figure5_hlca_ann_level_2_color_key.tsv"
STEP12_LABELS = (
    ROOT
    / "results"
    / "step12_hlca_leiden_consensus"
    / "consensus"
    / "final_labels"
    / "final_consensus_labels_threshold_0p95.tsv"
)
LOCAL_BIOWULF_SPECTRAL_NN30_LABELS = (
    ROOT.parent
    / "GeneSPARbiowulf"
    / "biowulf20260823_task009_banovich_newp_corefiltered_spectral_k6_pairwise_consensus"
    / "results"
    / "banovich_newP_corefiltered_spectral_k6_pairwise_consensus"
    / "final_labels"
    / "final_consensus_labels__spectral_nn30_k06_exact6__threshold_0p95.tsv"
)
LOCAL_BIOWULF_UMAP_NPZ = (
    ROOT.parent
    / "GeneSPARbiowulf"
    / "biowulf20260822_task005_banovich_newp_corefiltered_nn40_leiden_consensus"
    / "results"
    / "banovich_newP_corefiltered_nn40_r0p275_leiden_consensus"
    / "umap"
    / "newP_corefiltered_z49_umap_nn40_min0p1_seed2023_consensus95.npz"
)
LOCAL_BIOWULF_ANNOTATION_NPZ = (
    ROOT.parent
    / "GeneSPARbiowulf"
    / "biowulf20260814_task008_banovich_z49_final_analysis_ready_dataset"
    / "results"
    / "banovich_hlca_z49_leiden_consensus95_analysis_ready"
    / "banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz"
)


def normalize(text: str) -> str:
    return " ".join(text.split())


def assert_contains(path: Path, snippets: list[str]) -> None:
    text = path.read_text(errors="replace")
    normalized_text = normalize(text)
    for snippet in snippets:
        assert normalize(snippet) in normalized_text, f"Missing {snippet!r} in {path.relative_to(ROOT)}"


def skip_if_missing(paths: list[Path], reason: str) -> None:
    missing = []
    for path in paths:
        if path.exists():
            continue
        try:
            missing.append(str(path.relative_to(ROOT)))
        except ValueError:
            missing.append(str(path))
    if missing:
        pytest.skip("%s: %s" % (reason, ", ".join(missing)))


def test_figure5_step12_bridge_contract_is_documented() -> None:
    assert_contains(
        SCRIPT,
        [
            "executable bridge between Step12 and",
            "mapped as `C1 -> L1` through",
            "validates the prepared Figure 5 `spectral_label` column",
            "but it does not regenerate the 1,000-run spectral sweep",
            "The current Figure 5 points table does not contain a stable cell identifier",
            "Panel A and the Leiden axis of panel D are Step12-derived",
        ],
    )
    assert_contains(
        UPSTREAM_SCRIPT,
        [
            "Build Figure 5 plotting tables directly from upstream generated outputs",
            "it does not read the prepared",
            "Step12h UMAP coordinates computed from the Step09 HLCA `X_leiden` matrix",
            "Step09-prepared HLCA annotation metadata for `ann_level_2`",
        ],
    )
    assert_contains(
        README,
        [
            "Lightweight Step12 validation bridge",
            "maps Step12 `leiden_final_label` values `C1` through `C6` to Figure 5 labels `L1` through `L6`",
            "Optional spectral-provenance input",
            "Full upstream regeneration bridge",
            "figure5_hlca_umap_inputs_from_upstream.py",
            "the bridge requires the Step12 `cell_index` column to be exactly `0..n-1`",
            "Panel D crosses Step12 Leiden labels with Step09-prepared HLCA level-2 labels",
        ],
    )
    assert_contains(
        ROOT_README,
        [
            "python figure_plotting/scripts/figure5_hlca_umap_inputs_from_step12.py",
            "figure_plotting/notebooks/figure5_hlca_umap_consensus_spectral_annlevel2_heatmap.ipynb",
        ],
    )
    metadata = json.loads(METADATA.read_text())
    assert metadata["step12_bridge_script"] == "figure_plotting/scripts/figure5_hlca_umap_inputs_from_step12.py"
    assert metadata["step12_input"].endswith("final_consensus_labels_threshold_0p95.tsv")
    assert metadata["label_mapping"]["C1"] == "L1"
    assert metadata["label_mapping"]["C6"] == "L6"
    assert metadata["spectral_provenance_bridge"]["figure5_column"] == "spectral_label"
    assert metadata["row_alignment_contract"].endswith("0..n-1.")


def test_figure5_step12_bridge_compiles() -> None:
    result = subprocess.run(
        [sys.executable, "-m", "py_compile", str(SCRIPT), str(UPSTREAM_SCRIPT)],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr


def test_figure5_step12_bridge_validates_and_rebuilds_notebook_tables(tmp_path: Path) -> None:
    skip_if_missing(
        [STEP12_LABELS, POINTS, CATEGORY_COUNTS, PANEL_D_COUNTS, COLOR_KEY],
        "Step12 row-level labels or Figure 5 plotting inputs are absent",
    )
    points_out = tmp_path / "figure5_hlca_umap_points_from_step12.tsv.gz"
    category_counts_out = tmp_path / "figure5_hlca_umap_category_counts_from_step12.tsv"
    panel_d_counts_out = tmp_path / "figure5_hlca_umap_panel_d_counts_from_step12.tsv"
    audit_out = tmp_path / "figure5_hlca_umap_step12_link_audit.json"

    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--audit-out",
            str(audit_out),
            "--points-out",
            str(points_out),
            "--category-counts-out",
            str(category_counts_out),
            "--panel-d-counts-out",
            str(panel_d_counts_out),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout

    assert_frame_equal(pd.read_csv(points_out, sep="\t"), pd.read_csv(POINTS, sep="\t"), check_dtype=False)
    assert_frame_equal(
        pd.read_csv(category_counts_out, sep="\t"),
        pd.read_csv(CATEGORY_COUNTS, sep="\t"),
        check_dtype=False,
    )
    assert_frame_equal(
        pd.read_csv(panel_d_counts_out, sep="\t"),
        pd.read_csv(PANEL_D_COUNTS, sep="\t"),
        check_dtype=False,
    )

    audit = json.loads(audit_out.read_text())
    assert audit["does_not_read_step15"] is True
    assert audit["n_cells"] == 121894
    assert audit["existing_points_leiden_mismatches"] == 0
    assert audit["spectral_provenance"]["status"] in {"not_checked", "validated"}
    assert audit["step12_label_counts_after_mapping"] == {
        "L1": 39728,
        "L2": 26839,
        "L3": 23677,
        "L4": 17730,
        "L5": 6794,
        "L6": 3160,
        "uncertain": 3966,
    }
    assert audit["panel_d_omitted_ann_level_2_counts"] == {
        "Hematopoietic stem cells": {"L1": 0, "L2": 0, "L3": 2, "L4": 11, "L5": 0, "L6": 0, "uncertain": 0},
        "Submucosal Gland": {"L1": 0, "L2": 0, "L3": 3, "L4": 0, "L5": 0, "L6": 0, "uncertain": 0},
    }


def test_figure5_bridge_validates_local_biowulf_spectral_labels_when_available(tmp_path: Path) -> None:
    skip_if_missing(
        [STEP12_LABELS, POINTS, CATEGORY_COUNTS, PANEL_D_COUNTS, COLOR_KEY],
        "Step12 row-level labels or Figure 5 plotting inputs are absent",
    )
    if not LOCAL_BIOWULF_SPECTRAL_NN30_LABELS.exists():
        pytest.skip("local historical Biowulf Task009 spectral nn30 final-label file is absent")

    audit_out = tmp_path / "figure5_hlca_umap_step12_spectral_link_audit.json"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--audit-out",
            str(audit_out),
            "--spectral-nn30-final-labels",
            str(LOCAL_BIOWULF_SPECTRAL_NN30_LABELS),
            "--require-spectral-provenance",
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout

    audit = json.loads(audit_out.read_text())
    spectral = audit["spectral_provenance"]
    assert spectral["status"] == "validated"
    assert spectral["existing_points_spectral_mismatches"] == 0
    assert spectral["setting_ids"] == ["spectral_nn30_k06_exact6"]
    assert spectral["raw_spectral_to_step12_label_mapping"] == {
        "C1": "C1",
        "C2": "C2",
        "C3": "C3",
        "C4": "C4",
        "C5": "C6",
        "C6": "C5",
    }
    assert spectral["raw_spectral_label_counts"] == {
        "C1": 36081,
        "C2": 30325,
        "C3": 23402,
        "C4": 17974,
        "C5": 7301,
        "C6": 6784,
        "uncertain": 27,
    }


def test_figure5_upstream_bridge_rebuilds_current_tables_from_local_historical_sources(tmp_path: Path) -> None:
    skip_if_missing(
        [
            STEP12_LABELS,
            LOCAL_BIOWULF_UMAP_NPZ,
            LOCAL_BIOWULF_ANNOTATION_NPZ,
            LOCAL_BIOWULF_SPECTRAL_NN30_LABELS,
            COLOR_KEY,
        ],
        "Local historical source artifacts needed for strict Figure 5 upstream bridge test are absent",
    )

    points_out = tmp_path / "figure5_hlca_umap_points_from_upstream.tsv.gz"
    category_counts_out = tmp_path / "figure5_hlca_umap_category_counts_from_upstream.tsv"
    panel_d_counts_out = tmp_path / "figure5_hlca_umap_panel_d_counts_from_upstream.tsv"
    audit_out = tmp_path / "figure5_hlca_umap_upstream_source_audit.json"
    result = subprocess.run(
        [
            sys.executable,
            str(UPSTREAM_SCRIPT),
            "--umap-source",
            str(LOCAL_BIOWULF_UMAP_NPZ),
            "--annotation-source-npz",
            str(LOCAL_BIOWULF_ANNOTATION_NPZ),
            "--spectral-nn30-final-labels",
            str(LOCAL_BIOWULF_SPECTRAL_NN30_LABELS),
            "--points-out",
            str(points_out),
            "--category-counts-out",
            str(category_counts_out),
            "--panel-d-counts-out",
            str(panel_d_counts_out),
            "--audit-out",
            str(audit_out),
            "--strict-existing",
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout
    assert_frame_equal(pd.read_csv(points_out, sep="\t"), pd.read_csv(POINTS, sep="\t"), check_dtype=False)
    assert_frame_equal(pd.read_csv(category_counts_out, sep="\t"), pd.read_csv(CATEGORY_COUNTS, sep="\t"), check_dtype=False)
    assert_frame_equal(pd.read_csv(panel_d_counts_out, sep="\t"), pd.read_csv(PANEL_D_COUNTS, sep="\t"), check_dtype=False)

    audit = json.loads(audit_out.read_text())
    assert audit["does_not_read_prepared_points_table"] is True
    assert audit["n_cells"] == 121894
    assert audit["spectral_provenance"]["raw_spectral_to_step12_label_mapping"]["C5"] == "C6"
