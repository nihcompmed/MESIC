from __future__ import annotations

import subprocess
import sys
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP12G = ROOT / "pipeline" / "step12_hlca_leiden_consensus"
COMPUTE_SCRIPT = STEP12G / "scripts" / "compute_hlca_annlevel_agreement.py"
CHECK_SCRIPT = STEP12G / "scripts" / "check_step12g_hlca_annlevel_agreement.py"
README = STEP12G / "README_step12g_hlca_annlevel_agreement.md"
HISTORICAL_LABELS = ROOT / "data" / "frozen_inputs" / "hlca_newp_leiden_consensus95_cell_labels.tsv.gz"
HISTORICAL_ANNOTATIONS = ROOT / "data" / "frozen_inputs" / "hlca_banovich_kropski_annlevels_cell_ids.tsv.gz"


def normalize(text: str) -> str:
    return " ".join(text.split())


def assert_contains(path: Path, snippets: list[str]) -> None:
    text = path.read_text(errors="replace")
    normalized_text = normalize(text)
    for snippet in snippets:
        assert normalize(snippet) in normalized_text, f"Missing {snippet!r} in {path.relative_to(ROOT)}"


def test_step12g_source_contract_is_documented_without_data_defaults() -> None:
    assert_contains(
        README,
        [
            "Default reviewer-facing inputs",
            "final_consensus_labels_threshold_0p95.tsv",
            "banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz",
            "joins labels to annotations by `cell_index`",
            "reads only metadata arrays",
            "It does not read any legacy standalone annotation-agreement expected-output manifest",
        ],
    )
    assert_contains(
        COMPUTE_SCRIPT,
        [
            "Default reviewer-facing inputs",
            "The Step12 final-label table is joined to the annotation metadata by `cell_index`",
            "this script reads only `cell_ids` and `ann_level_1` through `ann_level_5`",
            "it does not load or use the CSR expression matrix arrays",
            "not the default reviewer-facing path",
        ],
    )
    source = COMPUTE_SCRIPT.read_text(errors="replace")
    checker = CHECK_SCRIPT.read_text(errors="replace")
    assert 'DEFAULT_LABELS_TSV = ROOT / "data"' not in source
    assert 'DEFAULT_ANNOTATIONS_TSV = ROOT / "data"' not in source
    assert ("EXPECTED" + "_OUTPUTS =") not in checker


def test_step12g_checker_source_tree_only_passes() -> None:
    result = subprocess.run(
        [sys.executable, str(CHECK_SCRIPT), "--source-tree-only"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout


def test_step12g_compute_supports_default_cell_index_join_from_npz_metadata(tmp_path: Path) -> None:
    labels_tsv = tmp_path / "final_consensus_labels_threshold_0p95.tsv"
    annotation_npz = tmp_path / "banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz"
    outdir = tmp_path / "step12g"

    labels = pd.DataFrame(
        {
            "cell_index": [0, 1, 2, 3, 4, 5],
            "leiden_final_label": ["C1", "C1", "C2", "uncertain", "C2", "C3"],
        }
    )
    labels.to_csv(labels_tsv, sep="\t", index=False)

    np.savez(
        annotation_npz,
        cell_ids=np.array([f"cell_{idx}" for idx in range(6)]),
        ann_level_1=np.array(["immune", "immune", "epi", "epi", "epi", "mes"]),
        ann_level_2=np.array(["mac", "mac", "at2", "at2", "at2", "fib"]),
        ann_level_3=np.array(["mac_a", "mac_a", "at2_a", "", "at2_a", "fib_a"]),
        ann_level_4=np.array(["", "", "at2_a1", "at2_a1", "at2_a1", ""]),
        ann_level_5=np.array(["", "", "", "", "", ""]),
    )

    result = subprocess.run(
        [
            sys.executable,
            str(COMPUTE_SCRIPT),
            "--labels-tsv",
            str(labels_tsv),
            "--annotation-source-npz",
            str(annotation_npz),
            "--outdir",
            str(outdir),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout

    metrics = pd.read_csv(
        outdir / "hlca_annotation_level_agreement_with_leiden_consensus95_confident_cells.tsv",
        sep="\t",
    )
    summary = json.loads((outdir / "run_summary.json").read_text())
    assert metrics.shape[0] == 5
    assert set(metrics["HLCA_annotation"]) == {f"ann_level_{level}" for level in range(1, 6)}
    assert set(metrics["n_cells_compared"]) == {5}
    assert set(metrics["coverage_percent"].round(6)) == {100.0, 40.0, 0.0}
    assert summary["counts"]["n_confident_cells"] == 5
    assert summary["counts"]["n_uncertain_cells"] == 1
    assert summary["parameters"]["label_join_key"] == "cell_index"
    assert summary["inputs"]["annotation_source"]["kind"] == "step09_prepared_hlca_csr_npz_metadata"


def test_step12g_historical_compact_tsv_mode_reproduces_current_metrics_when_inputs_exist(tmp_path: Path) -> None:
    missing = [p for p in [HISTORICAL_LABELS, HISTORICAL_ANNOTATIONS] if not p.exists()]
    if missing:
        pytest.skip("historical compact Step12g TSV inputs are absent")
    outdir = tmp_path / "historical_step12g"
    result = subprocess.run(
        [
            sys.executable,
            str(COMPUTE_SCRIPT),
            "--labels-tsv",
            str(HISTORICAL_LABELS),
            "--annotations-tsv",
            str(HISTORICAL_ANNOTATIONS),
            "--label-join-key",
            "cell_id",
            "--outdir",
            str(outdir),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr + result.stdout

    metrics = pd.read_csv(
        outdir / "hlca_annotation_level_agreement_with_leiden_consensus95_confident_cells.tsv",
        sep="\t",
    )
    ann2 = metrics.loc[metrics["HLCA_annotation"].eq("ann_level_2")].iloc[0]
    assert int(ann2["n_cells_compared"]) == 117928
    assert abs(float(ann2["ARI_same_cells_blank_as_category"]) - 0.7137019143766761) < 1e-12
    assert abs(float(ann2["AMI_same_cells_blank_as_category"]) - 0.7213521377141143) < 1e-12
    assert abs(float(ann2["V_measure_same_cells_blank_as_category"]) - 0.7213887468807577) < 1e-12
