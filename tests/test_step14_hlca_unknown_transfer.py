from __future__ import annotations

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP14_RESULTS = ROOT / "results" / "step14_hlca_unknown_transfer"
EXPECTED_OUTPUTS = STEP14_RESULTS / "expected_outputs.json"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def line_count(path: Path) -> int:
    with path.open("rb") as handle:
        return sum(1 for _ in handle)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def summary_metric_map(path: Path) -> dict[str, float]:
    return {row["metric"]: float(row["value"]) for row in read_tsv(path)}


def test_step14_expected_files_match_manifest() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for collection in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[collection].items():
            path = ROOT / relative_path
            assert path.exists(), f"Missing {relative_path}"
            assert path.stat().st_size == facts["bytes"]
            assert sha256_file(path) == facts["sha256"]
            if "rows_including_header" in facts:
                assert line_count(path) == facts["rows_including_header"]


def test_step14_projection_and_transfer_invariants() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    invariants = expected["transfer_invariants"]
    run_summary = json.loads((STEP14_RESULTS / "run_summary.json").read_text())
    projection = run_summary["projection"]

    for key in [
        "n_query_cells",
        "n_features",
        "n_reference_cells",
        "n_reference_features",
        "n_reference_matched_genes",
        "n_hlca_matched_genes",
        "dropped_component_1based",
    ]:
        assert projection[key] == invariants[key]

    blob_summary = json.loads(
        (STEP14_RESULTS / "newP_corefiltered_blob_k50_u0p2_hlca_euclidean/newP_corefiltered_z49_newP_blob_summary.json").read_text()
    )
    scanvi_summary = json.loads(
        (STEP14_RESULTS / "scanvi_ann_level_2_k50_u0p2_hlca_euclidean/scanvi_ann_level_2_summary.json").read_text()
    )
    assert blob_summary["k"] == scanvi_summary["k"] == invariants["n_neighbors"]
    assert blob_summary["metric"] == scanvi_summary["metric"] == invariants["metric"]
    assert blob_summary["uncertainty_threshold"] == pytest.approx(invariants["uncertainty_threshold"])
    assert scanvi_summary["uncertainty_threshold"] == pytest.approx(invariants["uncertainty_threshold"])
    assert blob_summary["n_features"] == 49
    assert scanvi_summary["n_features"] == 30


def test_step14_comparison_counts_match_final_summary() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    invariants = expected["transfer_invariants"]
    metrics = summary_metric_map(
        STEP14_RESULTS
        / "comparison_newP_blob_vs_scanvi_annlevel2/annlevel2_unknown_x_scanvi_annlevel2_vs_newP_blob_transfer_summary.tsv"
    )
    for key in [
        "n_query_cells",
        "z_blob_confident_six",
        "z_blob_confident_six_fraction",
        "z_blob_confident_any_including_uncertain",
        "z_blob_confident_uncertain",
        "x_annlevel2_confident",
        "x_annlevel2_confident_fraction",
        "both_x_annlevel2_and_z_six_blob_confident",
        "z_six_blob_confident_x_annlevel2_not",
        "x_annlevel2_confident_z_six_blob_not",
        "neither_x_annlevel2_nor_z_six_blob_confident",
    ]:
        metric_key = "n_cells" if key == "n_query_cells" else key
        assert metrics[metric_key] == pytest.approx(invariants[key])

    category_rows = {
        row["six_blob_vs_x_category"]: int(row["n"])
        for row in read_tsv(
            STEP14_RESULTS
            / "comparison_newP_blob_vs_scanvi_annlevel2/six_blob_vs_scanvi_annlevel2_confidence_category_counts.tsv"
        )
    }
    assert category_rows["both_x_annlevel2_and_z_six_blob_confident"] == 9646
    assert category_rows["z_six_blob_confident_x_annlevel2_not"] == 18468
    assert category_rows["x_annlevel2_confident_z_six_blob_not"] == 9398
    assert category_rows["neither_x_annlevel2_nor_z_six_blob_confident"] == 15819


def test_step14_generated_large_outputs_are_ignored() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    assert expected["upload_policy"]["track_query_or_reference_caches"] is False
    assert expected["upload_policy"]["track_per_cell_assignments"] is False
    assert expected["upload_policy"]["track_joined_comparison_ledgers"] is False
    if (ROOT / ".git").exists():
        for relative_path in expected["gitignored_paths_to_verify"]:
            result = subprocess.run(["git", "check-ignore", "--quiet", relative_path], cwd=ROOT, check=False)
            assert result.returncode == 0, f"{relative_path} is not ignored by Git"


def test_step14_external_manifest_pins_full_hlca_asset_and_sha() -> None:
    manifest = json.loads((ROOT / "external_artifacts/step14_hlca_unknown_transfer.json").read_text())
    full = manifest["large_inputs"]["hlca_full_h5ad"]
    public = full["public_source"]

    assert full["expected_repo_location"] == "external_artifacts/hlca_full/hlca_lung_v1_0_full_2282447cells.h5ad"
    assert full["override_env_var"] == "HLCA_FULL_H5AD"
    assert public["cellxgene_collection_id"] == "6f6d381a-7701-4781-935c-db10d30de293"
    assert public["cellxgene_collection_version_id"] == "3e480820-4fd0-4722-84e3-4602f8c28a70"
    assert public["cellxgene_dataset_id"] == "9f222629-9e39-47d0-b83f-e08d610c7479"
    assert public["cellxgene_dataset_version_id"] == "5f863718-02a6-46cb-83e7-52be988b915b"
    assert (
        public["cellxgene_direct_h5ad_url"]
        == "https://datasets.cellxgene.cziscience.com/5f863718-02a6-46cb-83e7-52be988b915b.h5ad"
    )
    assert full["bytes"] == 21860171922
    assert full["matrix_shape"] == [2282447, 55329]
    assert full["sha256"] == "ab7348fb57e9cf15077c60d9a62b990b92edf9a7028fead2675b3bb21c864308"
    assert "Biowulf" in full["sha256_status"]
    assert full["matches_cellxgene_api_bytes"] is True
    assert "SHA256 checksum" in full["release_audit_status"]


def test_step14d_generates_figure7_sources_and_honors_manifest_overrides() -> None:
    script = (
        ROOT / "pipeline/step14_hlca_unknown_transfer/scripts/run_annlevel2_unknown_newp_local_transfer.py"
    ).read_text()
    readme = (ROOT / "pipeline/step14_hlca_unknown_transfer/README.md").read_text()
    figure_readme = (ROOT / "figure_plotting/README.md").read_text()

    for env_name in [
        "HLCA_FULL_H5AD",
        "HLCA_BANOVICH_CSR_NPZ",
        "STEP09_HLCA_REFERENCE_NPZ",
        "STEP12_FINAL_LABELS_TSV",
        "SCANVI_ANNLEVEL2_ASSIGNMENTS",
        "QUERY_METADATA_TSV",
        "STEP14_OUTDIR",
    ]:
        assert f'os.environ.get("{env_name}"' in script
        assert env_name in readme

    for generated_path in [
        "reference_labels_newP_corefiltered_consensus95_and_annlevel2.tsv",
        "annlevel2_unknown_x_scanvi_annlevel2_vs_newP_blob_transfer_joined.tsv.gz",
    ]:
        assert generated_path in script
        assert generated_path in readme
        assert generated_path in figure_readme

    assert "Step14d generates" in readme
    assert "Step14d-generated input" in figure_readme


def test_step14_figure7_bridge_derives_notebook_tables_from_synthetic_outputs(tmp_path: Path) -> None:
    joined = tmp_path / "joined.tsv"
    joined.write_text(
        "\n".join(
            [
                "six_blob_vs_x_category\tz_blob_transferred_label\tx_annlevel2_transferred_label",
                "z_six_blob_confident_x_annlevel2_not\tC2\tlow_confidence",
                "z_six_blob_confident_x_annlevel2_not\tC2\tlow_confidence",
                "z_six_blob_confident_x_annlevel2_not\tC1\tlow_confidence",
                "x_annlevel2_confident_z_six_blob_not\tlow_confidence\tAlveolar epithelium",
                "x_annlevel2_confident_z_six_blob_not\tlow_confidence\tAlveolar epithelium",
                "x_annlevel2_confident_z_six_blob_not\tlow_confidence\tMyeloid",
                "both_x_annlevel2_and_z_six_blob_confident\tC3\tMyeloid",
            ]
        )
        + "\n"
    )
    reference_labels = tmp_path / "reference_labels.tsv"
    reference_labels.write_text(
        "\n".join(
            [
                "cell_id\tnewp_leiden_final_label\tann_level_2",
                "a\tC2\tBlood vessels",
                "b\tC2\tBlood vessels",
                "c\tC2\tAlveolar epithelium",
                "d\tC1\tMyeloid",
            ]
        )
        + "\n"
    )
    segments = tmp_path / "segments.tsv"
    exact = tmp_path / "exact.tsv"
    l2_reference = tmp_path / "l2_reference.tsv"
    audit = tmp_path / "audit.json"

    result = subprocess.run(
        [
            sys.executable,
            "pipeline/step14_hlca_unknown_transfer/scripts/export_figure7_hlca_unknown_transfer_composition.py",
            "--joined-transfer-tsv",
            str(joined),
            "--reference-labels-tsv",
            str(reference_labels),
            "--segments-tsv",
            str(segments),
            "--exact-segments-tsv",
            str(exact),
            "--l2-reference-tsv",
            str(l2_reference),
            "--audit-json",
            str(audit),
            "--strict-existing",
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr

    segment_rows = read_tsv(segments)
    assert [(row["subset_key"], row["label"], int(row["count"])) for row in segment_rows] == [
        ("z_six_blob_confident_x_annlevel2_not", "L1", 1),
        ("z_six_blob_confident_x_annlevel2_not", "L2", 2),
        ("x_annlevel2_confident_z_six_blob_not", "Alveolar epithelium", 2),
        ("x_annlevel2_confident_z_six_blob_not", "Myeloid", 1),
    ]
    assert exact.read_text() == segments.read_text()

    reference_rows = read_tsv(l2_reference)
    assert [(row["ann_level_2"], float(row["count"]), int(row["total"])) for row in reference_rows] == [
        ("Blood vessels", 2.0, 3),
        ("Alveolar epithelium", 1.0, 3),
    ]
    audit_payload = json.loads(audit.read_text())
    assert audit_payload["does_not_read_step15"] is True
    assert audit_payload["reference_cluster"] == "C2"
    assert audit_payload["reference_cluster_display_label"] == "L2"


def test_step14_figure7_contract_is_documented_without_step15_source() -> None:
    step14_readme = (ROOT / "pipeline/step14_hlca_unknown_transfer/README.md").read_text()
    figure_readme = (ROOT / "figure_plotting/README.md").read_text()
    metadata = (ROOT / "figure_plotting/data/figure7_hlca_unknown_transfer_composition_metadata.json").read_text()
    bridge = (
        ROOT
        / "pipeline/step14_hlca_unknown_transfer/scripts/export_figure7_hlca_unknown_transfer_composition.py"
    ).read_text()
    plot_script = (
        ROOT / "pipeline/step14_hlca_unknown_transfer/scripts/plot_annlevel2_unknown_newp_transfer_composition.py"
    ).read_text()

    assert "export_figure7_hlca_unknown_transfer_composition.py" in step14_readme
    assert "figure7_hlca_unknown_transfer_composition.ipynb" in step14_readme
    assert "does not read Step15" in step14_readme
    assert "Step14-connected bridge" in figure_readme
    assert "does not read Step15 manuscript-support files" in metadata
    assert "results/step15_manuscript_figures/figure_support" not in bridge
    assert "results/step15_manuscript_figures/figure_support" not in plot_script


def test_step14_scripts_compile() -> None:
    scripts = sorted(str(path.relative_to(ROOT)) for path in (ROOT / "pipeline/step14_hlca_unknown_transfer/scripts").glob("*.py"))
    result = subprocess.run([sys.executable, "-m", "py_compile", *scripts], cwd=ROOT, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_step14_public_text_outputs_do_not_contain_stale_paths_or_artifacts() -> None:
    forbidden = [
        "/Users/",
        "/data/duan",
        "/data/GeneSPAR",
        "GeneSPARbiowulf",
        "redopipeline",
        "seed077",
        "BioBasis",
    ]
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    paths = set(expected["tracked_inputs"]) | set(expected["tracked_outputs"]) | {
        "external_artifacts/README.md",
        "results/step14_hlca_unknown_transfer/expected_outputs.json",
    }
    for relative_path in paths:
        path = ROOT / relative_path
        if path.suffix in {".json", ".tsv", ".txt", ".md", ".sh", ".py"}:
            text = path.read_text(errors="replace")
            assert not any(token in text for token in forbidden), path
