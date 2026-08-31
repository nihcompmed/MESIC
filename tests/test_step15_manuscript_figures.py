from __future__ import annotations

import csv
import gzip
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP15_RESULTS = ROOT / "results" / "step15_manuscript_figures"
EXPECTED_OUTPUTS = STEP15_RESULTS / "expected_outputs.json"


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


def test_step15_expected_files_match_manifest() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for collection in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[collection].items():
            path = ROOT / relative_path
            assert path.exists(), f"Missing {relative_path}"
            assert path.stat().st_size == facts["bytes"]
            assert sha256_file(path) == facts["sha256"]
            if "rows_including_header" in facts:
                assert line_count(path) == facts["rows_including_header"]


def test_step15_inventory_matches_current_manuscript_figure_set() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    invariants = expected["figure_inventory_invariants"]
    rows = read_tsv(STEP15_RESULTS / "manuscript_figure_inventory.tsv")
    assert len(rows) == invariants["n_inventory_rows"]
    assert sum(row["current_tex_reference"] == "yes" for row in rows) == invariants["n_current_tex_referenced_rows"]
    assert sum(row["current_tex_reference"] == "no" for row in rows) == invariants["n_not_currently_referenced_rows"]

    current_figures = {row["figure_file"] for row in rows if row["current_tex_reference"] == "yes"}
    assert "figures/workflow260825.pdf" in current_figures
    assert "figures/fig_hlca_enet_multinomial_beta2_contribution_panelB_shortnames_notitle.png" in current_figures
    assert "figures/fig_hlca_annlevel2_unknown_newp_transfer_composition_notitle.png" in current_figures
    assert "figures/fig_supp_cardio_top1_outlier_component_profiles.png" in current_figures


def test_step15_hlca_joined_umap_support_table_has_expected_schema() -> None:
    support = STEP15_RESULTS / "figure_support/leiden_spectral_consensus_joined_labels_umap.tsv.gz"
    with gzip.open(support, "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        n_rows = sum(1 for _ in handle)
    required = {
        "cell_index",
        "cell_id",
        "newP_corefiltered_z49_umap_1",
        "newP_corefiltered_z49_umap_2",
        "ann_level_2",
        "leiden_final_label",
        "spectral_nn30_label_aligned_to_leiden",
    }
    assert required.issubset(set(header))
    assert n_rows == 121894


def test_step15_generated_figures_are_ignored() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    assert expected["upload_policy"]["track_rendered_figures"] is False
    if (ROOT / ".git").exists():
        for relative_path in expected["gitignored_paths_to_verify"]:
            result = subprocess.run(["git", "check-ignore", "--quiet", relative_path], cwd=ROOT, check=False)
            assert result.returncode == 0, f"{relative_path} is not ignored by Git"


def test_step15_python_scripts_compile_and_js_parses() -> None:
    py_scripts = sorted(str(path.relative_to(ROOT)) for path in (ROOT / "pipeline/step15_manuscript_figures/scripts").rglob("*.py"))
    py_result = subprocess.run([sys.executable, "-m", "py_compile", *py_scripts], cwd=ROOT, capture_output=True, text=True)
    assert py_result.returncode == 0, py_result.stderr

    js_script = "pipeline/step15_manuscript_figures/scripts/step04_rosspca_sweep_plot_k50_lambda_sweep.js"
    node = shutil.which("node")
    if node is None:
        pytest.skip("node is not available on PATH for JavaScript syntax check")
    js_result = subprocess.run([node, "--check", js_script], cwd=ROOT, capture_output=True, text=True)
    assert js_result.returncode == 0, js_result.stderr


def test_step15_public_text_outputs_do_not_contain_stale_paths_or_artifacts() -> None:
    forbidden = [
        "/Users/",
        "/data/",
        "GeneSPARbiowulf",
        "redopipeline",
        "seed077",
        "BioBasis",
        "overleaf_genespar_manuscript",
    ]
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    paths = set(expected["tracked_inputs"]) | set(expected["tracked_outputs"]) | {
        "results/step15_manuscript_figures/expected_outputs.json"
    }
    for relative_path in paths:
        path = ROOT / relative_path
        if path.suffix in {".json", ".tsv", ".txt", ".md", ".sh", ".py", ".js"}:
            text = path.read_text(errors="replace")
            assert not any(token in text for token in forbidden), path
