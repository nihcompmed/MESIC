from __future__ import annotations

import csv
import hashlib
import json
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
STEP09_RESULTS = ROOT / "results" / "step09_expression_projection"
EXPECTED_OUTPUTS = STEP09_RESULTS / "expected_outputs.json"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def line_count(path: Path) -> int:
    with path.open("rb") as handle:
        return sum(1 for _ in handle)


def test_step09_expected_files_match_tracked_inputs_and_outputs() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for collection in ["tracked_inputs", "tracked_outputs"]:
        for relative_path, facts in expected[collection].items():
            path = ROOT / relative_path
            assert path.exists(), f"Missing {relative_path}"
            assert path.stat().st_size == facts["bytes"]
            assert sha256_file(path) == facts["sha256"]
            if "rows_including_header" in facts:
                assert line_count(path) == facts["rows_including_header"]


def test_step09_projection_summaries_match_expected_invariants() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for dataset, facts in expected["datasets"].items():
        summary = json.loads((ROOT / facts["projection_summary_json"]).read_text())
        assert summary["step"] == "step09_expression_projection"
        for key, value in facts["summary_invariants"].items():
            assert summary[key] == value, f"{dataset} {key}"
        assert summary["generated_npz"]["tracked_by_git"] is False
        assert summary["generated_npz"]["arrays"]["Z_cell"]["shape"] == summary["z_shape"]
        assert summary["generated_npz"]["arrays"]["X_leiden"]["shape"] == summary["x_standardized_shape"]


def test_step09_match_tables_preserve_dataset_specific_gene_order() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for dataset, facts in expected["datasets"].items():
        rows = read_tsv(ROOT / facts["matched_genes_tsv"])
        assert len(rows) == facts["n_matched_genes"]
        assert sorted({row["match_order"] for row in rows}) == [facts["match_order"]]
        first_genes = [row["gene_symbol"] for row in rows[: len(facts["first_matched_genes"])]]
        assert first_genes == facts["first_matched_genes"], dataset


def test_step09_component_core_overlap_tables_identify_c25_zero_overlap() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    for dataset, facts in expected["datasets"].items():
        rows = read_tsv(ROOT / facts["component_core_overlap_tsv"])
        assert len(rows) == 50
        zero_codes = [row["component_code"] for row in rows if row["zero_matched_core_overlap"] == "True"]
        assert zero_codes == facts["zero_core_overlap_component_codes"], dataset
        c25 = next(row for row in rows if row["component_code"] == "C25")
        assert c25["matched_core_gene_count"] == "0"


def test_step09_generated_matrices_are_manifested_but_ignored() -> None:
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    assert expected["upload_policy"]["track_generated_z_npz"] is False
    for relative_path, facts in expected["generated_outputs_not_tracked"].items():
        assert facts["tracked_by_git"] is False
        assert facts["path"] == relative_path
        if (ROOT / ".git").exists():
            result = subprocess.run(
                ["git", "check-ignore", "--quiet", relative_path],
                cwd=ROOT,
                check=False,
            )
            assert result.returncode == 0, f"{relative_path} is not ignored by Git"


def test_step09_public_text_outputs_do_not_contain_local_paths_or_old_step_names() -> None:
    forbidden = [
        "/Users/",
        "/data/",
        "GeneSPARbiowulf",
        "redopipeline",
        "seed077",
        "step07_annotation",
    ]
    expected = json.loads(EXPECTED_OUTPUTS.read_text())
    paths = set(expected["tracked_inputs"]) | set(expected["tracked_outputs"]) | {
        "external_artifacts/README.md",
        "external_artifacts/step09_expression_projection.json",
        "results/step09_expression_projection/expected_outputs.json",
    }
    for relative_path in paths:
        path = ROOT / relative_path
        if path.suffix in {".json", ".tsv", ".txt", ".md", ".sh", ".py"}:
            text = path.read_text(errors="replace")
            assert not any(token in text for token in forbidden), path
