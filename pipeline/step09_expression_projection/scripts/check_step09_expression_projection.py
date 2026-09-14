#!/usr/bin/env python3
"""Validate the Step09 expression-projection reproducibility contract.

By default this checker is meant to run after Step09 has generated its local
outputs. It verifies the upstream generated inputs from Steps05/06, the compact
Step09 audit files, and the expected dataset-specific projection invariants.

Use ``--source-tree-only`` before running the pipeline or in a fresh checkout:
that mode checks README/manifest/script hygiene and the documented contract
without requiring generated files under ``results/``. Use
``--check-generated`` to additionally validate local generated Z NPZ matrices.
Use ``--check-external-inputs`` to validate the large external expression input
schemas. Add ``--strict-external-sha`` only when checking byte-for-byte identity
with the historical prepared artifacts listed in
``external_artifacts/step09_expression_projection.json``.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
from typing import Any

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
EXTERNAL_MANIFEST = ROOT / "external_artifacts" / "step09_expression_projection.json"
CARDIO_PREP_SCRIPT = (
    ROOT / "pipeline" / "step09_expression_projection" / "scripts" / "prepare_cardiomyocyte_h5ad_from_scp1303.py"
)
HLCA_PREP_SCRIPT = (
    ROOT
    / "pipeline"
    / "step09_expression_projection"
    / "scripts"
    / "prepare_hlca_banovich_kropski_csr_from_hlca_core.py"
)
CARDIO_SAMPLE_CELL_IDS = (
    ROOT
    / "supplemental_data"
    / "step09_cardiomyocyte_sample"
    / "data"
    / "genept_cardiomyocyte_sample_heart_cell_ids_n15846.tsv"
)
CARDIO_SAMPLE_CELL_IDS_SHA256 = "7816ab4541f414bc543fcb48a4f41da9edc970021901f0af0440a58c906d1483"

STEP05_BASIS = ROOT / "results" / "step05_selected_basis" / "genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz"
STEP06_CORE_GENES = ROOT / "results" / "step06_component_core_genes" / "selected_component_core_genes_long.tsv"

DATASETS: dict[str, dict[str, Any]] = {
    "cardiomyocyte": {
        "projection_summary_json": ROOT
        / "results"
        / "step09_expression_projection"
        / "cardiomyocyte"
        / "cardiomyocyte_seed021_projection_summary.json",
        "matched_genes_tsv": ROOT
        / "results"
        / "step09_expression_projection"
        / "cardiomyocyte"
        / "cardiomyocyte_seed021_matched_genes.tsv",
        "component_core_overlap_tsv": ROOT
        / "results"
        / "step09_expression_projection"
        / "cardiomyocyte"
        / "cardiomyocyte_seed021_component_core_overlap.tsv",
        "n_matched_genes": 18558,
        "match_order": "p",
        "first_matched_genes": ["LINC00115", "SAMD11", "NOC2L", "KLHL17", "PLEKHN1"],
        "zero_core_overlap_component_codes": ["C25"],
        "summary_invariants": {
            "input_format": "h5ad",
            "match_order": "p",
            "p_dtype": "float64",
            "stats_dtype": "float64",
            "n_cells": 15846,
            "n_input_genes": 36601,
            "n_p_genes": 21788,
            "n_matched_genes": 18558,
            "source_n_components": 50,
            "n_zero_core_overlap_components": 1,
            "zero_core_overlap_component_codes": ["C25"],
            "drop_zero_core_overlap": False,
            "dropped_due_zero_core_overlap": 0,
            "retained_n_components": 50,
            "z_shape": [15846, 50],
            "x_standardized_shape": [15846, 50],
            "n_components_with_sd_lt_1e-6": 0,
        },
    },
    "hlca_banovich_kropski": {
        "projection_summary_json": ROOT
        / "results"
        / "step09_expression_projection"
        / "hlca_banovich_kropski"
        / "hlca_banovich_kropski_seed021_corefiltered_projection_summary.json",
        "matched_genes_tsv": ROOT
        / "results"
        / "step09_expression_projection"
        / "hlca_banovich_kropski"
        / "hlca_banovich_kropski_seed021_corefiltered_matched_genes.tsv",
        "component_core_overlap_tsv": ROOT
        / "results"
        / "step09_expression_projection"
        / "hlca_banovich_kropski"
        / "hlca_banovich_kropski_seed021_corefiltered_component_core_overlap.tsv",
        "n_matched_genes": 17522,
        "match_order": "x",
        "first_matched_genes": ["TSPAN6", "TNMD", "DPM1", "SCYL3", "FGR"],
        "zero_core_overlap_component_codes": ["C25"],
        "summary_invariants": {
            "input_format": "csr-npz",
            "match_order": "x",
            "p_dtype": "float32",
            "stats_dtype": "float32",
            "n_cells": 121894,
            "n_input_genes": 17522,
            "n_p_genes": 21788,
            "n_matched_genes": 17522,
            "source_n_components": 50,
            "n_zero_core_overlap_components": 1,
            "zero_core_overlap_component_codes": ["C25"],
            "drop_zero_core_overlap": True,
            "dropped_due_zero_core_overlap": 1,
            "dropped_component_codes": ["C25"],
            "dropped_component_1based": [25],
            "retained_n_components": 49,
            "z_shape": [121894, 49],
            "x_standardized_shape": [121894, 49],
            "n_components_with_sd_lt_1e-6": 0,
        },
    },
}

GENERATED_NPZ: dict[str, dict[str, Any]] = {
    "results/step09_expression_projection/cardiomyocyte/z_cell_k50_ls1_seed021.npz": {
        "bytes": 13313988,
        "sha256": "91a5b1b35b8fa8fbcaa8e8a6c9a326f3d5bab300179a3ee61038cb7caba49e90",
        "arrays": {
            "Z_cell": {"shape": [15846, 50], "dtype": "float32"},
            "X_leiden": {"shape": [15846, 50], "dtype": "float32"},
            "z_standardize_mean": {"shape": [50], "dtype": "float64"},
            "z_standardize_sd": {"shape": [50], "dtype": "float64"},
            "cell_ids": {"shape": [15846]},
            "matched_genes": {"shape": [18558]},
        },
    },
    "results/step09_expression_projection/hlca_banovich_kropski/banovich_newP_corefiltered_for_leiden_precompute.npz": {
        "bytes": 63430188,
        "sha256": "2521d69023c3dc66218e7b6094f0df8807ee4a63cf702b63cde8a73d69342b80",
        "arrays": {
            "Z_cell": {"shape": [121894, 49], "dtype": "float32"},
            "X_leiden": {"shape": [121894, 49], "dtype": "float32"},
            "z_standardize_mean": {"shape": [49], "dtype": "float32"},
            "z_standardize_sd": {"shape": [49], "dtype": "float32"},
            "cell_ids": {"shape": [121894]},
            "matched_genes": {"shape": [17522]},
        },
    },
}

PUBLIC_TEXT_PATHS = [
    "README.md",
    "external_artifacts/README.md",
    "external_artifacts/step09_expression_projection.json",
    "pipeline/step09_expression_projection/README.md",
    "pipeline/step09_expression_projection/run_cardiomyocyte_projection.sh",
    "pipeline/step09_expression_projection/run_hlca_banovich_kropski_projection.sh",
    "pipeline/step09_expression_projection/run_step09_expression_projection.sh",
    "pipeline/step09_expression_projection/scripts/prepare_cardiomyocyte_h5ad_from_scp1303.py",
    "pipeline/step09_expression_projection/scripts/prepare_hlca_banovich_kropski_csr_from_hlca_core.py",
    "pipeline/step09_expression_projection/scripts/project_expression_to_z.py",
    "supplemental_data/step09_cardiomyocyte_sample/README.md",
    "supplemental_data/step09_cardiomyocyte_sample/checksums.sha256",
]

FORBIDDEN_PUBLIC_TOKENS = [
    "/Users/",
    "GeneSPARbiowulf",
    "redopipeline",
    "seed077",
    "biowulf20260822",
]

REQUIRED_README_TOKENS = [
    "Z = X_matched P_matched",
    "CARDIOMYOCYTE_H5AD",
    "HLCA_BANOVICH_CSR_NPZ",
    "Current Upload Decision Point",
    "prepare_cardiomyocyte_h5ad_from_scp1303.py",
    "DCM_HCM_Expression_Matrix_genes_norm_V1.tsv",
    "genept_cardiomyocyte_sample_heart_cell_ids_n15846.tsv",
    "prepare_hlca_banovich_kropski_csr_from_hlca_core.py",
    "688185ad-11c2-4172-a53a-f4f1f4076860",
    "cardiomyocyte: 15,846 cells x 50 components",
    "HLCA Banovich/Kropski: 121,894 cells x 49 components",
]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def decode_array(values: Any) -> np.ndarray:
    arr = np.asarray(values)
    flat = arr.reshape(-1)
    decoded = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in flat]
    return np.asarray(decoded, dtype=str).reshape(arr.shape)


def line_count(path: Path) -> int:
    with path.open("rb") as handle:
        return sum(1 for _ in handle)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def require_file(path: Path, label: str) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit("Missing or empty %s: %s" % (label, path.relative_to(ROOT)))


def require_equal(observed: Any, expected: Any, label: str) -> None:
    if observed != expected:
        raise SystemExit("%s: observed %r, expected %r" % (label, observed, expected))


def check_step05_basis() -> None:
    require_file(STEP05_BASIS, "Step05 selected basis")
    with np.load(STEP05_BASIS, allow_pickle=True) as zf:
        for key in ["P", "genes"]:
            if key not in zf.files:
                raise SystemExit("Step05 selected basis missing array %r" % key)
        require_equal([int(v) for v in zf["P"].shape], [21788, 50], "Step05 P shape")
        require_equal(int(zf["genes"].shape[0]), 21788, "Step05 genes length")


def check_step06_core_genes() -> None:
    require_file(STEP06_CORE_GENES, "Step06 component-core TSV")
    rows = read_tsv(STEP06_CORE_GENES)
    require_equal(len(rows), 4412, "Step06 component-core row count")
    observed_components = sorted({int(row["component_0based"]) for row in rows})
    require_equal(observed_components, list(range(50)), "Step06 component coverage")


def check_summary(path: Path, invariants: dict[str, Any]) -> None:
    require_file(path, "Step09 projection summary")
    summary = json.loads(path.read_text())
    require_equal(summary["step"], "step09_expression_projection", "%s step" % path.relative_to(ROOT))
    for key, expected in invariants.items():
        require_equal(summary[key], expected, "%s %s" % (path.relative_to(ROOT), key))
    generated = summary["generated_npz"]
    require_equal(generated["tracked_by_git"], False, "%s generated tracked flag" % path.relative_to(ROOT))
    require_equal(generated["arrays"]["Z_cell"]["shape"], summary["z_shape"], "%s Z shape echo" % path.relative_to(ROOT))
    require_equal(
        generated["arrays"]["X_leiden"]["shape"],
        summary["x_standardized_shape"],
        "%s standardized shape echo" % path.relative_to(ROOT),
    )


def check_component_overlap(path: Path, expected_zero_codes: list[str]) -> None:
    require_file(path, "Step09 component-core overlap TSV")
    rows = read_tsv(path)
    require_equal(len(rows), 50, "%s component rows" % path.relative_to(ROOT))
    zero_codes = [row["component_code"] for row in rows if row["zero_matched_core_overlap"] == "True"]
    require_equal(zero_codes, expected_zero_codes, "%s zero-core-overlap components" % path.relative_to(ROOT))
    for row in rows:
        if row["component_code"] == "C25":
            require_equal(row["matched_core_gene_count"], "0", "%s C25 matched-core count" % path.relative_to(ROOT))


def check_match_table(path: Path, expected_rows: int, expected_order: str, first_genes: list[str]) -> None:
    require_file(path, "Step09 matched-gene TSV")
    rows = read_tsv(path)
    require_equal(len(rows), expected_rows, "%s matched rows" % path.relative_to(ROOT))
    observed_order = sorted(set(row["match_order"] for row in rows))
    require_equal(observed_order, [expected_order], "%s match order" % path.relative_to(ROOT))
    observed_first = [row["gene_symbol"] for row in rows[: len(first_genes)]]
    require_equal(observed_first, first_genes, "%s first matched genes" % path.relative_to(ROOT))


def check_generated_npz(relative_path: str, facts: dict[str, Any]) -> None:
    path = ROOT / relative_path
    require_file(path, "generated Step09 Z NPZ")
    require_equal(path.stat().st_size, facts["bytes"], "%s bytes" % relative_path)
    require_equal(sha256_file(path), facts["sha256"], "%s sha256" % relative_path)
    with np.load(path, allow_pickle=False) as zf:
        for array_name, array_facts in facts["arrays"].items():
            if array_name not in zf.files:
                raise SystemExit("%s missing array %s" % (relative_path, array_name))
            arr = zf[array_name]
            require_equal([int(v) for v in arr.shape], array_facts["shape"], "%s %s shape" % (relative_path, array_name))
            if "dtype" in array_facts:
                require_equal(str(arr.dtype), array_facts["dtype"], "%s %s dtype" % (relative_path, array_name))


def check_external_manifest(manifest: dict[str, Any]) -> None:
    require_equal(manifest["step"], "step09_expression_projection", "external manifest step")
    for key in ["cardiomyocyte_h5ad", "hlca_banovich_kropski_prepared_csr_npz"]:
        if key not in manifest["large_inputs"]:
            raise SystemExit("external manifest missing large input %r" % key)

    cardio = manifest["large_inputs"]["cardiomyocyte_h5ad"]
    require_equal(cardio["expected_repo_location"], "external_artifacts/cardiomyocyte/sample_heart_data.h5ad", "cardio path")
    require_equal(cardio["override_env_var"], "CARDIOMYOCYTE_H5AD", "cardio env var")
    require_equal(cardio["input_format"], "h5ad", "cardio input format")
    require_equal(cardio["matrix_shape"], [15846, 36601], "cardio matrix shape")
    public_source = cardio["public_source"]
    require_equal(
        public_source["preparation_script"],
        "pipeline/step09_expression_projection/scripts/prepare_cardiomyocyte_h5ad_from_scp1303.py",
        "cardio preparation script",
    )
    require_equal(
        public_source["supplemental_cell_id_file"],
        "supplemental_data/step09_cardiomyocyte_sample/data/genept_cardiomyocyte_sample_heart_cell_ids_n15846.tsv",
        "cardio Supplemental Data cell-id file",
    )
    require_equal(
        public_source["supplemental_cell_id_file_sha256"],
        CARDIO_SAMPLE_CELL_IDS_SHA256,
        "cardio Supplemental Data cell-id sha256",
    )
    source_filenames = [row["filename"] for row in public_source["source_files_required_for_preparation"]]
    require_equal(
        source_filenames,
        [
            "DCM_HCM_Expression_Matrix_V1.mtx",
            "DCM_HCM_Expression_Matrix_barcodes_norm_V1.tsv",
            "DCM_HCM_Expression_Matrix_genes_norm_V1.tsv",
            "DCM_HCM_MetaData_V1.txt",
            "DCM_HCM_UMAP_V1.txt",
        ],
        "cardio SCP1303 source files",
    )
    if "DCM_HCM_Expression_Matrix_raw_counts_V1.mtx" not in public_source["files_explicitly_not_used"]:
        raise SystemExit("cardio manifest must explicitly state that the SCP1303 raw-count MTX is not used")
    if "release repository now contains a preparation script" not in public_source["current_repository_status"]:
        raise SystemExit("cardio manifest still describes the preparation script as missing")

    hlca = manifest["large_inputs"]["hlca_banovich_kropski_prepared_csr_npz"]
    require_equal(
        hlca["expected_repo_location"],
        "external_artifacts/hlca_banovich_kropski/banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz",
        "HLCA path",
    )
    require_equal(hlca["override_env_var"], "HLCA_BANOVICH_CSR_NPZ", "HLCA env var")
    require_equal(hlca["input_format"], "csr-npz", "HLCA input format")
    require_equal(hlca["matrix_shape"], [121894, 17522], "HLCA matrix shape")
    require_equal(hlca["nnz"], 171578690, "HLCA nnz")
    hlca_public = hlca["public_source"]
    require_equal(
        hlca_public["preparation_script"],
        "pipeline/step09_expression_projection/scripts/prepare_hlca_banovich_kropski_csr_from_hlca_core.py",
        "HLCA preparation script",
    )
    require_equal(
        hlca_public["cellxgene_dataset_version_id"],
        "688185ad-11c2-4172-a53a-f4f1f4076860",
        "HLCA CELLxGENE dataset version",
    )
    require_equal(
        hlca_public["source_files_required_for_preparation"][0]["expected_repo_location"],
        "external_artifacts/hlca_core/hlca_lung_v1_0_core_584944cells.h5ad",
        "HLCA core H5AD source path",
    )
    if "raw/X counts" not in hlca_public["files_explicitly_not_used"]:
        raise SystemExit("HLCA manifest must explicitly state that raw/X counts are not used")
    if "release repository now contains a preparation script" not in hlca_public["current_repository_status"]:
        raise SystemExit("HLCA manifest still describes the preparation script as missing")

    status = manifest.get("source_status_for_submission", "")
    for required_phrase in [
        "cardiomyocyte Step09-ready H5AD can be regenerated",
        "HLCA CSR NPZ can be regenerated",
        "heavy preparation jobs were not rerun",
    ]:
        if required_phrase not in status:
            raise SystemExit("external manifest source_status_for_submission missing %r" % required_phrase)


def check_supplemental_cell_id_file() -> None:
    require_file(CARDIO_PREP_SCRIPT, "Step09 cardiomyocyte preparation script")
    require_file(HLCA_PREP_SCRIPT, "Step09 HLCA preparation script")
    require_file(CARDIO_SAMPLE_CELL_IDS, "Step09 cardiomyocyte Supplemental Data cell-id TSV")
    require_equal(sha256_file(CARDIO_SAMPLE_CELL_IDS), CARDIO_SAMPLE_CELL_IDS_SHA256, "cardio cell-id TSV sha256")
    require_equal(line_count(CARDIO_SAMPLE_CELL_IDS), 15847, "cardio cell-id TSV line count")
    rows = read_tsv(CARDIO_SAMPLE_CELL_IDS)
    require_equal(len(rows), 15846, "cardio cell-id TSV row count")
    require_equal(sorted(rows[0].keys()), ["cell_id", "sample_rank_0based"], "cardio cell-id TSV columns")
    ranks = [int(row["sample_rank_0based"]) for row in rows]
    require_equal(ranks, list(range(15846)), "cardio cell-id TSV ranks")
    cell_ids = [row["cell_id"] for row in rows]
    require_equal(len(set(cell_ids)), 15846, "cardio cell-id TSV unique IDs")


def check_h5ad_shape(path: Path, expected_shape: list[int]) -> None:
    try:
        import h5py
    except ImportError as exc:
        raise SystemExit("Checking H5AD external inputs requires h5py.") from exc
    with h5py.File(path, "r") as h5:
        require_equal("X" in h5, True, "%s contains X" % path)
        x_obj = h5["X"]
        if hasattr(x_obj, "attrs") and "shape" in x_obj.attrs:
            shape = [int(v) for v in x_obj.attrs["shape"]]
        elif hasattr(x_obj, "shape"):
            shape = [int(v) for v in x_obj.shape]
        else:
            raise SystemExit("%s X matrix lacks shape metadata" % path)
        require_equal(shape, expected_shape, "%s X shape" % path)
        if "obs" not in h5 or "_index" not in h5["obs"]:
            raise SystemExit("%s missing obs/_index" % path)
        if "var" not in h5 or "_index" not in h5["var"]:
            raise SystemExit("%s missing var/_index" % path)


def check_hlca_prepared_csr_schema(path: Path, facts: dict[str, Any]) -> None:
    require_file(path, "HLCA prepared CSR NPZ")
    required = {
        "data",
        "indices",
        "indptr",
        "format",
        "shape",
        "row_index",
        "cell_ids",
        "cell_type",
        "ann_level_1",
        "ann_level_2",
        "ann_level_3",
        "ann_level_4",
        "ann_level_5",
        "ann_finest_level",
        "reannotation_type",
        "scanvi_label",
        "disease",
        "lung_condition",
        "dataset",
        "donor_id",
        "assay",
        "tissue",
        "embedded_annotation_columns",
        "genes",
        "matched_genes",
        "X_column_names",
    }
    with np.load(path, allow_pickle=False) as zf:
        missing = sorted(required.difference(zf.files))
        if missing:
            raise SystemExit("HLCA prepared CSR NPZ missing arrays: %s" % missing)
        require_equal(zf["format"].item(), b"csr", "HLCA sparse format")
        require_equal([int(v) for v in zf["shape"]], facts["matrix_shape"], "HLCA CSR shape")
        require_equal(int(zf["data"].shape[0]), facts["nnz"], "HLCA CSR nnz")
        require_equal(int(zf["indices"].shape[0]), facts["nnz"], "HLCA CSR indices length")
        require_equal(int(zf["indptr"].shape[0]), facts["matrix_shape"][0] + 1, "HLCA CSR indptr length")
        genes = decode_array(zf["genes"]).astype(str)
        require_equal(int(genes.shape[0]), facts["matrix_shape"][1], "HLCA gene count")
        require_equal(genes[:5].tolist(), ["TSPAN6", "TNMD", "DPM1", "SCYL3", "FGR"], "HLCA first genes")
        require_equal(decode_array(zf["matched_genes"]).astype(str).tolist(), genes.tolist(), "HLCA matched genes")
        cell_ids = decode_array(zf["cell_ids"]).astype(str)
        require_equal(int(cell_ids.shape[0]), facts["matrix_shape"][0], "HLCA cell count")
        require_equal(
            cell_ids[:5].tolist(),
            [
                "GTCACGGAGACGCAAC_F02617",
                "CGACTTCCATTCCTGC_HD68",
                "ATTGGACAGCCGATTT_F02526",
                "CTAATGGAGTGGGATC_HD67",
                "CCATGTCGTGCTGTAT_F01394",
            ],
            "HLCA first cells",
        )
        require_equal(sorted(set(decode_array(zf["dataset"]).astype(str))), ["Banovich_Kropski_2020"], "HLCA dataset")


def check_external_inputs(manifest: dict[str, Any], strict_sha: bool) -> None:
    for artifact_id, facts in manifest["large_inputs"].items():
        relative_path = facts["expected_repo_location"]
        override = os.environ.get(facts.get("override_env_var", ""))
        path = Path(override) if override else ROOT / relative_path
        if not path.exists():
            raise SystemExit(
                "External artifact %s is not present at %s; place it there or set %s"
                % (artifact_id, relative_path, facts.get("override_env_var", "the wrapper env var"))
            )
        if artifact_id == "cardiomyocyte_h5ad":
            check_h5ad_shape(path, facts["matrix_shape"])
        elif artifact_id == "hlca_banovich_kropski_prepared_csr_npz":
            check_hlca_prepared_csr_schema(path, facts)
        if strict_sha:
            require_equal(path.stat().st_size, facts["bytes"], "%s bytes" % artifact_id)
            require_equal(sha256_file(path), facts["sha256"], "%s sha256" % artifact_id)


def check_outputs() -> None:
    for dataset, facts in DATASETS.items():
        check_summary(facts["projection_summary_json"], facts["summary_invariants"])
        check_match_table(
            facts["matched_genes_tsv"],
            facts["n_matched_genes"],
            facts["match_order"],
            facts["first_matched_genes"],
        )
        check_component_overlap(facts["component_core_overlap_tsv"], facts["zero_core_overlap_component_codes"])
        if dataset == "cardiomyocyte":
            require_equal(line_count(facts["matched_genes_tsv"]), 18559, "cardio matched-gene line count")
        else:
            require_equal(line_count(facts["matched_genes_tsv"]), 17523, "HLCA matched-gene line count")


def check_public_text_hygiene() -> None:
    for relative_path in PUBLIC_TEXT_PATHS:
        path = ROOT / relative_path
        require_file(path, "public text")
        text = path.read_text(errors="replace")
        for token in FORBIDDEN_PUBLIC_TOKENS:
            if token in text:
                raise SystemExit("Forbidden public token %r in %s" % (token, relative_path))

    readme_text = (ROOT / "pipeline" / "step09_expression_projection" / "README.md").read_text()
    for token in REQUIRED_README_TOKENS:
        if token not in readme_text:
            raise SystemExit("Step09 README missing required token %r" % token)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source-tree-only",
        action="store_true",
        help="Check scripts, README, and manifest without requiring generated results.",
    )
    parser.add_argument(
        "--skip-output-checks",
        action="store_true",
        help="Alias for --source-tree-only retained for the Step09 README command.",
    )
    parser.add_argument("--check-generated", action="store_true", help="Also validate generated Z NPZ files.")
    parser.add_argument("--check-external-inputs", action="store_true", help="Also validate large external inputs.")
    parser.add_argument(
        "--strict-external-sha",
        action="store_true",
        help="With --check-external-inputs, require byte-for-byte hashes of the historical prepared artifacts.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    manifest = json.loads(EXTERNAL_MANIFEST.read_text())

    check_external_manifest(manifest)
    check_public_text_hygiene()
    check_supplemental_cell_id_file()

    source_tree_only = args.source_tree_only or args.skip_output_checks
    if not source_tree_only:
        check_step05_basis()
        check_step06_core_genes()
        check_outputs()

    if args.check_generated:
        for relative_path, facts in GENERATED_NPZ.items():
            check_generated_npz(relative_path, facts)

    if args.check_external_inputs:
        check_external_inputs(manifest, strict_sha=args.strict_external_sha)

    print("Step09 expression projection checks passed.")


if __name__ == "__main__":
    main()
