#!/usr/bin/env python3
"""Build the Step09 Banovich/Kropski HLCA CSR NPZ from the HLCA core H5AD.

This script prepares the expression input consumed by
``run_hlca_banovich_kropski_projection.sh``:

    external_artifacts/hlca_banovich_kropski/
      banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz

It starts from the versioned integrated Human Lung Cell Atlas v1.0 core H5AD
downloaded from CELLxGENE/HCA, not from a pre-existing local CSR NPZ. The
current source object is the core dataset in collection
``6f6d381a-7701-4781-935c-db10d30de293`` with dataset id
``066943a2-fdac-4b29-b348-40cede398e4e`` and dataset version id
``688185ad-11c2-4172-a53a-f4f1f4076860``. The corresponding direct H5AD URL is:

    https://datasets.cellxgene.cziscience.com/688185ad-11c2-4172-a53a-f4f1f4076860.h5ad

The script uses the H5AD ``X`` matrix, which is the processed/log-normalized
HLCA expression matrix. It does not use ``raw/X`` counts. Processing steps:

    1. select cells with ``obs/dataset == "Banovich_Kropski_2020"``;
    2. read gene symbols from ``var/feature_name``;
    3. intersect those gene symbols with the Step05 selected MESIC basis genes;
    4. keep matched genes in HLCA expression-matrix order, matching Step09's
       ``--match-order x`` projection contract;
    5. stream the selected rows and columns from sparse H5AD ``X`` into a CSR
       NPZ with cell/annotation arrays needed by later HLCA steps.

Default inputs, from the repository root:

    external_artifacts/hlca_core/hlca_lung_v1_0_core_584944cells.h5ad
    results/step05_selected_basis/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz

Default output:

    external_artifacts/hlca_banovich_kropski/
      banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz

Use ``--dry-run`` to validate the H5AD schema, source size, selected cell
count, annotation columns, and matched gene count without streaming the large
``X`` matrix. A full run writes the CSR NPZ and a companion provenance JSON.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import time
import zipfile
from pathlib import Path
from typing import Any, Optional

import h5py
import numpy as np


ROOT = Path(__file__).resolve().parents[3]

DEFAULT_HLCA_CORE_H5AD = ROOT / "external_artifacts" / "hlca_core" / "hlca_lung_v1_0_core_584944cells.h5ad"
DEFAULT_P_NPZ = ROOT / "results" / "step05_selected_basis" / "genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz"
DEFAULT_OUT_NPZ = (
    ROOT
    / "external_artifacts"
    / "hlca_banovich_kropski"
    / "banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz"
)

CELLXGENE_COLLECTION_URL = "https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293"
CELLXGENE_DIRECT_H5AD_URL = "https://datasets.cellxgene.cziscience.com/688185ad-11c2-4172-a53a-f4f1f4076860.h5ad"
CELLXGENE_COLLECTION_ID = "6f6d381a-7701-4781-935c-db10d30de293"
CELLXGENE_COLLECTION_VERSION_ID = "3e480820-4fd0-4722-84e3-4602f8c28a70"
CELLXGENE_DATASET_ID = "066943a2-fdac-4b29-b348-40cede398e4e"
CELLXGENE_DATASET_VERSION_ID = "688185ad-11c2-4172-a53a-f4f1f4076860"

SOURCE_PUBLICATION = "https://doi.org/10.1038/s41591-023-02327-2"
SOURCE_H5AD_BYTES = 5873612847
SOURCE_H5AD_SHA256 = "1cbdde1e513a31bdb6a3f70296e2d0612760d2af4032e239c94596ea87b44007"
EXPECTED_CORE_SHAPE = (584944, 27402)
EXPECTED_DATASET_NAME = "Banovich_Kropski_2020"
EXPECTED_BANOVICH_N_CELLS = 121894
EXPECTED_MATCHED_GENES = 17522
EXPECTED_CSR_NNZ = 171578690
EXPECTED_FIRST_CELL_IDS = [
    "GTCACGGAGACGCAAC_F02617",
    "CGACTTCCATTCCTGC_HD68",
    "ATTGGACAGCCGATTT_F02526",
    "CTAATGGAGTGGGATC_HD67",
    "CCATGTCGTGCTGTAT_F01394",
]
EXPECTED_FIRST_MATCHED_GENES = ["TSPAN6", "TNMD", "DPM1", "SCYL3", "FGR"]

ANNOTATION_COLUMNS = [
    "row_index",
    "cell_id",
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
]


def log(message: str) -> None:
    print("[%s] %s" % (time.strftime("%H:%M:%S"), message), flush=True)


def relative(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


def require_file(path: Path, label: str) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit("Missing or empty %s: %s" % (label, path))


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def decode_value(value: Any) -> str:
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def decode_h5_array(values: np.ndarray) -> np.ndarray:
    if values.dtype.kind in {"S", "O", "U"}:
        return np.asarray([decode_value(x) for x in values], dtype=str)
    return np.asarray(values)


def read_h5ad_column(parent: h5py.Group, name: str, rows: Optional[np.ndarray] = None) -> np.ndarray:
    if name not in parent:
        raise SystemExit("H5AD group %s missing column %r" % (parent.name, name))
    obj = parent[name]
    if isinstance(obj, h5py.Dataset):
        values = obj[rows] if rows is not None else obj[()]
        return decode_h5_array(np.asarray(values))

    if not {"categories", "codes"}.issubset(set(obj.keys())):
        raise SystemExit("H5AD column %s/%s is not a dataset or categorical group" % (parent.name, name))
    categories = decode_h5_array(np.asarray(obj["categories"][()])).astype(str)
    codes = np.asarray(obj["codes"][rows] if rows is not None else obj["codes"][()])
    out = np.empty(codes.shape[0], dtype=object)
    ok = codes >= 0
    out[ok] = categories[codes[ok]]
    out[~ok] = ""
    return out.astype(str)


def clean_annotation_strings(values: np.ndarray) -> np.ndarray:
    out = np.asarray(values, dtype=str)
    out[np.isin(out, ["None", "nan", "NaN", "NA", "<NA>"])] = ""
    return out


def load_p_genes(path: Path) -> np.ndarray:
    require_file(path, "Step05 selected basis NPZ")
    with np.load(path, allow_pickle=True) as zf:
        if "genes" not in zf.files:
            raise SystemExit("Step05 selected basis NPZ is missing array 'genes'")
        genes = decode_h5_array(np.asarray(zf["genes"])).astype(str)
        if "P" in zf.files and zf["P"].shape[0] != genes.shape[0]:
            raise SystemExit("Step05 P rows do not match genes length")
    return genes


def first_index_by_symbol(genes: np.ndarray) -> tuple[dict[str, int], set[str]]:
    first: dict[str, int] = {}
    duplicates: set[str] = set()
    for index, gene in enumerate(genes.astype(str)):
        if gene in first:
            duplicates.add(gene)
        else:
            first[gene] = index
    return first, duplicates


def match_hlca_genes_to_basis(hlca_genes: np.ndarray, p_genes: np.ndarray) -> dict[str, Any]:
    p_first, p_duplicates = first_index_by_symbol(p_genes)
    seen_hlca: set[str] = set()
    hlca_duplicates: set[str] = set()
    matched_symbols: list[str] = []
    hlca_indices: list[int] = []
    p_indices: list[int] = []

    for hlca_index, gene in enumerate(hlca_genes.astype(str)):
        if gene in seen_hlca:
            hlca_duplicates.add(gene)
            continue
        seen_hlca.add(gene)
        if gene in p_first:
            matched_symbols.append(gene)
            hlca_indices.append(hlca_index)
            p_indices.append(p_first[gene])

    return {
        "matched_symbols": np.asarray(matched_symbols, dtype=str),
        "hlca_indices": np.asarray(hlca_indices, dtype=np.int64),
        "p_indices": np.asarray(p_indices, dtype=np.int64),
        "n_hlca_duplicate_gene_symbols": len(hlca_duplicates),
        "n_p_duplicate_gene_symbols": len(p_duplicates),
        "n_unmatched_hlca_genes": int(len(hlca_genes) - len(matched_symbols)),
        "n_unmatched_p_genes": int(len(p_genes) - len(matched_symbols)),
    }


def validate_source_h5ad(h5: h5py.File) -> None:
    for group in ["X", "obs", "var"]:
        if group not in h5:
            raise SystemExit("HLCA core H5AD is missing group %r" % group)
    x_group = h5["X"]
    if not isinstance(x_group, h5py.Group) or not {"data", "indices", "indptr"}.issubset(set(x_group.keys())):
        raise SystemExit("HLCA core H5AD X must be a sparse CSR group")
    if "shape" not in x_group.attrs:
        raise SystemExit("HLCA core H5AD X is missing sparse shape metadata")
    shape = tuple(int(v) for v in x_group.attrs["shape"])
    if shape != EXPECTED_CORE_SHAPE:
        raise SystemExit("HLCA core X shape %r != expected %r" % (shape, EXPECTED_CORE_SHAPE))
    for column in ANNOTATION_COLUMNS:
        if column == "row_index":
            continue
        source_name = "_index" if column == "cell_id" else column
        if source_name not in h5["obs"]:
            raise SystemExit("HLCA core obs is missing required column %r" % source_name)
    if "feature_name" not in h5["var"]:
        raise SystemExit("HLCA core var is missing required column 'feature_name'")


def source_file_report(path: Path, strict_size: bool, checksum: bool) -> dict[str, Any]:
    require_file(path, "HLCA core H5AD")
    observed = path.stat().st_size
    if strict_size and observed != SOURCE_H5AD_BYTES:
        raise SystemExit("HLCA core H5AD size %d != expected %d" % (observed, SOURCE_H5AD_BYTES))
    report: dict[str, Any] = {
        "path": relative(path),
        "bytes": int(observed),
        "expected_bytes": SOURCE_H5AD_BYTES,
        "matches_expected_bytes": bool(observed == SOURCE_H5AD_BYTES),
    }
    if checksum:
        observed_sha = sha256_file(path)
        report["sha256"] = observed_sha
        report["expected_sha256"] = SOURCE_H5AD_SHA256
        report["matches_expected_sha256"] = bool(observed_sha == SOURCE_H5AD_SHA256)
        if observed_sha != SOURCE_H5AD_SHA256:
            raise SystemExit("HLCA core H5AD SHA256 %s != expected %s" % (observed_sha, SOURCE_H5AD_SHA256))
    return report


def read_obs_annotations(h5: h5py.File, row_indices: np.ndarray) -> dict[str, np.ndarray]:
    obs = h5["obs"]
    annotations: dict[str, np.ndarray] = {
        "row_index": row_indices.astype(np.int64, copy=True),
        "cell_ids": clean_annotation_strings(read_h5ad_column(obs, "_index")[row_indices]),
    }
    for column in ANNOTATION_COLUMNS:
        if column in {"row_index", "cell_id"}:
            continue
        annotations[column] = clean_annotation_strings(read_h5ad_column(obs, column)[row_indices])
    annotations["embedded_annotation_columns"] = np.asarray(ANNOTATION_COLUMNS, dtype=str)
    return annotations


def extract_matched_csr_arrays(
    h5: h5py.File,
    row_indices: np.ndarray,
    matched_hlca_gene_indices: np.ndarray,
    row_block_size: int,
    progress_rows: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    x_group = h5["X"]
    data_ds = x_group["data"]
    indices_ds = x_group["indices"]
    source_indptr = np.asarray(x_group["indptr"][()])
    n_source_genes = int(x_group.attrs["shape"][1])

    source_to_out = np.full(n_source_genes, -1, dtype=np.int32)
    source_to_out[matched_hlca_gene_indices] = np.arange(len(matched_hlca_gene_indices), dtype=np.int32)

    data_chunks: list[np.ndarray] = []
    index_chunks: list[np.ndarray] = []
    indptr_out = np.zeros(row_indices.shape[0] + 1, dtype=np.int64)
    nnz = 0
    started = time.time()

    for block_start in range(0, row_indices.shape[0], row_block_size):
        block_rows = row_indices[block_start : block_start + row_block_size]
        for offset, source_row in enumerate(block_rows):
            start = int(source_indptr[source_row])
            end = int(source_indptr[source_row + 1])
            cols = np.asarray(indices_ds[start:end], dtype=np.int64)
            values = np.asarray(data_ds[start:end], dtype=np.float32)
            mapped = source_to_out[cols]
            keep = mapped >= 0
            if np.any(keep):
                index_chunks.append(mapped[keep].astype(np.int32, copy=False))
                data_chunks.append(values[keep].astype(np.float32, copy=False))
                nnz += int(np.sum(keep))
            indptr_out[block_start + offset + 1] = nnz
        completed = block_start + len(block_rows)
        if progress_rows and (completed == row_indices.shape[0] or completed % progress_rows == 0):
            elapsed_min = (time.time() - started) / 60
            log(
                "processed %s/%s selected HLCA rows; kept nnz=%s; elapsed %.1f min"
                % (f"{completed:,}", f"{row_indices.shape[0]:,}", f"{nnz:,}", elapsed_min)
            )

    data = np.concatenate(data_chunks).astype(np.float32, copy=False) if data_chunks else np.array([], dtype=np.float32)
    indices = (
        np.concatenate(index_chunks).astype(np.int32, copy=False) if index_chunks else np.array([], dtype=np.int32)
    )
    indptr = indptr_out.astype(np.int32 if nnz <= np.iinfo(np.int32).max else np.int64, copy=False)
    return data, indices, indptr


def write_npy_member(zf: zipfile.ZipFile, key: str, array: np.ndarray, compressed: bool) -> None:
    zinfo = zipfile.ZipInfo("%s.npy" % key)
    zinfo.compress_type = zipfile.ZIP_DEFLATED if compressed else zipfile.ZIP_STORED
    with zf.open(zinfo, "w", force_zip64=True) as handle:
        np.save(handle, np.asarray(array), allow_pickle=False)


def write_csr_npz(
    out_npz: Path,
    data: np.ndarray,
    indices: np.ndarray,
    indptr: np.ndarray,
    shape: tuple[int, int],
    annotations: dict[str, np.ndarray],
    matched_genes: np.ndarray,
    source_h5ad_label: str,
    p_npz_label: str,
) -> None:
    out_npz.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(out_npz, "w", allowZip64=True) as zf:
        write_npy_member(zf, "indices", indices.astype(np.int32, copy=False), compressed=False)
        write_npy_member(zf, "indptr", indptr, compressed=False)
        write_npy_member(zf, "format", np.asarray("csr", dtype="|S3"), compressed=False)
        write_npy_member(zf, "shape", np.asarray(shape, dtype=np.int64), compressed=False)
        write_npy_member(zf, "data", data.astype(np.float32, copy=False), compressed=False)

        for key, value in annotations.items():
            write_npy_member(zf, key, value, compressed=True)
        write_npy_member(zf, "genes", matched_genes.astype(str), compressed=True)
        write_npy_member(zf, "matched_genes", matched_genes.astype(str), compressed=True)
        write_npy_member(zf, "X_column_names", matched_genes.astype(str), compressed=True)
        write_npy_member(
            zf,
            "source_x_npz",
            np.asarray("directly prepared from %s" % source_h5ad_label, dtype=str),
            compressed=True,
        )
        write_npy_member(
            zf,
            "source_obs_tsv",
            np.asarray("not used; annotations read directly from %s" % source_h5ad_label, dtype=str),
            compressed=True,
        )
        write_npy_member(zf, "source_p_npz", np.asarray(p_npz_label, dtype=str), compressed=True)
        write_npy_member(
            zf,
            "X_semantics",
            np.asarray(
                "Sparse CSR log-normalized HLCA h5ad X for Banovich_Kropski_2020 cells, restricted to matched genes; not raw/X counts.",
                dtype=str,
            ),
            compressed=True,
        )
        write_npy_member(
            zf,
            "X_column_semantics",
            np.asarray(
                "Column j of the CSR X matrix is X_column_names[j], equivalent to genes[j]/matched_genes[j].",
                dtype=str,
            ),
            compressed=True,
        )
        write_npy_member(
            zf,
            "X_column_count_reason",
            np.asarray(
                "17522 columns are the unique gene symbols shared by HLCA h5ad var/feature_name and the MESIC P matrix genes; unmatched HLCA or P genes were excluded before X @ P.",
                dtype=str,
            ),
            compressed=True,
        )


def make_summary(
    args: argparse.Namespace,
    source_report: dict[str, Any],
    row_indices: np.ndarray,
    matched: dict[str, Any],
    annotations: dict[str, np.ndarray],
    out_facts: Optional[dict[str, Any]],
    elapsed_seconds: float,
) -> dict[str, Any]:
    ann_level_counts = {}
    for column in ["ann_level_1", "ann_level_2", "ann_level_3", "ann_level_4", "ann_level_5"]:
        values, counts = np.unique(annotations[column].astype(str), return_counts=True)
        ann_level_counts[column] = {
            "n_unique": int(values.shape[0]),
            "blank_count": int(counts[values == ""][0]) if np.any(values == "") else 0,
        }
    summary: dict[str, Any] = {
        "step": "prepare_hlca_banovich_kropski_csr_from_hlca_core",
        "source_hlca_core_h5ad": source_report,
        "source_publication": SOURCE_PUBLICATION,
        "cellxgene_collection_url": CELLXGENE_COLLECTION_URL,
        "cellxgene_direct_h5ad_url": CELLXGENE_DIRECT_H5AD_URL,
        "cellxgene_collection_id": CELLXGENE_COLLECTION_ID,
        "cellxgene_collection_version_id": CELLXGENE_COLLECTION_VERSION_ID,
        "cellxgene_dataset_id": CELLXGENE_DATASET_ID,
        "cellxgene_dataset_version_id": CELLXGENE_DATASET_VERSION_ID,
        "p_npz": relative(args.p_npz),
        "out_npz": relative(args.out_npz),
        "dry_run": bool(args.dry_run),
        "dataset_name": EXPECTED_DATASET_NAME,
        "n_dataset_cells": int(row_indices.shape[0]),
        "row_index_min": int(row_indices.min()),
        "row_index_max": int(row_indices.max()),
        "first_cell_ids": annotations["cell_ids"][:5].astype(str).tolist(),
        "n_p_genes": int(matched["n_p_genes"]),
        "n_matched_genes": int(matched["matched_symbols"].shape[0]),
        "first_matched_genes": matched["matched_symbols"][:5].astype(str).tolist(),
        "n_hlca_duplicate_gene_symbols": int(matched["n_hlca_duplicate_gene_symbols"]),
        "n_p_duplicate_gene_symbols": int(matched["n_p_duplicate_gene_symbols"]),
        "n_unmatched_hlca_genes": int(matched["n_unmatched_hlca_genes"]),
        "n_unmatched_p_genes": int(matched["n_unmatched_p_genes"]),
        "annotation_columns_embedded": ANNOTATION_COLUMNS,
        "annotation_level_counts": ann_level_counts,
        "x_source_semantics": "HLCA core h5ad X, processed/log-normalized expression; raw/X counts are not used.",
        "match_order": "x",
        "elapsed_seconds": float(elapsed_seconds),
    }
    if out_facts is not None:
        summary["output"] = out_facts
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hlca-core-h5ad", type=Path, default=DEFAULT_HLCA_CORE_H5AD)
    parser.add_argument("--p-npz", type=Path, default=DEFAULT_P_NPZ)
    parser.add_argument("--out-npz", type=Path, default=DEFAULT_OUT_NPZ)
    parser.add_argument("--summary-json", type=Path, default=None)
    parser.add_argument("--dry-run", action="store_true", help="Validate schema and matching without streaming X.")
    parser.add_argument("--strict-source-size", action="store_true", default=True)
    parser.add_argument("--no-strict-source-size", action="store_false", dest="strict_source_size")
    parser.add_argument("--checksum-source", action="store_true", help="Compute SHA256 of the 5.5 GiB source H5AD.")
    parser.add_argument("--row-block-size", type=int, default=2048)
    parser.add_argument("--progress-rows", type=int, default=8192)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    started = time.time()
    source_report = source_file_report(
        args.hlca_core_h5ad,
        strict_size=args.strict_source_size,
        checksum=args.checksum_source,
    )
    p_genes = load_p_genes(args.p_npz)

    with h5py.File(args.hlca_core_h5ad, "r") as h5:
        validate_source_h5ad(h5)
        dataset = read_h5ad_column(h5["obs"], "dataset").astype(str)
        row_indices = np.flatnonzero(dataset == EXPECTED_DATASET_NAME).astype(np.int64)
        if row_indices.shape[0] != EXPECTED_BANOVICH_N_CELLS:
            raise SystemExit(
                "Selected %d %s cells, expected %d"
                % (row_indices.shape[0], EXPECTED_DATASET_NAME, EXPECTED_BANOVICH_N_CELLS)
            )
        hlca_genes = read_h5ad_column(h5["var"], "feature_name").astype(str)
        matched = match_hlca_genes_to_basis(hlca_genes, p_genes)
        matched["n_p_genes"] = int(p_genes.shape[0])
        matched_symbols = matched["matched_symbols"]
        if matched_symbols.shape[0] != EXPECTED_MATCHED_GENES:
            raise SystemExit("Matched %d HLCA genes, expected %d" % (matched_symbols.shape[0], EXPECTED_MATCHED_GENES))
        if matched_symbols[:5].astype(str).tolist() != EXPECTED_FIRST_MATCHED_GENES:
            raise SystemExit("First matched genes do not match the historical Step09 contract")

        annotations = read_obs_annotations(h5, row_indices)
        if annotations["cell_ids"][:5].astype(str).tolist() != EXPECTED_FIRST_CELL_IDS:
            raise SystemExit("First selected cell IDs do not match the historical Step09 contract")

        out_facts: Optional[dict[str, Any]] = None
        if not args.dry_run:
            data, indices, indptr = extract_matched_csr_arrays(
                h5=h5,
                row_indices=row_indices,
                matched_hlca_gene_indices=matched["hlca_indices"],
                row_block_size=args.row_block_size,
                progress_rows=args.progress_rows,
            )
            shape = (int(row_indices.shape[0]), int(matched_symbols.shape[0]))
            if data.shape[0] != EXPECTED_CSR_NNZ:
                raise SystemExit("Output CSR nnz %d != expected %d" % (data.shape[0], EXPECTED_CSR_NNZ))
            write_csr_npz(
                out_npz=args.out_npz,
                data=data,
                indices=indices,
                indptr=indptr,
                shape=shape,
                annotations=annotations,
                matched_genes=matched_symbols,
                source_h5ad_label=relative(args.hlca_core_h5ad),
                p_npz_label=relative(args.p_npz),
            )
            out_facts = {
                "path": relative(args.out_npz),
                "bytes": int(args.out_npz.stat().st_size),
                "sha256": sha256_file(args.out_npz),
                "shape": [int(shape[0]), int(shape[1])],
                "nnz": int(data.shape[0]),
                "sparse_format": "csr",
                "genes_key": "genes",
                "cell_key": "cell_ids",
            }

    summary = make_summary(
        args=args,
        source_report=source_report,
        row_indices=row_indices,
        matched=matched,
        annotations=annotations,
        out_facts=out_facts,
        elapsed_seconds=time.time() - started,
    )
    summary_path = args.summary_json or args.out_npz.with_suffix(args.out_npz.suffix + ".provenance.json")
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    log(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
