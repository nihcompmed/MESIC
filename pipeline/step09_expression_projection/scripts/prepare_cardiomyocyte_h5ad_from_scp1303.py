#!/usr/bin/env python3
"""Build the Step09 cardiomyocyte H5AD from Broad SCP1303 source files.

This script prepares the cardiomyocyte expression input consumed by
``run_cardiomyocyte_projection.sh``:

    external_artifacts/cardiomyocyte/sample_heart_data.h5ad

It starts from the downloaded Broad Single Cell Portal SCP1303 files, not from
the pre-existing local H5AD. The expression matrix used here is the SCP1303
log-normalized CellBender MatrixMarket file
``DCM_HCM_Expression_Matrix_V1.mtx``. This is an unchanged public source
download from SCP1303, and it is already log-normalized by the source dataset.
The raw-count matrix
``DCM_HCM_Expression_Matrix_raw_counts_V1.mtx`` is not used by Step09.

The historical ``sample_heart_data.h5ad`` was distributed by GenePT as a random
10 percent cardiomyocyte subset of SCP1303. The public GenePT README does not
record the random seed. To make the existing MESIC results exactly addressable,
the 15,846 selected cell IDs are frozen in Supplemental Data and used here as
the explicit row-selection file. Given that cell list, this script reconstructs
the Step09-relevant H5AD fields from SCP1303 source downloads:

    * ``X``: cells x genes sparse CSR matrix from the log-normalized MTX;
    * ``obs/_index``: selected cell IDs in the frozen sample order;
    * ``var/_index``: gene symbols from the normalized gene file;
    * core metadata used downstream, including ``disease``,
      ``cell_type_leiden0.6``, ``SubCluster``, QC counts, donor/sample labels,
      and ``obsm/X_umap`` coordinates from the SCP1303 UMAP file.

The output is intended to be Step09/Step10-ready, not byte-identical to the
historical GenePT H5AD. Incidental Scanpy objects in the old file, such as PCA,
neighbor graphs, highly-variable-gene statistics, and the ``cellranger_raw``
layer, are not needed for Step09 projection and are not reconstructed here.

Default expected input layout:

    external_artifacts/cardiomyocyte/scp1303/
      DCM_HCM_Expression_Matrix_V1.mtx
      DCM_HCM_Expression_Matrix_barcodes_norm_V1.tsv
      DCM_HCM_Expression_Matrix_genes_norm_V1.tsv
      DCM_HCM_MetaData_V1.txt
      DCM_HCM_UMAP_V1.txt

Run from the repository root:

    python pipeline/step09_expression_projection/scripts/prepare_cardiomyocyte_h5ad_from_scp1303.py

Use ``--dry-run`` to validate filenames, sizes, the frozen cell list, metadata,
and gene/barcode counts without streaming the full 18 GB MTX. The UMAP file is
included by default because downstream cardiomyocyte summaries may use it for
display. Pass ``--allow-missing-umap`` only when preparing an expression object
for Step09 projection alone.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import time
from pathlib import Path
from typing import Any, Iterable, Optional

import numpy as np
import pandas as pd
from scipy import sparse


ROOT = Path(__file__).resolve().parents[3]

DEFAULT_SCP_DIR = ROOT / "external_artifacts" / "cardiomyocyte" / "scp1303"
DEFAULT_CELL_ID_TSV = (
    ROOT
    / "supplemental_data"
    / "step09_cardiomyocyte_sample"
    / "data"
    / "genept_cardiomyocyte_sample_heart_cell_ids_n15846.tsv"
)
DEFAULT_OUT_H5AD = ROOT / "external_artifacts" / "cardiomyocyte" / "sample_heart_data.h5ad"

MATRIX_NAME = "DCM_HCM_Expression_Matrix_V1.mtx"
BARCODES_NAME = "DCM_HCM_Expression_Matrix_barcodes_norm_V1.tsv"
GENES_NAME = "DCM_HCM_Expression_Matrix_genes_norm_V1.tsv"
METADATA_NAME = "DCM_HCM_MetaData_V1.txt"
UMAP_NAME = "DCM_HCM_UMAP_V1.txt"

EXPECTED_SOURCE_BYTES = {
    MATRIX_NAME: 18193430792,
    BARCODES_NAME: 12961482,
    GENES_NAME: 893575,
    METADATA_NAME: 186648760,
    UMAP_NAME: 44778551,
}

KNOWN_SOURCE_SHA256 = {
    MATRIX_NAME: "e92edf96f7fe48467ea57c616935ad0ebd1cb7ad5c114534e535afeb128e88ed",
    BARCODES_NAME: "34f825f61724758586f354ec41f5b323eccf3d57743bed04514b36756f58c710",
    METADATA_NAME: "023ad8617e049df82c4067b4e306f2aff824f5aae9a35fd50e4385a62259891c",
    UMAP_NAME: "bd588612060856d4c5af3e50d351e841912c530dff6a56feda8e3a32b14f8cc1",
}

EXPECTED_MATRIX_SHAPE = (36601, 592689)
EXPECTED_SAMPLE_N = 15846

DISEASE_CODE_TO_LABEL = {
    "PATO_0000461": "NF",
    "MONDO_0005045": "HCM",
    "MONDO_0005021": "DCM",
}

CATEGORICAL_COLUMNS = [
    "biosample_id",
    "donor_id",
    "sex",
    "disease",
    "cell_type_leiden0.6",
    "SubCluster",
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


def check_size(path: Path, expected: int, strict: bool) -> dict[str, Any]:
    observed = path.stat().st_size
    ok = observed == expected
    if strict and not ok:
        raise SystemExit("%s size %d != expected %d" % (path.name, observed, expected))
    return {"bytes": int(observed), "expected_bytes": int(expected), "matches_expected_bytes": bool(ok)}


def source_file_report(paths: Iterable[Path], strict_sizes: bool, checksum: bool) -> dict[str, Any]:
    report: dict[str, Any] = {}
    for path in paths:
        require_file(path, path.name)
        facts = check_size(path, EXPECTED_SOURCE_BYTES[path.name], strict_sizes)
        if checksum:
            facts["sha256"] = sha256_file(path)
            expected_sha = KNOWN_SOURCE_SHA256.get(path.name, "")
            if expected_sha:
                facts["expected_sha256"] = expected_sha
                facts["matches_expected_sha256"] = facts["sha256"] == expected_sha
                if facts["sha256"] != expected_sha:
                    raise SystemExit("%s sha256 %s != expected %s" % (path.name, facts["sha256"], expected_sha))
            else:
                facts["expected_sha256"] = ""
                facts["matches_expected_sha256"] = None
        report[path.name] = facts
    return report


def read_cell_ids(path: Path) -> list[str]:
    require_file(path, "frozen cell-id TSV")
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if "cell_id" not in (reader.fieldnames or []):
            raise SystemExit("%s must contain a cell_id column" % path)
        rows = list(reader)
    ids = [row["cell_id"] for row in rows]
    if len(ids) != EXPECTED_SAMPLE_N:
        raise SystemExit("Expected %d frozen cell IDs, got %d" % (EXPECTED_SAMPLE_N, len(ids)))
    if len(set(ids)) != len(ids):
        raise SystemExit("Frozen cell-id TSV contains duplicate cell IDs")
    if "sample_rank_0based" in (reader.fieldnames or []):
        observed = [int(row["sample_rank_0based"]) for row in rows]
        if observed != list(range(len(rows))):
            raise SystemExit("sample_rank_0based must be 0..n-1 in row order")
    return ids


def read_barcodes(path: Path) -> pd.Series:
    require_file(path, "normalized barcode TSV")
    barcodes = pd.read_csv(path, sep="\t", header=None, names=["cell_id"], dtype=str)["cell_id"]
    if barcodes.shape[0] != EXPECTED_MATRIX_SHAPE[1]:
        raise SystemExit("Barcode count %d != expected %d" % (barcodes.shape[0], EXPECTED_MATRIX_SHAPE[1]))
    if barcodes.duplicated().any():
        raise SystemExit("Barcode file contains duplicate cell IDs")
    return barcodes


def read_genes(path: Path) -> pd.DataFrame:
    require_file(path, "normalized gene TSV")
    rows: list[dict[str, str]] = []
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) == 1:
                gene_id = parts[0]
                gene_symbol = parts[0]
            else:
                gene_id = parts[0]
                gene_symbol = parts[1]
            rows.append({"gene_id": gene_id, "gene_symbol": gene_symbol, "source_line_1based": str(line_number)})
    genes = pd.DataFrame(rows)
    if genes.shape[0] != EXPECTED_MATRIX_SHAPE[0]:
        raise SystemExit("Gene count %d != expected %d" % (genes.shape[0], EXPECTED_MATRIX_SHAPE[0]))
    if genes["gene_symbol"].duplicated().any():
        dupes = genes.loc[genes["gene_symbol"].duplicated(), "gene_symbol"].head(10).tolist()
        raise SystemExit("Gene-symbol duplicates in gene file; first duplicates: %s" % dupes)
    return genes


def strip_leiden_prefix(value: Any) -> str:
    return re.sub(r"^\d+[.]", "", str(value))


def read_metadata(path: Path, sample_ids: list[str]) -> pd.DataFrame:
    require_file(path, "metadata TSV")
    metadata = pd.read_csv(path, sep="\t", skiprows=[1], dtype=str)
    required = {
        "NAME",
        "biosample_id",
        "donor_id",
        "sex",
        "disease",
        "cell_type_leiden06",
        "sub_cluster",
        "n_umi",
        "n_genes",
        "cellranger_percent_mito",
        "exon_prop",
        "entropy",
        "doublet_score",
    }
    missing = sorted(required.difference(metadata.columns))
    if missing:
        raise SystemExit("Metadata file missing required columns: %s" % missing)
    metadata = metadata.set_index("NAME", drop=False)
    missing_ids = [cell_id for cell_id in sample_ids if cell_id not in metadata.index]
    if missing_ids:
        raise SystemExit("Frozen cell IDs absent from metadata; first missing: %s" % missing_ids[:10])
    obs = metadata.loc[sample_ids].copy()

    cell_type = obs["cell_type_leiden06"].map(strip_leiden_prefix)
    if not cell_type.str.contains("Cardiomyocyte", case=False, na=False).all():
        bad = obs.loc[~cell_type.str.contains("Cardiomyocyte", case=False, na=False), "NAME"].head(10).tolist()
        raise SystemExit("Frozen sample contains non-cardiomyocyte metadata rows: %s" % bad)

    disease = obs["disease"].map(DISEASE_CODE_TO_LABEL)
    if disease.isna().any():
        bad_codes = sorted(obs.loc[disease.isna(), "disease"].dropna().unique().tolist())
        raise SystemExit("Unmapped disease ontology codes: %s" % bad_codes)

    out = pd.DataFrame(index=pd.Index(sample_ids, name=None))
    out["biosample_id"] = obs["biosample_id"].astype(str).to_numpy()
    out["donor_id"] = obs["donor_id"].astype(str).to_numpy()
    out["sex"] = obs["sex"].astype(str).to_numpy()
    out["disease"] = disease.astype(str).to_numpy()
    out["cell_type_leiden0.6"] = cell_type.astype(str).to_numpy()
    out["SubCluster"] = obs["sub_cluster"].astype(str).to_numpy()
    out["n_counts"] = pd.to_numeric(obs["n_umi"], errors="raise").to_numpy(np.float32)
    out["cellbender_ncount"] = out["n_counts"].to_numpy(np.float32)
    out["cellbender_ngenes"] = pd.to_numeric(obs["n_genes"], errors="raise").to_numpy(np.int64)
    out["cellranger_percent_mito"] = pd.to_numeric(obs["cellranger_percent_mito"], errors="raise").to_numpy(np.float32)
    out["exon_prop"] = pd.to_numeric(obs["exon_prop"], errors="raise").to_numpy(np.float64)
    out["cellbender_entropy"] = pd.to_numeric(obs["entropy"], errors="raise").to_numpy(np.float64)
    out["cellranger_doublet_scores"] = pd.to_numeric(obs["doublet_score"], errors="raise").to_numpy(np.float64)

    for optional_col in ["age", "lvef"]:
        if optional_col in obs.columns:
            out[optional_col] = pd.to_numeric(obs[optional_col], errors="coerce").to_numpy(np.float64)

    for column in CATEGORICAL_COLUMNS:
        out[column] = pd.Categorical(out[column])
    return out


def read_umap(path: Path, sample_ids: list[str]) -> Optional[np.ndarray]:
    if not path.exists():
        return None
    umap = pd.read_csv(path, sep="\t", skiprows=[1], dtype={"NAME": str})
    required = {"NAME", "X", "Y"}
    missing = sorted(required.difference(umap.columns))
    if missing:
        raise SystemExit("UMAP file missing required columns: %s" % missing)
    umap = umap.set_index("NAME", drop=False)
    missing_ids = [cell_id for cell_id in sample_ids if cell_id not in umap.index]
    if missing_ids:
        raise SystemExit("Frozen cell IDs absent from UMAP file; first missing: %s" % missing_ids[:10])
    return umap.loc[sample_ids, ["X", "Y"]].astype(np.float32).to_numpy()


def read_mtx_header(handle: Any) -> tuple[int, int, int]:
    first = handle.readline()
    if not first.startswith("%%MatrixMarket"):
        raise SystemExit("Matrix file does not start with a MatrixMarket header")
    while True:
        line = handle.readline()
        if not line:
            raise SystemExit("Matrix file ended before the dimension line")
        if line.startswith("%"):
            continue
        n_rows, n_cols, n_nnz = map(int, line.split()[:3])
        return n_rows, n_cols, n_nnz


def flush_coo_buffers(
    row_buffer: list[int],
    col_buffer: list[int],
    data_buffer: list[float],
    row_chunks: list[np.ndarray],
    col_chunks: list[np.ndarray],
    data_chunks: list[np.ndarray],
) -> None:
    if not data_buffer:
        return
    row_chunks.append(np.asarray(row_buffer, dtype=np.int32))
    col_chunks.append(np.asarray(col_buffer, dtype=np.int32))
    data_chunks.append(np.asarray(data_buffer, dtype=np.float32))
    row_buffer.clear()
    col_buffer.clear()
    data_buffer.clear()


def stream_selected_mtx(
    path: Path,
    selected_col_to_sample_row: dict[int, int],
    n_sample_cells: int,
    n_genes: int,
    chunk_nnz: int,
    progress_lines: int,
) -> sparse.csr_matrix:
    require_file(path, "log-normalized MatrixMarket")
    row_chunks: list[np.ndarray] = []
    col_chunks: list[np.ndarray] = []
    data_chunks: list[np.ndarray] = []
    row_buffer: list[int] = []
    col_buffer: list[int] = []
    data_buffer: list[float] = []
    data_lines = 0
    kept_nnz = 0
    started = time.time()

    with path.open("rt", encoding="utf-8") as handle:
        n_rows, n_cols, n_nnz = read_mtx_header(handle)
        if (n_rows, n_cols) != EXPECTED_MATRIX_SHAPE:
            raise SystemExit("MTX shape %s != expected %s" % ((n_rows, n_cols), EXPECTED_MATRIX_SHAPE))
        if n_rows != n_genes:
            raise SystemExit("MTX rows %d != gene count %d" % (n_rows, n_genes))
        log("streaming %s with %s nonzero entries" % (path.name, f"{n_nnz:,}"))
        for line in handle:
            if not line or line[0] == "%":
                continue
            data_lines += 1
            row_s, col_s, value_s = line.split()[:3]
            source_col1 = int(col_s)
            sample_row = selected_col_to_sample_row.get(source_col1)
            if sample_row is not None:
                row_buffer.append(sample_row)
                col_buffer.append(int(row_s) - 1)
                data_buffer.append(float(value_s))
                kept_nnz += 1
                if len(data_buffer) >= chunk_nnz:
                    flush_coo_buffers(row_buffer, col_buffer, data_buffer, row_chunks, col_chunks, data_chunks)
            if progress_lines and data_lines % progress_lines == 0:
                elapsed_min = (time.time() - started) / 60
                log(
                    "scanned %s MTX lines; kept %s entries; elapsed %.1f min"
                    % (f"{data_lines:,}", f"{kept_nnz:,}", elapsed_min)
                )

    flush_coo_buffers(row_buffer, col_buffer, data_buffer, row_chunks, col_chunks, data_chunks)
    if not data_chunks:
        raise SystemExit("No selected sample entries were found in the MTX")
    rows = np.concatenate(row_chunks)
    cols = np.concatenate(col_chunks)
    data = np.concatenate(data_chunks)
    log("constructing CSR matrix with %s kept nonzero entries" % f"{data.shape[0]:,}")
    return sparse.coo_matrix((data, (rows, cols)), shape=(n_sample_cells, n_genes)).tocsr()


def row_sum_expm1_csr(x: sparse.csr_matrix) -> np.ndarray:
    out = np.zeros(x.shape[0], dtype=np.float32)
    for row in range(x.shape[0]):
        start = int(x.indptr[row])
        end = int(x.indptr[row + 1])
        out[row] = np.expm1(x.data[start:end]).sum(dtype=np.float64)
    return out


def write_h5ad(
    x: sparse.csr_matrix,
    obs: pd.DataFrame,
    var: pd.DataFrame,
    umap: Optional[np.ndarray],
    out_h5ad: Path,
    compression: Optional[str],
) -> None:
    try:
        import anndata as ad
    except ImportError as exc:
        raise SystemExit("Writing H5AD requires anndata. Install the repository environment.yml first.") from exc

    obs = obs.copy()
    obs["n_counts_normalized_log"] = np.asarray(x.sum(axis=1)).reshape(-1).astype(np.float32)
    obs["n_counts_normalized"] = row_sum_expm1_csr(x)

    adata = ad.AnnData(X=x, obs=obs, var=var)
    if umap is not None:
        adata.obsm["X_umap"] = umap
    adata.uns["source"] = {
        "source_project": "Broad Single Cell Portal SCP1303",
        "matrix": MATRIX_NAME,
        "barcodes": BARCODES_NAME,
        "genes": GENES_NAME,
        "metadata": METADATA_NAME,
        "umap": UMAP_NAME if umap is not None else "",
        "selection": "Frozen 15,846-cell GenePT random 10 percent cardiomyocyte sample.",
    }
    out_h5ad.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out_h5ad, compression=compression)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scp-dir", type=Path, default=DEFAULT_SCP_DIR)
    parser.add_argument("--cell-id-tsv", type=Path, default=DEFAULT_CELL_ID_TSV)
    parser.add_argument("--out-h5ad", type=Path, default=DEFAULT_OUT_H5AD)
    parser.add_argument("--summary-json", type=Path, default=None)
    parser.add_argument("--compression", default="gzip", choices=["gzip", "lzf", "none"])
    parser.add_argument("--dry-run", action="store_true", help="Validate source tables without reading the full MTX.")
    parser.add_argument("--strict-sizes", action="store_true", default=True)
    parser.add_argument("--no-strict-sizes", action="store_false", dest="strict_sizes")
    parser.add_argument("--checksum-sources", action="store_true", help="Compute SHA256 checksums of source files.")
    parser.add_argument(
        "--allow-missing-umap",
        action="store_true",
        help="Allow a Step09-only output without obsm/X_umap if the SCP1303 UMAP file is not present.",
    )
    parser.add_argument("--chunk-nnz", type=int, default=2_000_000)
    parser.add_argument("--progress-lines", type=int, default=25_000_000)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    started = time.time()
    scp_dir = args.scp_dir
    paths = {
        MATRIX_NAME: scp_dir / MATRIX_NAME,
        BARCODES_NAME: scp_dir / BARCODES_NAME,
        GENES_NAME: scp_dir / GENES_NAME,
        METADATA_NAME: scp_dir / METADATA_NAME,
        UMAP_NAME: scp_dir / UMAP_NAME,
    }
    source_paths = [paths[MATRIX_NAME], paths[BARCODES_NAME], paths[GENES_NAME], paths[METADATA_NAME]]
    if paths[UMAP_NAME].exists() or not args.allow_missing_umap:
        source_paths.append(paths[UMAP_NAME])
    source_report = source_file_report(source_paths, strict_sizes=args.strict_sizes, checksum=args.checksum_sources)
    sample_ids = read_cell_ids(args.cell_id_tsv)
    barcodes = read_barcodes(paths[BARCODES_NAME])
    genes = read_genes(paths[GENES_NAME])
    obs = read_metadata(paths[METADATA_NAME], sample_ids)
    umap = read_umap(paths[UMAP_NAME], sample_ids)

    barcode_to_col1 = {cell_id: i + 1 for i, cell_id in enumerate(barcodes.to_numpy(dtype=str))}
    missing_from_barcodes = [cell_id for cell_id in sample_ids if cell_id not in barcode_to_col1]
    if missing_from_barcodes:
        raise SystemExit("Frozen cell IDs absent from barcode file; first missing: %s" % missing_from_barcodes[:10])
    selected_col_to_sample_row = {barcode_to_col1[cell_id]: i for i, cell_id in enumerate(sample_ids)}

    var = pd.DataFrame(index=pd.Index(genes["gene_symbol"].astype(str), name=None))
    var["gene_ids"] = genes["gene_id"].astype(str).to_numpy()
    var["ensembl_id"] = genes["gene_id"].astype(str).to_numpy()
    var["feature_types"] = pd.Categorical(["Gene Expression"] * len(var))
    var["genome"] = pd.Categorical(["GRCh38"] * len(var))

    summary: dict[str, Any] = {
        "step": "prepare_cardiomyocyte_h5ad_from_scp1303",
        "scp_dir": relative(scp_dir),
        "cell_id_tsv": relative(args.cell_id_tsv),
        "out_h5ad": relative(args.out_h5ad),
        "dry_run": bool(args.dry_run),
        "n_sample_cells": len(sample_ids),
        "n_source_barcodes": int(barcodes.shape[0]),
        "n_source_genes": int(genes.shape[0]),
        "source_files": source_report,
        "selected_matrix_columns_1based_min": int(min(selected_col_to_sample_row)),
        "selected_matrix_columns_1based_max": int(max(selected_col_to_sample_row)),
        "umap_included": umap is not None,
        "notes": (
            "Rebuilds a Step09-ready cardiomyocyte H5AD from SCP1303 log-normalized source files. "
            "The frozen cell-id list records the historical GenePT random 10 percent cardiomyocyte subset."
        ),
    }

    if not args.dry_run:
        x = stream_selected_mtx(
            paths[MATRIX_NAME],
            selected_col_to_sample_row=selected_col_to_sample_row,
            n_sample_cells=len(sample_ids),
            n_genes=len(var),
            chunk_nnz=args.chunk_nnz,
            progress_lines=args.progress_lines,
        )
        summary["x_shape"] = [int(v) for v in x.shape]
        summary["x_nnz"] = int(x.nnz)
        compression = None if args.compression == "none" else args.compression
        write_h5ad(x=x, obs=obs, var=var, umap=umap, out_h5ad=args.out_h5ad, compression=compression)
        summary["out_h5ad_bytes"] = int(args.out_h5ad.stat().st_size)
        summary["out_h5ad_sha256"] = sha256_file(args.out_h5ad)

    summary["elapsed_seconds"] = float(time.time() - started)
    summary_path = args.summary_json or args.out_h5ad.with_suffix(args.out_h5ad.suffix + ".provenance.json")
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    log(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
