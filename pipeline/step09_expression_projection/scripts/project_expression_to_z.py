#!/usr/bin/env python3
"""Project a cell-by-gene expression matrix into the selected MESIC basis.

Inputs:
    1. an expression matrix in H5AD, sparse-CSR NPZ, or dense NPZ format;
    2. the Step05 selected basis NPZ with arrays ``P`` and ``genes``;
    3. optionally the Step06 component-core TSV used to identify components
       whose core genes have zero overlap with the matched expression genes.

Processing:
    The script performs exact gene-symbol matching between expression columns
    and basis rows, computes ``Z_cell = X_matched @ P_matched``, optionally
    drops zero-core-overlap components before projection, and column-standardizes
    ``Z_cell`` within the input dataset.

Outputs:
    The generated NPZ contains unstandardized ``Z_cell`` and standardized
    ``X_leiden`` arrays plus cell IDs, matched genes, retained/dropped component
    metadata, and standardization means/standard deviations. The companion TSV
    and JSON files record the gene-matching table, component-core overlap table,
    and run summary. Downstream Leiden clustering, cardiomyocyte outlier calls,
    label transfer, and figure generation are intentionally left to later steps.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any, Optional

import numpy as np


ROOT = Path(__file__).resolve().parents[3]


def component_code(component_0based: int) -> str:
    return "C%02d" % (component_0based + 1)


def decode_array(values: Any) -> np.ndarray:
    arr = np.asarray(values)
    flat = arr.reshape(-1)
    decoded = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in flat]
    return np.asarray(decoded, dtype=str).reshape(arr.shape)


def require_file(path: Path, label: str) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit("Missing or empty %s: %s" % (label, path))


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def relative_or_label(path: Path, label: Optional[str]) -> str:
    if label:
        return label
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return "external_artifacts/" + path.name


def load_selected_basis(path: Path, p_dtype: str) -> tuple[np.ndarray, np.ndarray]:
    require_file(path, "P_NPZ")
    with np.load(path, allow_pickle=True) as zf:
        missing = {"P", "genes"}.difference(set(zf.files))
        if missing:
            raise SystemExit("P_NPZ missing required arrays: %s" % sorted(missing))
        p = np.asarray(zf["P"], dtype=p_dtype)
        genes = decode_array(zf["genes"]).astype(str)
    if p.ndim != 2:
        raise SystemExit("P array must be two-dimensional, got %r" % (p.shape,))
    if p.shape[0] != len(genes):
        raise SystemExit("P rows %d != P genes %d" % (p.shape[0], len(genes)))
    return p, genes


def load_dense_npz(path: Path, matrix_key: str, gene_key: str, cell_key: str) -> tuple[Any, np.ndarray, np.ndarray]:
    require_file(path, "INPUT")
    with np.load(path, allow_pickle=True) as zf:
        required = {matrix_key, gene_key}
        missing = required.difference(set(zf.files))
        if missing:
            raise SystemExit("dense NPZ missing required arrays: %s" % sorted(missing))
        x = np.asarray(zf[matrix_key], dtype=np.float32)
        genes = decode_array(zf[gene_key]).astype(str)
        if cell_key in zf.files:
            cell_ids = decode_array(zf[cell_key]).astype(str)
        else:
            cell_ids = np.asarray(["cell_%d" % i for i in range(x.shape[0])], dtype=str)
    return x, genes, cell_ids


def load_csr_npz(path: Path, gene_key: str, cell_key: str) -> tuple[Any, np.ndarray, np.ndarray]:
    require_file(path, "INPUT")
    try:
        from scipy import sparse
    except ImportError as exc:
        raise SystemExit("INPUT_FORMAT=csr-npz requires scipy.") from exc
    x = sparse.load_npz(path).astype(np.float32).tocsr()
    with np.load(path, allow_pickle=True) as zf:
        if gene_key not in zf.files:
            raise SystemExit("CSR NPZ missing gene array %r" % gene_key)
        genes = decode_array(zf[gene_key]).astype(str)
        if cell_key in zf.files:
            cell_ids = decode_array(zf[cell_key]).astype(str)
        elif "row_index" in zf.files:
            cell_ids = decode_array(zf["row_index"]).astype(str)
        else:
            cell_ids = np.asarray(["cell_%d" % i for i in range(x.shape[0])], dtype=str)
    return x, genes, cell_ids


def read_h5_array(h5: Any, key: str) -> np.ndarray:
    if key not in h5:
        raise SystemExit("H5AD missing key %r" % key)
    obj = h5[key]
    if hasattr(obj, "keys") and {"categories", "codes"}.issubset(set(obj.keys())):
        cats = decode_array(obj["categories"][()])
        codes = np.asarray(obj["codes"][()])
        out = []
        for code in codes:
            out.append(cats[int(code)] if int(code) >= 0 else "")
        return np.asarray(out, dtype=str)
    return decode_array(obj[()])


def load_h5ad(path: Path, gene_key: str, cell_key: str) -> tuple[Any, np.ndarray, np.ndarray]:
    require_file(path, "INPUT")
    try:
        import h5py
        from scipy import sparse
    except ImportError as exc:
        raise SystemExit("INPUT_FORMAT=h5ad requires h5py and scipy.") from exc

    h5 = h5py.File(path, "r")
    genes = read_h5_array(h5, gene_key).astype(str)
    cell_ids = read_h5_array(h5, cell_key).astype(str)
    if "X" not in h5:
        h5.close()
        raise SystemExit("H5AD missing X matrix")
    x_obj = h5["X"]
    if hasattr(x_obj, "keys") and {"data", "indices", "indptr"}.issubset(set(x_obj.keys())):
        if "shape" in x_obj.attrs:
            shape = tuple(int(v) for v in x_obj.attrs["shape"])
        elif "shape" in x_obj.keys():
            shape = tuple(int(v) for v in np.asarray(x_obj["shape"][()]).reshape(-1))
        else:
            h5.close()
            raise SystemExit("H5AD sparse X group lacks shape metadata")
        encoding = str(x_obj.attrs.get("encoding-type", "csr_matrix"))
        data = np.asarray(x_obj["data"][()], dtype=np.float32)
        indices = np.asarray(x_obj["indices"][()])
        indptr = np.asarray(x_obj["indptr"][()])
        if "csc" in encoding:
            x = sparse.csc_matrix((data, indices, indptr), shape=shape).tocsr()
        else:
            x = sparse.csr_matrix((data, indices, indptr), shape=shape)
        h5.close()
        return x, genes, cell_ids
    x = np.asarray(x_obj[()], dtype=np.float32)
    h5.close()
    return x, genes, cell_ids


def load_expression(args: argparse.Namespace) -> tuple[Any, np.ndarray, np.ndarray]:
    if args.input_format == "dense-npz":
        return load_dense_npz(args.input, args.matrix_key, args.gene_key, args.cell_key)
    if args.input_format == "csr-npz":
        return load_csr_npz(args.input, args.gene_key, args.cell_key)
    if args.input_format == "h5ad":
        return load_h5ad(args.input, args.gene_key, args.cell_key)
    raise AssertionError(args.input_format)


def first_index_by_gene(genes: np.ndarray) -> tuple[dict[str, int], set[str]]:
    first: dict[str, int] = {}
    duplicate: set[str] = set()
    for index, gene in enumerate(genes.astype(str)):
        if gene in first:
            duplicate.add(gene)
        else:
            first[gene] = index
    return first, duplicate


def match_genes(
    input_genes: np.ndarray,
    p_genes: np.ndarray,
    match_order: str,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[dict[str, Any]], dict[str, int]]:
    input_first, input_duplicates = first_index_by_gene(input_genes)
    p_first, p_duplicates = first_index_by_gene(p_genes)
    rows: list[dict[str, Any]] = []
    input_indices: list[int] = []
    p_indices: list[int] = []
    matched_symbols: list[str] = []
    seen_matched: set[str] = set()

    if match_order == "p":
        iterator = enumerate(p_genes.astype(str))
        for p_index, gene in iterator:
            if gene not in input_first or gene in seen_matched:
                continue
            input_index = input_first[gene]
            seen_matched.add(gene)
            input_indices.append(input_index)
            p_indices.append(p_index)
            matched_symbols.append(gene)
    elif match_order == "x":
        iterator = enumerate(input_genes.astype(str))
        for input_index, gene in iterator:
            if gene not in p_first or gene in seen_matched:
                continue
            p_index = p_first[gene]
            seen_matched.add(gene)
            input_indices.append(input_index)
            p_indices.append(p_index)
            matched_symbols.append(gene)
    else:
        raise AssertionError(match_order)

    for rank, (gene, input_index, p_index) in enumerate(zip(matched_symbols, input_indices, p_indices)):
        rows.append(
            {
                "match_order": match_order,
                "matched_rank_0based": rank,
                "matched_rank_1based": rank + 1,
                "gene_symbol": gene,
                "input_gene_index_0based": input_index,
                "p_gene_index_0based": p_index,
                "input_duplicate_gene_symbol": gene in input_duplicates,
                "p_duplicate_gene_symbol": gene in p_duplicates,
            }
        )

    stats = {
        "n_input_duplicate_gene_symbols": len(input_duplicates),
        "n_p_duplicate_gene_symbols": len(p_duplicates),
        "n_unmatched_input_genes": int(len(input_genes) - len(input_indices)),
        "n_unmatched_p_genes": int(len(p_genes) - len(p_indices)),
    }
    return (
        np.asarray(input_indices, dtype=np.int64),
        np.asarray(p_indices, dtype=np.int64),
        np.asarray(matched_symbols, dtype=str),
        rows,
        stats,
    )


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def ordered_unique(values: list[str]) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        if value in seen:
            continue
        seen.add(value)
        out.append(value)
    return out


def load_component_core_overlap(
    core_tsv: Optional[Path],
    matched_genes: np.ndarray,
    n_components: int,
) -> list[dict[str, Any]]:
    if core_tsv is None:
        return []
    require_file(core_tsv, "CORE_GENES_TSV")
    matched_set = set(matched_genes.astype(str))
    genes_by_component: list[list[str]] = [[] for _ in range(n_components)]

    with core_tsv.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"component_0based", "gene_symbol"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit("CORE_GENES_TSV missing required columns: %s" % sorted(missing))
        for row in reader:
            try:
                comp0 = int(row["component_0based"])
            except ValueError as exc:
                raise SystemExit("Bad component_0based row in %s: %r" % (core_tsv, row)) from exc
            if comp0 < 0 or comp0 >= n_components:
                raise SystemExit(
                    "CORE_GENES_TSV component_0based=%d outside P column range 0..%d"
                    % (comp0, n_components - 1)
                )
            gene = str(row["gene_symbol"]).strip()
            if gene:
                genes_by_component[comp0].append(gene)

    rows = []
    for comp0, raw_genes in enumerate(genes_by_component):
        core_genes = ordered_unique(raw_genes)
        matched = [gene for gene in core_genes if gene in matched_set]
        unmatched = [gene for gene in core_genes if gene not in matched_set]
        core_n = len(core_genes)
        matched_n = len(matched)
        rows.append(
            {
                "component_0based": comp0,
                "component_1based": comp0 + 1,
                "component_code": component_code(comp0),
                "core_gene_count": core_n,
                "matched_core_gene_count": matched_n,
                "unmatched_core_gene_count": len(unmatched),
                "matched_core_fraction": (matched_n / core_n) if core_n else 0.0,
                "zero_matched_core_overlap": matched_n == 0,
                "matched_core_genes": ",".join(matched),
                "unmatched_core_genes": ",".join(unmatched),
            }
        )
    return rows


def standardize_columns(
    z_cell: np.ndarray,
    stats_dtype: str,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    mean64 = z_cell.mean(axis=0, dtype=np.float64)
    sd64 = z_cell.std(axis=0, dtype=np.float64)
    sd64[sd64 == 0] = 1.0
    if stats_dtype == "float32":
        mean = mean64.astype(np.float32)
        sd = sd64.astype(np.float32)
    elif stats_dtype == "float64":
        mean = mean64.astype(np.float64)
        sd = sd64.astype(np.float64)
    else:
        raise AssertionError(stats_dtype)
    standardized = ((z_cell - mean.reshape(1, -1)) / sd.reshape(1, -1)).astype(np.float32)
    return standardized, mean, sd


def array_facts(arr: np.ndarray) -> dict[str, Any]:
    facts: dict[str, Any] = {
        "shape": [int(x) for x in arr.shape],
        "dtype": str(arr.dtype),
    }
    if np.issubdtype(arr.dtype, np.number) and arr.size:
        facts.update(
            {
                "min": float(np.min(arr)),
                "median": float(np.median(arr)),
                "max": float(np.max(arr)),
            }
        )
    return facts


def save_npz_deterministic(path: Path, arrays: dict[str, Any], compress: bool) -> None:
    """Write an NPZ with stable member timestamps and insertion-order members."""
    path.parent.mkdir(parents=True, exist_ok=True)
    compression = zipfile.ZIP_DEFLATED if compress else zipfile.ZIP_STORED
    with zipfile.ZipFile(path, mode="w", compression=compression, allowZip64=True) as archive:
        for name, value in arrays.items():
            arr = np.asarray(value)
            if arr.dtype == object:
                raise TypeError("Refusing to write object-dtype array %r" % name)
            buffer = io.BytesIO()
            np.lib.format.write_array(buffer, arr, allow_pickle=False)
            info = zipfile.ZipInfo(filename=name + ".npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = compression
            info.external_attr = 0o644 << 16
            archive.writestr(info, buffer.getvalue())


def sparse_like(x: Any) -> bool:
    return hasattr(x, "tocsr") and hasattr(x, "shape")


def subset_columns(x: Any, indices: np.ndarray) -> Any:
    if sparse_like(x):
        return x[:, indices].tocsr()
    return np.asarray(x[:, indices], dtype=np.float32)


def compute_projection(x: Any, p: np.ndarray) -> np.ndarray:
    projected = x @ p
    z_cell = np.asarray(projected)
    if z_cell.ndim != 2:
        raise SystemExit("Projected Z must be two-dimensional, got %r" % (z_cell.shape,))
    if not np.isfinite(z_cell).all():
        raise SystemExit("Projected Z contains non-finite values")
    return z_cell


def shape_of_matrix(x: Any) -> list[int]:
    return [int(v) for v in x.shape]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--input-format", choices=["dense-npz", "csr-npz", "h5ad"], required=True)
    parser.add_argument("--input-label", default="")
    parser.add_argument("--p-npz", type=Path, required=True)
    parser.add_argument("--p-label", default="")
    parser.add_argument("--core-genes-tsv", type=Path)
    parser.add_argument("--core-label", default="")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--output-prefix", required=True)
    parser.add_argument("--z-npz-name", required=True)
    parser.add_argument("--match-order", choices=["p", "x"], required=True)
    parser.add_argument("--matrix-key", default="X")
    parser.add_argument("--gene-key", default="genes")
    parser.add_argument("--cell-key", default="cell_ids")
    parser.add_argument("--p-dtype", choices=["float32", "float64"], default="float32")
    parser.add_argument("--stats-dtype", choices=["float32", "float64"], default="float32")
    parser.add_argument("--drop-zero-core-overlap", action="store_true")
    parser.add_argument("--expected-n-features", type=int, default=0)
    parser.add_argument("--compress-npz", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    p, p_genes = load_selected_basis(args.p_npz, args.p_dtype)
    x, input_genes, cell_ids = load_expression(args)

    if x.shape[1] != len(input_genes):
        raise SystemExit("X columns %d != input genes %d" % (x.shape[1], len(input_genes)))
    if x.shape[0] != len(cell_ids):
        raise SystemExit("X rows %d != cell IDs %d" % (x.shape[0], len(cell_ids)))

    input_indices, p_indices, matched_genes, match_rows, match_stats = match_genes(
        input_genes=input_genes,
        p_genes=p_genes,
        match_order=args.match_order,
    )
    if len(matched_genes) == 0:
        raise SystemExit("No exact gene-symbol matches between expression input and selected P")

    matched_tsv = args.outdir / ("%s_matched_genes.tsv" % args.output_prefix)
    write_tsv(
        matched_tsv,
        [
            "match_order",
            "matched_rank_0based",
            "matched_rank_1based",
            "gene_symbol",
            "input_gene_index_0based",
            "p_gene_index_0based",
            "input_duplicate_gene_symbol",
            "p_duplicate_gene_symbol",
        ],
        match_rows,
    )

    x_matched = subset_columns(x, input_indices)
    p_matched_all = np.ascontiguousarray(p[p_indices, :])

    overlap_rows = load_component_core_overlap(args.core_genes_tsv, matched_genes, p.shape[1])
    zero_components = np.asarray(
        [int(row["component_0based"]) for row in overlap_rows if int(row["matched_core_gene_count"]) == 0],
        dtype=np.int64,
    )
    if args.drop_zero_core_overlap:
        keep_components = np.asarray(
            [i for i in range(p.shape[1]) if i not in set(zero_components.tolist())],
            dtype=np.int64,
        )
    else:
        keep_components = np.arange(p.shape[1], dtype=np.int64)
    if keep_components.size == 0:
        raise SystemExit("No P components remain after zero-core-overlap filtering")
    if args.expected_n_features and keep_components.size != args.expected_n_features:
        raise SystemExit("Expected %d retained features, got %d" % (args.expected_n_features, keep_components.size))

    core_overlap_tsv = args.outdir / ("%s_component_core_overlap.tsv" % args.output_prefix)
    if overlap_rows:
        write_tsv(
            core_overlap_tsv,
            [
                "component_0based",
                "component_1based",
                "component_code",
                "core_gene_count",
                "matched_core_gene_count",
                "unmatched_core_gene_count",
                "matched_core_fraction",
                "zero_matched_core_overlap",
                "matched_core_genes",
                "unmatched_core_genes",
            ],
            overlap_rows,
        )

    p_matched = np.ascontiguousarray(p_matched_all[:, keep_components])
    z_cell = compute_projection(x_matched, p_matched)
    if args.p_dtype == "float32":
        z_cell = z_cell.astype(np.float32, copy=False)
    x_standardized, z_mean, z_sd = standardize_columns(z_cell, args.stats_dtype)
    n_low_sd = int(np.sum(np.asarray(z_sd, dtype=np.float64) < 1e-6))
    if n_low_sd:
        raise SystemExit("Z contains %d near-zero standard-deviation columns" % n_low_sd)

    kept_0 = keep_components.astype(np.int32)
    dropped_0 = zero_components.astype(np.int32) if args.drop_zero_core_overlap else np.asarray([], dtype=np.int32)
    kept_1 = (kept_0 + 1).astype(np.int32)
    dropped_1 = (dropped_0 + 1).astype(np.int32)
    kept_codes = np.asarray([component_code(int(i)) for i in kept_0], dtype=str)
    dropped_codes = np.asarray([component_code(int(i)) for i in dropped_0], dtype=str)
    zero_codes = np.asarray([component_code(int(i)) for i in zero_components], dtype=str)

    generated_npz = args.outdir / args.z_npz_name
    arrays = {
        "Z_cell": z_cell.astype(np.float32),
        "X_leiden": x_standardized.astype(np.float32),
        "z_standardize_mean": z_mean,
        "z_standardize_sd": z_sd,
        "cell_ids": cell_ids.astype(str),
        "matched_genes": matched_genes.astype(str),
        "p_genes": p_genes.astype(str),
        "input_genes": input_genes.astype(str),
        "p_path": np.asarray(relative_or_label(args.p_npz, args.p_label)),
        "input_path": np.asarray(relative_or_label(args.input, args.input_label)),
        "core_genes_tsv": np.asarray(relative_or_label(args.core_genes_tsv, args.core_label) if args.core_genes_tsv else ""),
        "core_overlap_tsv": np.asarray(str(core_overlap_tsv.relative_to(ROOT))),
        "matched_genes_tsv": np.asarray(str(matched_tsv.relative_to(ROOT))),
        "source_n_components": np.asarray(np.int64(p.shape[1])),
        "retained_n_components": np.asarray(np.int64(keep_components.size)),
        "dropped_due_zero_core_overlap": np.asarray(np.int64(dropped_0.size)),
        "zero_core_overlap_component_0based": zero_components.astype(np.int32),
        "zero_core_overlap_component_1based": (zero_components + 1).astype(np.int32),
        "zero_core_overlap_component_code": zero_codes,
        "kept_component_0based": kept_0,
        "kept_component_1based": kept_1,
        "kept_component_code": kept_codes,
        "dropped_component_0based": dropped_0,
        "dropped_component_1based": dropped_1,
        "dropped_component_code": dropped_codes,
        "match_order": np.asarray(args.match_order),
    }
    if overlap_rows:
        arrays.update(
            {
                "core_gene_count_by_component": np.asarray(
                    [int(row["core_gene_count"]) for row in overlap_rows], dtype=np.int32
                ),
                "matched_core_gene_count_by_component": np.asarray(
                    [int(row["matched_core_gene_count"]) for row in overlap_rows], dtype=np.int32
                ),
                "unmatched_core_gene_count_by_component": np.asarray(
                    [int(row["unmatched_core_gene_count"]) for row in overlap_rows], dtype=np.int32
                ),
                "matched_core_fraction_by_component": np.asarray(
                    [float(row["matched_core_fraction"]) for row in overlap_rows], dtype=np.float32
                ),
            }
        )

    save_npz_deterministic(generated_npz, arrays, compress=args.compress_npz)

    core_counter = Counter(str(row["zero_matched_core_overlap"]) for row in overlap_rows)
    summary = {
        "step": "step09_expression_projection",
        "input_label": relative_or_label(args.input, args.input_label),
        "input_format": args.input_format,
        "p_npz": relative_or_label(args.p_npz, args.p_label),
        "core_genes_tsv": relative_or_label(args.core_genes_tsv, args.core_label) if args.core_genes_tsv else "",
        "match_order": args.match_order,
        "p_dtype": args.p_dtype,
        "stats_dtype": args.stats_dtype,
        "n_cells": int(x.shape[0]),
        "n_input_genes": int(len(input_genes)),
        "input_matrix_shape": shape_of_matrix(x),
        "n_p_genes": int(len(p_genes)),
        "source_n_components": int(p.shape[1]),
        "n_matched_genes": int(len(matched_genes)),
        "x_shape_after_gene_match": shape_of_matrix(x_matched),
        "p_matched_shape_before_component_filter": [int(v) for v in p_matched_all.shape],
        "drop_zero_core_overlap": bool(args.drop_zero_core_overlap),
        "n_zero_core_overlap_components": int(zero_components.size),
        "zero_core_overlap_component_codes": zero_codes.tolist(),
        "zero_core_overlap_component_1based": (zero_components + 1).astype(int).tolist(),
        "retained_n_components": int(keep_components.size),
        "dropped_due_zero_core_overlap": int(dropped_0.size),
        "dropped_component_codes": dropped_codes.tolist(),
        "dropped_component_1based": dropped_1.astype(int).tolist(),
        "p_sub_shape": [int(v) for v in p_matched.shape],
        "z_shape": [int(v) for v in z_cell.shape],
        "x_standardized_shape": [int(v) for v in x_standardized.shape],
        "z_standardize": True,
        "z_sd_min": float(np.min(z_sd)),
        "z_sd_median": float(np.median(z_sd)),
        "z_sd_max": float(np.max(z_sd)),
        "n_components_with_sd_lt_1e-6": n_low_sd,
        "n_input_duplicate_gene_symbols": match_stats["n_input_duplicate_gene_symbols"],
        "n_p_duplicate_gene_symbols": match_stats["n_p_duplicate_gene_symbols"],
        "n_unmatched_input_genes": match_stats["n_unmatched_input_genes"],
        "n_unmatched_p_genes": match_stats["n_unmatched_p_genes"],
        "core_overlap_zero_flag_counts": dict(sorted(core_counter.items())),
        "outputs": {
            "generated_npz": str(generated_npz.relative_to(ROOT)),
            "matched_genes_tsv": str(matched_tsv.relative_to(ROOT)),
            "component_core_overlap_tsv": str(core_overlap_tsv.relative_to(ROOT)) if overlap_rows else "",
            "projection_summary_json": str((args.outdir / ("%s_projection_summary.json" % args.output_prefix)).relative_to(ROOT)),
        },
        "generated_npz": {
            "path": str(generated_npz.relative_to(ROOT)),
            "bytes": int(generated_npz.stat().st_size),
            "sha256": sha256_file(generated_npz),
            "arrays": {
                "Z_cell": array_facts(arrays["Z_cell"]),
                "X_leiden": array_facts(arrays["X_leiden"]),
                "z_standardize_mean": array_facts(arrays["z_standardize_mean"]),
                "z_standardize_sd": array_facts(arrays["z_standardize_sd"]),
                "matched_genes": array_facts(arrays["matched_genes"]),
                "cell_ids": array_facts(arrays["cell_ids"]),
            },
            "tracked_by_git": False,
        },
    }
    summary_path = args.outdir / ("%s_projection_summary.json" % args.output_prefix)
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
