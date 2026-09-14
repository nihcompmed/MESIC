#!/usr/bin/env python3
"""Compute Step10 cardiomyocyte global Mahalanobis outliers.

Inputs
------
This script starts from generated upstream files, not from committed Step10
results. The primary input is the Step09 cardiomyocyte projection NPZ
(`z_cell_k50_ls1_seed021.npz`). Step10 reads its standardized `X_leiden` array
and cell IDs. The public-source cardiomyocyte H5AD is used only for `obs`
metadata and `obsm/X_umap`; this script does not read the H5AD expression
matrix and does not perform expression normalization.

Method
------
The Step09 projection contains 50 MESIC components. Components with zero
core-gene overlap in the Step09 cardiomyocyte component-overlap audit are
dropped before downstream outlier analysis. In the manuscript run this drops
C25, leaving 49 standardized component scores. A Ledoit-Wolf covariance model is
fit on all cardiomyocytes, squared Mahalanobis distances are computed, and the
top 1% of cells by distance are labeled as global outliers. Disease and other
metadata labels are used only after the outlier labels are fixed, for Fisher
exact-test enrichment summaries; they are not used to define outliers.

Outputs
-------
The script writes generated Step10 tables under the requested output directory:
the all-cell Mahalanobis ranking, the top-1% cell table, label-enrichment
tables, row-level component interpretation summaries, and a JSON run manifest.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import chi2, fisher_exact
from sklearn.covariance import LedoitWolf


ROOT = Path(__file__).resolve().parents[3]

CATEGORICAL_OBS = [
    "disease",
    "donor_id",
    "biosample_id",
    "sex",
    "cell_type_leiden0.6",
    "SubCluster",
]

NUMERIC_OBS = [
    "age",
    "lvef",
    "n_counts",
    "n_counts_normalized",
    "n_counts_normalized_log",
    "cellbender_ncount",
    "cellbender_ngenes",
    "cellbender_entropy",
    "cellranger_doublet_scores",
    "cellranger_percent_mito",
    "exon_prop",
]

LABEL_COLUMNS = ["SubCluster", "cell_type_leiden0.6", "disease", "biosample_id"]


def decode_array(values: Any) -> np.ndarray:
    arr = np.asarray(values)
    flat = arr.reshape(-1)
    decoded = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in flat]
    return np.asarray(decoded, dtype=str).reshape(arr.shape)


def read_categorical(group: Any, key: str) -> np.ndarray:
    obj = group[key]
    if hasattr(obj, "keys") and {"categories", "codes"}.issubset(set(obj.keys())):
        cats = decode_array(obj["categories"][()])
        codes = np.asarray(obj["codes"][()])
        return np.asarray([cats[int(c)] if int(c) >= 0 else "" for c in codes], dtype=object)
    return decode_array(obj[()])


def read_h5ad_metadata(path: Path) -> pd.DataFrame:
    try:
        import h5py
    except ImportError as exc:
        raise SystemExit("Reading cardiomyocyte H5AD metadata requires h5py.") from exc

    with h5py.File(path, "r") as h5:
        obs = h5["obs"]
        out = pd.DataFrame({"cell_id": decode_array(obs["_index"][()])})
        for key in CATEGORICAL_OBS:
            if key in obs:
                out[key] = read_categorical(obs, key)
        for key in NUMERIC_OBS:
            if key in obs:
                out[key] = np.asarray(obs[key][()])
        if "obsm" in h5 and "X_umap" in h5["obsm"]:
            out["h5ad_umap_1"] = np.asarray(h5["obsm/X_umap"][:, 0])
            out["h5ad_umap_2"] = np.asarray(h5["obsm/X_umap"][:, 1])
    return out


def require_file(path: Path, label: str) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit("Missing or empty %s: %s" % (label, path))


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False)


def component_code(component_1based: int) -> str:
    return "C%02d" % component_1based


def fraction_tag(value: float) -> str:
    return ("%g" % value).replace(".", "p")


def load_step09_z(path: Path) -> tuple[np.ndarray, np.ndarray]:
    require_file(path, "STEP09_Z_NPZ")
    with np.load(path, allow_pickle=False) as zf:
        missing = {"X_leiden", "cell_ids"}.difference(set(zf.files))
        if missing:
            raise SystemExit("STEP09_Z_NPZ missing arrays: %s" % sorted(missing))
        x = np.asarray(zf["X_leiden"], dtype=np.float64)
        cell_ids = zf["cell_ids"].astype(str)
    if x.ndim != 2:
        raise SystemExit("X_leiden must be two-dimensional, got %r" % (x.shape,))
    if x.shape[0] != len(cell_ids):
        raise SystemExit("X_leiden rows %d != cell IDs %d" % (x.shape[0], len(cell_ids)))
    return x, cell_ids


def load_core_overlap(path: Path) -> pd.DataFrame:
    require_file(path, "COMPONENT_CORE_OVERLAP_TSV")
    table = pd.read_csv(path, sep="\t")
    required = {"component_0based", "component_1based"}
    missing = required.difference(table.columns)
    if missing:
        raise SystemExit("COMPONENT_CORE_OVERLAP_TSV missing columns: %s" % sorted(missing))
    if "matched_core_gene_count" in table.columns:
        table["n_core_genes_in_heart_matched"] = table["matched_core_gene_count"].astype(int)
    elif "n_core_genes_in_heart_matched" in table.columns:
        table["n_core_genes_in_heart_matched"] = table["n_core_genes_in_heart_matched"].astype(int)
    else:
        raise SystemExit("COMPONENT_CORE_OVERLAP_TSV lacks matched core-gene count column")
    if "core_gene_count" in table.columns:
        table["iterpr_gene_count"] = table["core_gene_count"].astype(int)
    elif "iterpr_gene_count" not in table.columns:
        table["iterpr_gene_count"] = np.nan
    if "matched_core_fraction" in table.columns:
        table["fraction_core_genes_in_heart_matched"] = table["matched_core_fraction"].astype(float)
    elif "fraction_core_genes_in_heart_matched" not in table.columns:
        table["fraction_core_genes_in_heart_matched"] = np.nan
    if "matched_core_genes" in table.columns:
        table["core_genes_in_heart_matched"] = table["matched_core_genes"].fillna("").astype(str)
    elif "core_genes_in_heart_matched" not in table.columns:
        table["core_genes_in_heart_matched"] = ""
    table["component_code"] = table["component_1based"].astype(int).map(component_code)
    return table.sort_values("component_1based").reset_index(drop=True)


def write_core_overlap_snapshot(core: pd.DataFrame, outdir: Path) -> Path:
    cols = [
        "component_0based",
        "component_1based",
        "component_code",
        "iterpr_gene_count",
        "n_core_genes_in_heart_matched",
        "fraction_core_genes_in_heart_matched",
        "core_genes_in_heart_matched",
    ]
    path = outdir / "component_core_gene_heart_overlap.tsv"
    write_tsv(core[cols], path)
    return path


def add_ranks_desc(values: np.ndarray) -> np.ndarray:
    order = np.argsort(-np.nan_to_num(values, nan=-np.inf))
    ranks = np.empty(len(order), dtype=int)
    ranks[order] = np.arange(1, len(order) + 1)
    return ranks


def compute_label_enrichment(ranked: pd.DataFrame, top_col: str) -> pd.DataFrame:
    rows = []
    n_cells = int(len(ranked))
    top_mask = ranked[top_col].astype(bool).to_numpy()
    top_n = int(top_mask.sum())
    for label_type in LABEL_COLUMNS:
        if label_type not in ranked.columns:
            continue
        values = ranked[label_type].fillna("").astype(str).to_numpy()
        for label in sorted(x for x in np.unique(values) if x):
            in_label = values == label
            top_label_n = int(np.sum(top_mask & in_label))
            group_label_n = int(np.sum(in_label))
            expected = top_n * group_label_n / n_cells
            _, p_greater = fisher_exact(
                [
                    [top_label_n, top_n - top_label_n],
                    [group_label_n - top_label_n, n_cells - top_n - (group_label_n - top_label_n)],
                ],
                alternative="greater",
            )
            rows.append(
                {
                    "group": "drop_zero_core",
                    "label_type": label_type,
                    "label": label,
                    "top_n": top_n,
                    "top_label_n": top_label_n,
                    "group_label_n": group_label_n,
                    "group_n": n_cells,
                    "expected_top_label_n": expected,
                    "fold_enrichment": top_label_n / expected if expected > 0 else np.nan,
                    "fisher_greater_p": p_greater,
                }
            )
    return pd.DataFrame(rows).sort_values(["label_type", "fisher_greater_p", "label"]).reset_index(drop=True)


def iterpr_1d(values: np.ndarray, max_iter: int) -> dict[str, Any]:
    values = np.asarray(values, dtype=np.float64)
    abs_values = np.abs(values)
    order = np.argsort(abs_values)[::-1]
    sorted_sq = np.square(abs_values[order])
    n = sorted_sq.size
    csum = np.cumsum(sorted_sq)
    csum2 = np.cumsum(np.square(sorted_sq))
    total_energy = float(csum[-1])
    dense_pr = float(total_energy * total_energy / (float(csum2[-1]) + 1e-300))
    k = int(np.clip(np.rint(dense_pr), 1, n))
    converged = False
    n_steps = max_iter
    for step in range(1, max_iter + 1):
        idx = k - 1
        pr_at_k = float(csum[idx] * csum[idx] / (float(csum2[idx]) + 1e-300))
        next_k = int(np.clip(np.rint(pr_at_k), 1, n))
        if next_k == k:
            converged = True
            n_steps = step
            break
        k = next_k
    return {
        "dense_pr": dense_pr,
        "iterpr_count": k,
        "retained_energy": float(csum[k - 1] / (total_energy + 1e-300)),
        "n_steps": n_steps,
        "converged": converged,
        "kept_order": order[:k],
    }


def component_labels(path: Path) -> dict[int, str]:
    if not path.exists():
        return {}
    table = pd.read_csv(path, sep="\t")
    if not {"component_1based", "suggested_component_label"}.issubset(table.columns):
        return {}
    return {
        int(row.component_1based): str(row.suggested_component_label)
        for row in table.itertuples(index=False)
    }


def write_row_iterpr_outputs(
    ranked: pd.DataFrame,
    x_keep: np.ndarray,
    cell_ids: np.ndarray,
    keep_components_1based: np.ndarray,
    top_indices: np.ndarray,
    core_overlap: pd.DataFrame,
    component_label_path: Path,
    outdir: Path,
    max_iter: int,
) -> dict[str, Any]:
    labels = component_labels(component_label_path)
    core_by_component = core_overlap.set_index("component_1based")
    meta_by_cell_id = ranked.set_index("cell_id")
    cell_rows = []
    component_rows = []

    for row_index in top_indices:
        cell_id = str(cell_ids[row_index])
        meta = meta_by_cell_id.loc[cell_id]
        result = iterpr_1d(x_keep[row_index, :], max_iter=max_iter)
        kept_local = result["kept_order"]
        kept_components = [int(keep_components_1based[i]) for i in kept_local]
        cell_rows.append(
            {
                "cell_id": cell_id,
                "disease": meta.get("disease", ""),
                "cell_type_leiden0.6": meta.get("cell_type_leiden0.6", ""),
                "SubCluster": meta.get("SubCluster", ""),
                "global_mahalanobis_rank": int(meta["global_mahalanobis_rank"]),
                "row_iterpr_count": int(result["iterpr_count"]),
                "row_iterpr_energy": float(result["retained_energy"]),
                "selected_components_1based": ",".join(str(x) for x in kept_components),
            }
        )
        for rank_in_cell, local_component in enumerate(kept_local, start=1):
            component_1based = int(keep_components_1based[local_component])
            core = core_by_component.loc[component_1based]
            zprime_score = float(x_keep[row_index, local_component])
            component_rows.append(
                {
                    "cell_id": cell_id,
                    "disease": meta.get("disease", ""),
                    "global_mahalanobis_rank": int(meta["global_mahalanobis_rank"]),
                    "component_0based": component_1based - 1,
                    "component_1based": component_1based,
                    "component_name": labels.get(component_1based, "Component %d" % component_1based),
                    "rank_in_cell": int(rank_in_cell),
                    "zprime_score": zprime_score,
                    "abs_zprime_score": abs(zprime_score),
                    "n_core_genes_in_heart_matched": int(core["n_core_genes_in_heart_matched"]),
                    "zero_core_overlap": bool(core["n_core_genes_in_heart_matched"] == 0),
                }
            )

    cells = pd.DataFrame(cell_rows)
    components = pd.DataFrame(component_rows)
    frequency = (
        components.groupby(
            [
                "component_1based",
                "component_name",
                "zero_core_overlap",
                "n_core_genes_in_heart_matched",
            ],
            as_index=False,
        )
        .agg(
            n_outlier_cells=("cell_id", "nunique"),
            median_rank_in_cell=("rank_in_cell", "median"),
            median_abs_zprime=("abs_zprime_score", "median"),
        )
        .sort_values(["n_outlier_cells", "component_1based"], ascending=[False, True])
    )
    frequency["fraction_outlier_cells"] = frequency["n_outlier_cells"] / len(top_indices)

    hcm_components = components.loc[components["disease"] == "HCM"].copy()
    hcm_n = int(cells["disease"].eq("HCM").sum())
    hcm_frequency = (
        hcm_components.groupby(
            [
                "component_1based",
                "component_name",
                "zero_core_overlap",
                "n_core_genes_in_heart_matched",
            ],
            as_index=False,
        )
        .agg(
            n_outlier_cells=("cell_id", "nunique"),
            median_rank_in_cell=("rank_in_cell", "median"),
            median_abs_zprime=("abs_zprime_score", "median"),
        )
        .sort_values(["n_outlier_cells", "component_1based"], ascending=[False, True])
    )
    hcm_frequency["fraction_outlier_cells"] = hcm_frequency["n_outlier_cells"] / max(hcm_n, 1)

    write_tsv(cells, outdir / "seed021_drop_zero_core_global_top1pct_row_iterpr_cells.tsv")
    write_tsv(components, outdir / "seed021_drop_zero_core_global_top1pct_row_iterpr_components_long.tsv")
    write_tsv(frequency, outdir / "seed021_drop_zero_core_global_top1pct_all_row_iterpr_component_frequency.tsv")
    write_tsv(hcm_frequency, outdir / "seed021_drop_zero_core_global_top1pct_hcm_only_row_iterpr_component_frequency.tsv")

    metadata = {
        "n_top1pct_cells": int(len(top_indices)),
        "n_hcm_top1pct_cells": hcm_n,
        "row_iterpr_count_median": float(cells["row_iterpr_count"].median()),
        "row_iterpr_count_min": int(cells["row_iterpr_count"].min()),
        "row_iterpr_count_max": int(cells["row_iterpr_count"].max()),
        "row_iterpr_energy_median": float(cells["row_iterpr_energy"].median()),
        "row_iterpr_component_scale": "standardized MESIC scores after dropping zero-core-overlap components",
    }
    (outdir / "run_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    return metadata


def relative_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


def parse_float_list(text: str) -> list[float]:
    return [float(x.strip()) for x in text.split(",") if x.strip()]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--z-npz",
        type=Path,
        default=ROOT / "results/step09_expression_projection/cardiomyocyte/z_cell_k50_ls1_seed021.npz",
    )
    parser.add_argument(
        "--cardiomyocyte-h5ad",
        type=Path,
        default=Path(
            os.environ.get(
                "CARDIOMYOCYTE_H5AD",
                str(ROOT / "external_artifacts/cardiomyocyte/sample_heart_data.h5ad"),
            )
        ),
    )
    parser.add_argument(
        "--component-core-overlap-tsv",
        type=Path,
        default=ROOT
        / "results/step09_expression_projection/cardiomyocyte/cardiomyocyte_seed021_component_core_overlap.tsv",
    )
    parser.add_argument(
        "--component-labels-tsv",
        type=Path,
        default=ROOT / "results/step08_annotation_enrichment/component_card_display_table.tsv",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=ROOT / "results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core",
    )
    parser.add_argument("--outlier-fractions", default="0.01,0.025,0.05,0.10")
    parser.add_argument("--max-row-iterpr-steps", type=int, default=1000)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    for label, path in [
        ("STEP09_Z_NPZ", args.z_npz),
        ("CARDIOMYOCYTE_H5AD", args.cardiomyocyte_h5ad),
        ("COMPONENT_CORE_OVERLAP_TSV", args.component_core_overlap_tsv),
    ]:
        require_file(path, label)
    args.outdir.mkdir(parents=True, exist_ok=True)

    x_full, cell_ids = load_step09_z(args.z_npz)
    metadata = read_h5ad_metadata(args.cardiomyocyte_h5ad)
    metadata = metadata.set_index("cell_id").loc[cell_ids].reset_index()
    core_overlap = load_core_overlap(args.component_core_overlap_tsv)
    write_core_overlap_snapshot(core_overlap, args.outdir.parent)

    drop_components = (
        core_overlap.loc[core_overlap["n_core_genes_in_heart_matched"].eq(0), "component_1based"]
        .astype(int)
        .to_numpy()
    )
    keep_components = np.array(
        [i for i in range(1, x_full.shape[1] + 1) if i not in set(drop_components.tolist())],
        dtype=int,
    )
    x_keep = x_full[:, keep_components - 1]
    n_cells, n_dim = x_keep.shape
    outlier_fractions = parse_float_list(args.outlier_fractions)
    if 0.01 not in outlier_fractions:
        raise SystemExit("--outlier-fractions must include 0.01")

    fit = LedoitWolf().fit(x_keep)
    inv_cov = np.linalg.pinv(fit.covariance_)
    centered = x_keep - fit.location_
    d2 = np.einsum("ij,jk,ik->i", centered, inv_cov, centered)
    d2 = np.maximum(d2, 0.0)
    ranks = add_ranks_desc(d2)

    ranked = metadata.copy()
    ranked["global_mahalanobis_d2"] = d2
    ranked["global_mahalanobis_d"] = np.sqrt(d2)
    ranked["global_chi2_df%d_p" % n_dim] = chi2.sf(d2, df=n_dim)
    ranked["global_mahalanobis_rank"] = ranks
    for fraction in outlier_fractions:
        ranked["global_top_%s" % fraction_tag(fraction)] = ranks <= int(np.ceil(n_cells * fraction))
    ranked["z_matrix_row_index"] = np.arange(n_cells, dtype=int)
    ranked = ranked.sort_values("global_mahalanobis_rank").reset_index(drop=True)

    top_col = "global_top_0p01"
    top = ranked.loc[ranked[top_col]].copy()
    enrichment = compute_label_enrichment(ranked, top_col)
    eigvals = np.linalg.eigvalsh(fit.covariance_)
    summary = {
        "n_cells": int(n_cells),
        "n_dim_full": int(x_full.shape[1]),
        "n_dim_used": int(n_dim),
        "drop_components_1based": drop_components.astype(int).tolist(),
        "keep_components_1based": keep_components.astype(int).tolist(),
        "top_fraction": 0.01,
        "top_n": int(len(top)),
        "covariance_method": "LedoitWolf",
        "ledoitwolf_shrinkage": float(fit.shrinkage_),
        "cov_min_eigenvalue": float(eigvals.min()),
        "cov_max_eigenvalue": float(eigvals.max()),
        "cov_condition_number": float(eigvals.max() / eigvals.min()),
        "d2_median": float(np.median(d2)),
        "d2_p95": float(np.percentile(d2, 95)),
        "d2_p99": float(np.percentile(d2, 99)),
        "d2_max": float(np.max(d2)),
        "step09_z_npz": relative_path(args.z_npz),
        "cardiomyocyte_h5ad": "external_artifacts/cardiomyocyte/sample_heart_data.h5ad",
        "component_core_overlap_tsv": relative_path(args.component_core_overlap_tsv),
    }

    write_tsv(ranked, args.outdir / "global_mahalanobis_ranked.tsv")
    write_tsv(top, args.outdir / "global_top1pct_cells.tsv")
    write_tsv(enrichment, args.outdir / "global_top1pct_label_enrichment.tsv")
    pd.DataFrame(
        [
            {
                key: json.dumps(value) if isinstance(value, list) else value
                for key, value in summary.items()
                if key not in {"step09_z_npz", "cardiomyocyte_h5ad", "component_core_overlap_tsv"}
            }
        ]
    ).to_csv(args.outdir / "global_mahalanobis_summary.tsv", sep="\t", index=False)

    iterpr_dir = args.outdir / "global_top1pct_row_iterpr_zprime"
    top_indices = top["z_matrix_row_index"].to_numpy(dtype=int)
    row_iterpr = write_row_iterpr_outputs(
        ranked=ranked,
        x_keep=x_keep,
        cell_ids=cell_ids,
        keep_components_1based=keep_components,
        top_indices=top_indices,
        core_overlap=core_overlap,
        component_label_path=args.component_labels_tsv,
        outdir=iterpr_dir,
        max_iter=args.max_row_iterpr_steps,
    )
    summary["row_iterpr_summary"] = row_iterpr
    (args.outdir / "run_metadata.json").write_text(json.dumps(summary, indent=2) + "\n")

    print("Saved Step10 Mahalanobis outputs to %s" % args.outdir)
    print("dropped_components_1based=%s n_dim_used=%d" % (summary["drop_components_1based"], n_dim))
    print("top_n=%d" % summary["top_n"])
    hcm = enrichment.loc[(enrichment["label_type"] == "disease") & (enrichment["label"] == "HCM")]
    if not hcm.empty:
        print(hcm.to_string(index=False))


if __name__ == "__main__":
    main()
