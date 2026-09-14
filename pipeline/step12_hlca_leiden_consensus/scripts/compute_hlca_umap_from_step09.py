#!/usr/bin/env python3
"""Compute the shared HLCA UMAP used by Figure 5 from Step09/Step12 outputs.

This script fills the Figure 5 UMAP provenance gap without reading any
supplementary PDF. It consumes the Step09 Banovich/Kropski core-filtered
`X_leiden` matrix and the Step12 final Leiden labels, then fits UMAP with the
historical Figure 5 settings:

- matrix: Step09 `X_leiden`
- n_neighbors: 40
- min_dist: 0.1
- metric: euclidean
- random_state: 2023

The output coordinates are seeded, but UMAP is not a byte-stable contract
across `umap-learn`, numba, thread/runtime, and platform versions. Reviewers
who rerun this script should expect the same qualitative embedding under the
same package stack, not byte-identical coordinates across environments.
"""

from __future__ import annotations

import argparse
import json
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_Z_NPZ = (
    ROOT
    / "results"
    / "step09_expression_projection"
    / "hlca_banovich_kropski"
    / "banovich_newP_corefiltered_for_leiden_precompute.npz"
)
DEFAULT_STEP12_LABELS = (
    ROOT
    / "results"
    / "step12_hlca_leiden_consensus"
    / "consensus"
    / "final_labels"
    / "final_consensus_labels_threshold_0p95.tsv"
)
DEFAULT_METADATA_NPZ = (
    ROOT
    / "external_artifacts"
    / "hlca_banovich_kropski"
    / "banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz"
)
DEFAULT_OUTDIR = ROOT / "results" / "step12_hlca_leiden_consensus" / "umap"
DEFAULT_PREFIX = "newP_corefiltered_z49_umap_nn40_min0p1_seed2023_consensus95"
ANNOTATION_COLUMNS = [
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


def repo_path(path: Path) -> Path:
    return path if path.is_absolute() else ROOT / path


def display_path(path: Path) -> str:
    try:
        return path.resolve().relative_to(ROOT.resolve()).as_posix()
    except ValueError:
        return str(path)


def require_file(path: Path, label: str) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing/empty {label}: {path}")


def as_str_array(values: np.ndarray) -> np.ndarray:
    return np.asarray(values).astype(str)


def load_step09_matrix(path: Path, matrix_key: str, expected_n_features: int) -> tuple[np.ndarray, np.ndarray, dict]:
    require_file(path, "Step09 HLCA Z NPZ")
    with np.load(path, allow_pickle=True) as zf:
        if matrix_key not in zf.files:
            raise ValueError(f"Step09 NPZ is missing {matrix_key!r}; keys are {list(zf.files)}")
        if "cell_ids" not in zf.files:
            raise ValueError("Step09 NPZ is missing cell_ids")
        x = np.asarray(zf[matrix_key], dtype=np.float32)
        cell_ids = as_str_array(zf["cell_ids"])
        if x.ndim != 2:
            raise ValueError(f"{matrix_key} must be 2D, got shape {x.shape}")
        if x.shape[0] != len(cell_ids):
            raise ValueError(f"{matrix_key} rows do not match cell_ids")
        if expected_n_features > 0 and x.shape[1] != expected_n_features:
            raise ValueError(f"Expected {expected_n_features} features, got {x.shape[1]}")
        if not np.isfinite(x).all():
            raise ValueError(f"{matrix_key} contains non-finite values")
        meta = {}
        for key in [
            "source_n_components",
            "retained_n_components",
            "dropped_component_1based",
            "kept_component_1based",
            "input_path",
            "p_path",
            "core_genes_tsv",
        ]:
            if key not in zf.files:
                continue
            value = np.asarray(zf[key])
            meta[key] = value.astype(str).tolist() if value.ndim else str(value.item())
    return np.ascontiguousarray(x), cell_ids, meta


def read_step12_labels(path: Path, n_cells: int) -> pd.DataFrame:
    require_file(path, "Step12 final Leiden labels")
    labels = pd.read_csv(path, sep="\t")
    required = {"cell_index", "leiden_final_label", "leiden_consensus_cluster", "leiden_consensus_confidence"}
    missing = required.difference(labels.columns)
    if missing:
        raise ValueError(f"Step12 final-label table is missing columns: {sorted(missing)}")
    if len(labels) != n_cells:
        raise ValueError(f"Step12 final-label rows {len(labels)} != Step09 rows {n_cells}")
    expected = np.arange(n_cells, dtype=np.int64)
    observed = labels["cell_index"].to_numpy(dtype=np.int64)
    if not np.array_equal(observed, expected):
        raise ValueError("Step12 final-label table must have cell_index exactly 0..n-1")
    return labels


def read_annotation_metadata(path: Path, n_cells: int, cell_ids: np.ndarray) -> pd.DataFrame | None:
    if not path.exists() or path.stat().st_size == 0:
        return None
    with np.load(path, allow_pickle=True) as zf:
        if "cell_ids" not in zf.files:
            raise ValueError(f"Annotation NPZ lacks cell_ids: {path}")
        meta_cell_ids = as_str_array(zf["cell_ids"])
        if len(meta_cell_ids) != n_cells:
            raise ValueError(f"Annotation NPZ rows {len(meta_cell_ids)} != expected {n_cells}")
        if not np.array_equal(meta_cell_ids, cell_ids.astype(str)):
            raise ValueError("Annotation NPZ cell_ids do not match Step09 cell_ids")
        cols: dict[str, np.ndarray] = {"cell_id": meta_cell_ids}
        if "row_index" in zf.files:
            cols["row_index"] = np.asarray(zf["row_index"], dtype=np.int64)
        for col in ANNOTATION_COLUMNS:
            if col in zf.files:
                cols[col] = as_str_array(zf[col])
    return pd.DataFrame(cols)


def build_output_prefix(args: argparse.Namespace) -> str:
    if args.output_prefix:
        return args.output_prefix
    nn = int(args.n_neighbors)
    min_dist = str(args.min_dist).replace(".", "p")
    return f"newP_corefiltered_z49_umap_nn{nn}_min{min_dist}_seed{int(args.random_state)}_consensus95"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--z-npz", type=Path, default=DEFAULT_Z_NPZ)
    parser.add_argument("--matrix-key", default="X_leiden")
    parser.add_argument("--expected-n-features", type=int, default=49)
    parser.add_argument("--step12-final-labels", type=Path, default=DEFAULT_STEP12_LABELS)
    parser.add_argument("--annotation-source-npz", type=Path, default=DEFAULT_METADATA_NPZ)
    parser.add_argument("--n-neighbors", type=int, default=40)
    parser.add_argument("--min-dist", type=float, default=0.1)
    parser.add_argument("--metric", default="euclidean")
    parser.add_argument("--random-state", type=int, default=2023)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    parser.add_argument("--output-prefix", default=DEFAULT_PREFIX)
    parser.add_argument("--force", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    z_npz = repo_path(args.z_npz)
    labels_tsv = repo_path(args.step12_final_labels)
    metadata_npz = repo_path(args.annotation_source_npz)
    outdir = repo_path(args.outdir)
    prefix = build_output_prefix(args)
    outdir.mkdir(parents=True, exist_ok=True)
    npz_out = outdir / f"{prefix}.npz"
    tsv_out = outdir / f"{prefix}.tsv"
    summary_out = outdir / f"{prefix}_summary.json"
    if not args.force and npz_out.exists() and tsv_out.exists() and summary_out.exists():
        print(f"[reuse] {display_path(npz_out)}")
        return

    x, cell_ids, step09_meta = load_step09_matrix(z_npz, args.matrix_key, args.expected_n_features)
    labels = read_step12_labels(labels_tsv, n_cells=x.shape[0])
    annotations = read_annotation_metadata(metadata_npz, n_cells=x.shape[0], cell_ids=cell_ids)

    try:
        import umap
    except Exception as exc:  # pragma: no cover - exercised only when dependency is absent
        raise SystemExit("umap-learn is required; install the repository environment.yml first.") from exc

    started = time.perf_counter()
    model = umap.UMAP(
        n_neighbors=int(args.n_neighbors),
        min_dist=float(args.min_dist),
        n_components=2,
        metric=str(args.metric),
        random_state=int(args.random_state),
    )
    coords = np.asarray(model.fit_transform(x), dtype=np.float32)
    seconds = time.perf_counter() - started
    if coords.shape != (x.shape[0], 2):
        raise ValueError(f"UMAP output shape {coords.shape} != {(x.shape[0], 2)}")
    if not np.isfinite(coords).all():
        raise ValueError("UMAP output contains non-finite values")

    obs = pd.DataFrame(
        {
            "cell_index": np.arange(x.shape[0], dtype=np.int64),
            "cell_id": cell_ids,
            "newP_corefiltered_z49_umap_1": coords[:, 0],
            "newP_corefiltered_z49_umap_2": coords[:, 1],
        }
    )
    if annotations is not None:
        meta_cols = [col for col in annotations.columns if col not in {"cell_id"}]
        obs = pd.concat([obs, annotations[meta_cols].reset_index(drop=True)], axis=1)
    for col in [
        "leiden_final_label",
        "leiden_consensus_cluster",
        "leiden_consensus_confidence",
        "medoid_cluster",
        "medoid_seed",
        "setting_id",
    ]:
        if col in labels.columns:
            obs[col] = labels[col].to_numpy()

    np.savez_compressed(
        npz_out,
        umap=coords,
        cell_ids=cell_ids,
        leiden_final_label=labels["leiden_final_label"].astype(str).to_numpy(),
        leiden_consensus_cluster=labels["leiden_consensus_cluster"].astype(str).to_numpy(),
        leiden_consensus_confidence=labels["leiden_consensus_confidence"].to_numpy(dtype=np.float32),
        n_neighbors=np.int64(args.n_neighbors),
        min_dist=np.float32(args.min_dist),
        random_state=np.int64(args.random_state),
        metric=str(args.metric),
        z_npz=display_path(z_npz),
        labels_tsv=display_path(labels_tsv),
        annotation_source_npz=display_path(metadata_npz) if annotations is not None else "",
    )
    obs.to_csv(tsv_out, sep="\t", index=False)
    summary = {
        "step": "step12h_hlca_umap_from_step09",
        "purpose": "Shared Figure 5 UMAP coordinates computed from the Step09 HLCA X_leiden matrix.",
        "z_npz": display_path(z_npz),
        "input_matrix_key": args.matrix_key,
        "z_shape": [int(x.shape[0]), int(x.shape[1])],
        "step12_final_labels": display_path(labels_tsv),
        "annotation_source_npz": display_path(metadata_npz) if annotations is not None else "",
        "annotation_source_present": annotations is not None,
        "umap": {
            "n_neighbors": int(args.n_neighbors),
            "min_dist": float(args.min_dist),
            "metric": str(args.metric),
            "random_state": int(args.random_state),
            "seconds": float(seconds),
        },
        "outputs": {
            "npz": display_path(npz_out),
            "tsv": display_path(tsv_out),
            "summary_json": display_path(summary_out),
        },
        "step09_metadata": step09_meta,
        "runtime": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "hostname": platform.node(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "umap": getattr(umap, "__version__", ""),
        },
        "reproducibility_note": (
            "UMAP is seeded but coordinates are not treated as byte-identical across umap-learn, numba, "
            "threading, BLAS, CPU, or platform versions."
        ),
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n")

    print("Step12 HLCA UMAP complete")
    print(f"Cells: {x.shape[0]:,}; features: {x.shape[1]:,}")
    print(f"UMAP seconds: {seconds:.2f}")
    print(f"NPZ: {display_path(npz_out)}")
    print(f"TSV: {display_path(tsv_out)}")
    print(f"Summary: {display_path(summary_out)}")


if __name__ == "__main__":
    main()
