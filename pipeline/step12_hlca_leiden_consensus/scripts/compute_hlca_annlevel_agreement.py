#!/usr/bin/env python3
"""Compute agreement between final Leiden labels and HLCA annotation levels.

Step12g is a descriptive downstream check of the Step12 HLCA Leiden consensus
labels. It does not run Leiden clustering, choose the final consensus setting,
or use annotation labels to define clusters.

Default reviewer-facing inputs
------------------------------
The default run starts from generated upstream files:

1. `results/step12_hlca_leiden_consensus/consensus/final_labels/
   final_consensus_labels_threshold_0p95.tsv`, produced by Step12e/f.
2. `external_artifacts/hlca_banovich_kropski/
   banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz`,
   the Step09-prepared Banovich/Kropski HLCA artifact generated from the
   versioned HLCA core H5AD.

The Step12 final-label table is joined to the annotation metadata by
`cell_index`, the zero-based row order of the Step09/Step11/Step12 HLCA
reference object. From the Step09-prepared NPZ, this script reads only
`cell_ids` and `ann_level_1` through `ann_level_5`; it does not load or use the
CSR expression matrix arrays.

Method
------
Cells whose Step12 `leiden_final_label` is `uncertain` are excluded. For each
HLCA annotation level, the script computes ARI, AMI, and V-measure on the same
confident-cell set. Blank annotation entries are treated as the explicit
category `__blank__` for the primary same-cell metrics. A nonblank-only
diagnostic is also reported. AMI uses `average_method="arithmetic"` explicitly.

Outputs
-------
The script writes `hlca_annotation_level_agreement_with_leiden_consensus95_confident_cells.tsv`
and `run_summary.json` under
`results/step12_hlca_leiden_consensus/annlevel_agreement/`.

Compatibility
-------------
For local historical audits using compact cell-ID keyed TSVs, pass both
`--labels-tsv`, `--annotations-tsv`, and `--label-join-key cell_id`. That mode
is not the default reviewer-facing path.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from sklearn.metrics import (
    adjusted_mutual_info_score,
    adjusted_rand_score,
    homogeneity_completeness_v_measure,
)


ROOT = Path(__file__).resolve().parents[3]
RESULTS = ROOT / "results" / "step12_hlca_leiden_consensus" / "annlevel_agreement"
DEFAULT_LABELS_TSV = (
    ROOT
    / "results"
    / "step12_hlca_leiden_consensus"
    / "consensus"
    / "final_labels"
    / "final_consensus_labels_threshold_0p95.tsv"
)
DEFAULT_ANNOTATION_SOURCE_NPZ = (
    ROOT
    / "external_artifacts"
    / "hlca_banovich_kropski"
    / "banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz"
)
DEFAULT_ANNOTATION_LEVELS = tuple(f"ann_level_{level}" for level in range(1, 6))
DEFAULT_OUTPUT_NAME = "hlca_annotation_level_agreement_with_leiden_consensus95_confident_cells.tsv"
DEFAULT_SUMMARY_NAME = "run_summary.json"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def file_facts(path: Path) -> dict[str, object]:
    return {
        "path": display_path(path),
        "bytes": path.stat().st_size,
        "sha256": sha256_file(path),
    }


def display_path(path: Path) -> str:
    try:
        return path.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def decode_array(values: object) -> np.ndarray:
    arr = np.asarray(values)
    flat = arr.reshape(-1)
    decoded = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in flat]
    return np.asarray(decoded, dtype=str).reshape(arr.shape)


def normalized_annotation(series: pd.Series, blank_category: str) -> pd.Series:
    values = series.fillna("").astype(str).str.strip()
    return values.mask(values.str.len().eq(0), blank_category)


def require_file(path: Path, label: str) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit(f"Missing or empty {label}: {path}")


def require_columns(frame: pd.DataFrame, required: Iterable[str], label: str) -> None:
    missing = [column for column in required if column not in frame.columns]
    if missing:
        raise SystemExit(f"{label} is missing required columns: {', '.join(missing)}")


def require_unique(frame: pd.DataFrame, column: str, label: str) -> None:
    duplicated = frame[column].duplicated()
    if duplicated.any():
        examples = frame.loc[duplicated, column].head(5).tolist()
        raise SystemExit(f"{label} has duplicate {column} values, for example: {examples}")


def normalize_join_key(frame: pd.DataFrame, join_key: str, label: str) -> pd.DataFrame:
    if join_key == "cell_index":
        try:
            frame[join_key] = frame[join_key].astype(np.int64)
        except ValueError as exc:
            raise SystemExit(f"{label} has non-integer cell_index values.") from exc
    else:
        frame[join_key] = frame[join_key].fillna("").astype(str).str.strip()
        if frame[join_key].eq("").any():
            raise SystemExit(f"{label} contains blank {join_key} values.")
    require_unique(frame, join_key, label)
    return frame


def read_labels(path: Path, join_key: str, label_col: str) -> pd.DataFrame:
    require_file(path, "Leiden-label TSV")
    labels = pd.read_csv(path, sep="\t", usecols=[join_key, label_col], dtype={label_col: str})
    require_columns(labels, [join_key, label_col], "Leiden-label input")
    labels[label_col] = labels[label_col].fillna("").astype(str).str.strip()
    if labels[label_col].eq("").any():
        raise SystemExit("Leiden-label input contains blank labels.")
    return normalize_join_key(labels, join_key, "Leiden-label input")


def read_annotations_tsv(path: Path, join_key: str, annotation_levels: list[str]) -> pd.DataFrame:
    require_file(path, "Annotation TSV")
    annotations = pd.read_csv(path, sep="\t", usecols=[join_key, *annotation_levels], dtype=str)
    require_columns(annotations, [join_key, *annotation_levels], "Annotation input")
    return normalize_join_key(annotations, join_key, "Annotation input")


def read_annotations_npz(path: Path, annotation_levels: list[str]) -> pd.DataFrame:
    require_file(path, "Step09-prepared HLCA annotation NPZ")
    with np.load(path, allow_pickle=False) as zf:
        cell_id_key = "cell_ids" if "cell_ids" in zf.files else "cell_id" if "cell_id" in zf.files else None
        required = set(annotation_levels)
        if cell_id_key is None:
            required.add("cell_ids")
        missing = sorted(required.difference(zf.files))
        if missing:
            raise SystemExit(f"Step09-prepared HLCA NPZ is missing arrays: {', '.join(missing)}")
        cell_ids = decode_array(zf[cell_id_key]).astype(str)
        annotations = pd.DataFrame(
            {
                "cell_index": np.arange(cell_ids.shape[0], dtype=np.int64),
                "cell_id": cell_ids,
            }
        )
        for level in annotation_levels:
            values = decode_array(zf[level]).astype(str)
            if values.shape[0] != cell_ids.shape[0]:
                raise SystemExit(f"{level} length {values.shape[0]} != cell_ids length {cell_ids.shape[0]}")
            annotations[level] = values
    return annotations


def compute_agreement(
    labels: pd.DataFrame,
    annotations: pd.DataFrame,
    annotation_levels: list[str],
    join_key: str,
    label_col: str,
    uncertain_label: str,
    blank_category: str,
    ami_average_method: str,
) -> tuple[pd.DataFrame, dict[str, int]]:
    require_columns(annotations, [join_key, *annotation_levels], "Annotation input")
    joined = labels.merge(annotations, on=join_key, how="left", validate="one_to_one", indicator=True)
    missing = joined["_merge"].ne("both")
    if missing.any():
        examples = joined.loc[missing, join_key].head(5).tolist()
        raise SystemExit(
            f"{int(missing.sum())} Leiden-labeled cells did not join to annotation metadata; examples: {examples}"
        )
    joined = joined.drop(columns="_merge")

    confident = joined[joined[label_col].ne(uncertain_label)].copy()
    leiden = confident[label_col].astype(str)
    rows = []
    for ann in annotation_levels:
        raw = confident[ann].fillna("").astype(str).str.strip()
        nonblank = raw.str.len().gt(0)
        ann_all = normalized_annotation(confident[ann], blank_category)
        hom, comp, v_measure = homogeneity_completeness_v_measure(leiden, ann_all)

        if nonblank.any():
            leiden_nonblank = confident.loc[nonblank, label_col].astype(str)
            ann_nonblank = raw.loc[nonblank]
            ari_nonblank = adjusted_rand_score(leiden_nonblank, ann_nonblank)
            ami_nonblank = adjusted_mutual_info_score(
                leiden_nonblank,
                ann_nonblank,
                average_method=ami_average_method,
            )
            _, _, v_nonblank = homogeneity_completeness_v_measure(leiden_nonblank, ann_nonblank)
        else:
            ari_nonblank = float("nan")
            ami_nonblank = float("nan")
            v_nonblank = float("nan")

        rows.append(
            {
                "HLCA_annotation": ann,
                "n_cells_compared": len(confident),
                "coverage_percent": 100.0 * nonblank.mean(),
                "n_labels_same_cell_including_blank": ann_all.nunique(),
                "ARI_same_cells_blank_as_category": adjusted_rand_score(leiden, ann_all),
                "AMI_same_cells_blank_as_category": adjusted_mutual_info_score(
                    leiden,
                    ann_all,
                    average_method=ami_average_method,
                ),
                "V_measure_same_cells_blank_as_category": v_measure,
                "homogeneity_same_cells_blank_as_category": hom,
                "completeness_same_cells_blank_as_category": comp,
                "ARI_nonblank_only": ari_nonblank,
                "AMI_nonblank_only": ami_nonblank,
                "V_measure_nonblank_only": v_nonblank,
            }
        )

    counts = {
        "n_label_rows": int(len(labels)),
        "n_annotation_rows": int(len(annotations)),
        "n_joined_rows": int(len(joined)),
        "n_confident_cells": int(len(confident)),
        "n_uncertain_cells": int(joined[label_col].eq(uncertain_label).sum()),
    }
    return pd.DataFrame(rows), counts


def write_summary(
    summary_path: Path,
    labels_tsv: Path,
    annotation_source_path: Path,
    annotation_source_kind: str,
    out_tsv: Path,
    metrics: pd.DataFrame,
    counts: dict[str, int],
    args: argparse.Namespace,
) -> None:
    summary = {
        "step": "step12g_hlca_annlevel_agreement",
        "description": "Agreement between high-confidence Leiden consensus labels and HLCA annotation levels.",
        "inputs": {
            "leiden_labels_tsv": file_facts(labels_tsv),
            "annotation_source": {
                **file_facts(annotation_source_path),
                "kind": annotation_source_kind,
            },
        },
        "outputs": {
            "agreement_metrics_tsv": file_facts(out_tsv),
        },
        "parameters": {
            "label_join_key": args.label_join_key,
            "label_col": args.label_col,
            "uncertain_label": args.uncertain_label,
            "blank_category": args.blank_category,
            "annotation_levels": args.annotation_levels,
            "ami_average_method": args.ami_average_method,
        },
        "counts": counts,
        "metrics": metrics.to_dict(orient="records"),
    }
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--labels-tsv", type=Path, default=DEFAULT_LABELS_TSV)
    parser.add_argument(
        "--annotation-source-npz",
        type=Path,
        default=DEFAULT_ANNOTATION_SOURCE_NPZ,
        help="Step09-prepared HLCA CSR NPZ containing cell_ids and ann_level_1..ann_level_5 arrays.",
    )
    parser.add_argument(
        "--annotations-tsv",
        type=Path,
        default=None,
        help="Optional compact annotation TSV. If supplied, this overrides --annotation-source-npz.",
    )
    parser.add_argument("--outdir", type=Path, default=RESULTS)
    parser.add_argument("--output-name", default=DEFAULT_OUTPUT_NAME)
    parser.add_argument("--summary-name", default=DEFAULT_SUMMARY_NAME)
    parser.add_argument(
        "--label-join-key",
        choices=["cell_index", "cell_id"],
        default="cell_index",
        help="Join key shared by the labels table and annotation source.",
    )
    parser.add_argument("--label-col", default="leiden_final_label")
    parser.add_argument("--uncertain-label", default="uncertain")
    parser.add_argument("--blank-category", default="__blank__")
    parser.add_argument("--annotation-levels", nargs="+", default=list(DEFAULT_ANNOTATION_LEVELS))
    parser.add_argument(
        "--ami-average-method",
        choices=["min", "geometric", "arithmetic", "max"],
        default="arithmetic",
        help="Passed explicitly to sklearn.metrics.adjusted_mutual_info_score.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    labels_tsv = args.labels_tsv.resolve()
    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    labels = read_labels(labels_tsv, args.label_join_key, args.label_col)
    if args.annotations_tsv is not None:
        annotation_source_path = args.annotations_tsv.resolve()
        annotation_source_kind = "tsv"
        annotations = read_annotations_tsv(annotation_source_path, args.label_join_key, args.annotation_levels)
    else:
        annotation_source_path = args.annotation_source_npz.resolve()
        annotation_source_kind = "step09_prepared_hlca_csr_npz_metadata"
        annotations = read_annotations_npz(annotation_source_path, args.annotation_levels)

    metrics, counts = compute_agreement(
        labels=labels,
        annotations=annotations,
        annotation_levels=args.annotation_levels,
        join_key=args.label_join_key,
        label_col=args.label_col,
        uncertain_label=args.uncertain_label,
        blank_category=args.blank_category,
        ami_average_method=args.ami_average_method,
    )

    out_tsv = outdir / args.output_name
    summary_path = outdir / args.summary_name
    metrics.to_csv(out_tsv, sep="\t", index=False, float_format="%.17g")
    write_summary(summary_path, labels_tsv, annotation_source_path, annotation_source_kind, out_tsv, metrics, counts, args)

    print(f"wrote {display_path(out_tsv)}")
    print(f"wrote {display_path(summary_path)}")
    print(metrics.to_string(index=False))


if __name__ == "__main__":
    main()
