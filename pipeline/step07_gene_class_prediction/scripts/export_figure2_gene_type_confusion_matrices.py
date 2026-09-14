#!/usr/bin/env python3
"""Export the Figure 2 confusion-matrix plotting table from Step07 outputs.

This Step07 script is the executable bridge between the generated Step07
GENCODE v50 gene-class prediction benchmark and
``figure_plotting/notebooks/figure2_gene_type_confusion_matrices.ipynb``.

Inputs
------
The bridge reads the generated Step07 benchmark outputs:

- ``results/step07_gene_class_prediction/predictions.tsv.gz``
- ``results/step07_gene_class_prediction/metadata.json``
- ``results/step07_gene_class_prediction/label_counts.tsv``

Derivation
----------
The bridge filters held-out predictions to the reported XGBoost classifier and
to the two displayed feature sets: ``M`` for PubMedBERT semantic embeddings and
``P`` for the 50-dimensional MESIC gene embedding. It pools predictions over
the five repeats and five folds, completes the full true-label by predicted-
label grid for the 13 retained GENCODE classes, and computes row percentages
within each true class.

``row_prediction_total`` is the total number of held-out XGBoost predictions
for the corresponding feature and true class, including zero-count predicted
classes. Under the default Step07 design it equals ``5 * true_n_genes`` because
each gene appears once per repeat.

Outputs
-------
By default, the script writes the notebook-schema Figure 2 plotting table:

- ``figure_plotting/data/figure2_gene_type_confusion_matrices_row_percent.tsv``

It also writes metadata and an audit JSON:

- ``figure_plotting/data/figure2_gene_type_confusion_matrices_metadata.json``
- ``figure_plotting/data/figure2_gene_type_confusion_matrices_step07_link_audit.json``

Use ``--strict-existing`` to fail if an existing plotting table differs from
the Step07-derived table instead of overwriting it. This script does not read
Step15 manuscript-support files.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd
from pandas.testing import assert_frame_equal


CLASS_DISPLAY_NAMES = {
    "protein_coding": "Protein coding",
    "miRNA": "miRNA",
    "snoRNA": "snoRNA",
    "lncRNA": "lncRNA",
    "unprocessed_pseudogene": "Unproc. ps.",
    "transcribed_unprocessed_pseudogene": "Tr. unproc. ps.",
    "IG_V_gene": "IG V gene",
    "TR_J_gene": "TR J gene",
    "TR_V_gene": "TR V gene",
    "snRNA": "snRNA",
    "processed_pseudogene": "Proc. ps.",
    "rRNA": "rRNA",
    "unitary_pseudogene": "Unitary ps.",
}

FEATURES = {
    "M": {"panel": "A", "representation": "PubMedBERT semantic embeddings"},
    "P": {"panel": "B", "representation": "MESIC gene embedding"},
}

OUTPUT_COLUMNS = [
    "figure",
    "panel",
    "feature",
    "representation",
    "true_label",
    "true_label_display",
    "true_label_with_count",
    "true_n_genes",
    "pred_label",
    "pred_label_display",
    "prediction_count",
    "row_prediction_total",
    "row_percent",
]


def find_repo_root() -> Path:
    """Find the MESIC repository root from the current working directory."""
    start = Path.cwd().resolve()
    for candidate in [start, *start.parents]:
        if (candidate / "pipeline" / "step07_gene_class_prediction").is_dir() and (
            candidate / "figure_plotting"
        ).is_dir():
            return candidate
    here = Path(__file__).resolve()
    for candidate in here.parents:
        if (candidate / "pipeline" / "step07_gene_class_prediction").is_dir() and (
            candidate / "figure_plotting"
        ).is_dir():
            return candidate
    raise RuntimeError("Could not find repository root. Run this script from the repository.")


ROOT = find_repo_root()
STEP07_RESULTS = ROOT / "results" / "step07_gene_class_prediction"
DATA_DIR = ROOT / "figure_plotting" / "data"

DEFAULT_PREDICTIONS = STEP07_RESULTS / "predictions.tsv.gz"
DEFAULT_METADATA = STEP07_RESULTS / "metadata.json"
DEFAULT_LABEL_COUNTS = STEP07_RESULTS / "label_counts.tsv"
DEFAULT_OUTPUT = DATA_DIR / "figure2_gene_type_confusion_matrices_row_percent.tsv"
DEFAULT_OUTPUT_METADATA = DATA_DIR / "figure2_gene_type_confusion_matrices_metadata.json"
DEFAULT_AUDIT = DATA_DIR / "figure2_gene_type_confusion_matrices_step07_link_audit.json"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--predictions-tsv", type=Path, default=DEFAULT_PREDICTIONS)
    parser.add_argument("--step07-metadata-json", type=Path, default=DEFAULT_METADATA)
    parser.add_argument("--label-counts-tsv", type=Path, default=DEFAULT_LABEL_COUNTS)
    parser.add_argument("--output-tsv", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--metadata-out", type=Path, default=DEFAULT_OUTPUT_METADATA)
    parser.add_argument("--audit-json", type=Path, default=DEFAULT_AUDIT)
    parser.add_argument("--classifier", default="XGB")
    parser.add_argument("--strict-existing", action="store_true")
    return parser.parse_args()


def repo_path(path: Path) -> Path:
    return path if path.is_absolute() else ROOT / path


def display_path(path: Path) -> str:
    try:
        return path.resolve().relative_to(ROOT.resolve()).as_posix()
    except ValueError:
        return str(path)


def require_file(path: Path, label: str) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty {label}: {path}")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_metadata(path: Path) -> dict[str, object]:
    require_file(path, "Step07 metadata")
    with path.open() as handle:
        metadata = json.load(handle)
    if metadata.get("repository_step") != "step07_gene_class_prediction":
        raise ValueError(f"Unexpected Step07 metadata repository_step: {metadata.get('repository_step')!r}")
    return metadata


def load_label_counts(path: Path, metadata: dict[str, object]) -> tuple[list[str], dict[str, int]]:
    require_file(path, "Step07 label-count table")
    counts = pd.read_csv(path, sep="\t")
    required = {"gene_type", "n_genes"}
    missing = required.difference(counts.columns)
    if missing:
        raise ValueError(f"Step07 label-count table is missing columns: {sorted(missing)}")

    class_order = counts["gene_type"].astype(str).tolist()
    metadata_classes = [str(value) for value in metadata.get("classes", [])]
    if set(class_order) != set(metadata_classes):
        raise ValueError("Step07 metadata classes do not match label_counts.tsv classes.")

    missing_display = sorted(set(class_order) - set(CLASS_DISPLAY_NAMES))
    if missing_display:
        raise ValueError(f"Missing Figure 2 display names for classes: {missing_display}")

    label_counts = dict(zip(counts["gene_type"].astype(str), counts["n_genes"].astype(int)))
    return class_order, label_counts


def read_predictions(path: Path, classifier: str) -> pd.DataFrame:
    require_file(path, "Step07 held-out predictions")
    data = pd.read_csv(path, sep="\t")
    required = {"feature", "classifier", "repeat", "fold", "gene", "true_label", "pred_label", "correct"}
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"Step07 prediction table is missing columns: {sorted(missing)}")
    data = data[data["classifier"].astype(str).eq(classifier) & data["feature"].astype(str).isin(FEATURES)].copy()
    if data.empty:
        raise ValueError(f"No Step07 predictions found for classifier {classifier!r} and features {sorted(FEATURES)}")
    return data


def build_plotting_table(
    predictions: pd.DataFrame,
    class_order: list[str],
    label_counts: dict[str, int],
) -> pd.DataFrame:
    prediction_counts = predictions.groupby(["feature", "true_label", "pred_label"]).size()
    row_totals = predictions.groupby(["feature", "true_label"]).size()
    rows: list[dict[str, object]] = []
    for feature, feature_info in FEATURES.items():
        for true_label in class_order:
            row_total = int(row_totals.get((feature, true_label), 0))
            if row_total == 0:
                raise ValueError(f"No held-out predictions for feature={feature!r}, true_label={true_label!r}")
            true_display = CLASS_DISPLAY_NAMES[true_label]
            true_n_genes = int(label_counts[true_label])
            for pred_label in class_order:
                count = int(prediction_counts.get((feature, true_label, pred_label), 0))
                pred_display = CLASS_DISPLAY_NAMES[pred_label]
                rows.append(
                    {
                        "figure": "Figure 2",
                        "panel": feature_info["panel"],
                        "feature": feature,
                        "representation": feature_info["representation"],
                        "true_label": true_label,
                        "true_label_display": true_display,
                        "true_label_with_count": f"{true_display} (n={true_n_genes:,})",
                        "true_n_genes": true_n_genes,
                        "pred_label": pred_label,
                        "pred_label_display": pred_display,
                        "prediction_count": count,
                        "row_prediction_total": row_total,
                        "row_percent": 100.0 * count / row_total,
                    }
                )
    return pd.DataFrame(rows, columns=OUTPUT_COLUMNS)


def validate_design(table: pd.DataFrame, label_counts: dict[str, int], metadata: dict[str, object]) -> None:
    n_repeats = int(metadata.get("n_repeats", 0))
    if n_repeats <= 0:
        raise ValueError("Step07 metadata has no positive n_repeats value.")
    for row in table[["feature", "true_label", "row_prediction_total", "true_n_genes"]].drop_duplicates().itertuples(
        index=False
    ):
        expected_total = int(label_counts[str(row.true_label)]) * n_repeats
        observed_total = int(row.row_prediction_total)
        if observed_total != expected_total:
            raise ValueError(
                "Unexpected Step07 held-out row total for "
                f"feature={row.feature}, true_label={row.true_label}: "
                f"observed {observed_total}, expected {expected_total}"
            )


def assert_same_table(actual: pd.DataFrame, expected: pd.DataFrame) -> None:
    try:
        assert_frame_equal(
            actual.reset_index(drop=True),
            expected.reset_index(drop=True),
            check_dtype=False,
            rtol=1e-12,
            atol=1e-12,
        )
    except AssertionError as exc:
        raise ValueError("Existing Figure 2 table does not match Step07-derived values.") from exc


def write_table(table: pd.DataFrame, path: Path, strict_existing: bool) -> str:
    previous_status = "absent"
    if path.exists() and path.stat().st_size > 0:
        existing = pd.read_csv(path, sep="\t")
        try:
            assert_same_table(existing, table)
            previous_status = "matched"
        except ValueError:
            previous_status = "mismatched"
            if strict_existing:
                raise
    path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, sep="\t", index=False)
    return previous_status


def write_metadata(
    path: Path,
    output: Path,
    classifier: str,
    class_order: list[str],
    metadata: dict[str, object],
) -> None:
    figure_metadata = {
        "figure": "Figure 2",
        "description": "Prepared row-normalized XGBoost GENCODE gene-type confusion matrices for plotting only.",
        "generated_by": "pipeline/step07_gene_class_prediction/scripts/export_figure2_gene_type_confusion_matrices.py",
        "plotting_data": display_path(output),
        "output_png": "figure/Figure_2.png",
        "output_tiff": "figure/Figure_2.tif",
        "output_pdf": "figure/Figure_2.pdf",
        "output_jpeg": "figure/Figure_2.jpg",
        "manuscript_png_alias": "figure/figure2_gene_type_xgb_confusion_matrices.png",
        "manuscript_tiff_alias": "figure/figure2_gene_type_xgb_confusion_matrices.tif",
        "manuscript_pdf_alias": "figure/figure2_gene_type_xgb_confusion_matrices.pdf",
        "manuscript_jpeg_alias": "figure/figure2_gene_type_xgb_confusion_matrices.jpg",
        "source_files_within_repository": [
            "results/step07_gene_class_prediction/predictions.tsv.gz",
            "results/step07_gene_class_prediction/metadata.json",
            "results/step07_gene_class_prediction/label_counts.tsv",
        ],
        "classifier": classifier,
        "features": [
            {"panel": info["panel"], "feature": feature, "representation": info["representation"]}
            for feature, info in FEATURES.items()
        ],
        "n_classes": len(class_order),
        "class_order": class_order,
        "row_percent_column": "row_percent",
        "row_prediction_total_definition": (
            "Total held-out predictions for each feature and true_label, including predicted classes with zero counts."
        ),
        "annotation_rule": (
            "Cell labels show rounded row percentages for values >=0.5; values below 0.5 are omitted "
            "to avoid near-zero clutter."
        ),
        "step07_design": {
            "n_repeats": metadata.get("n_repeats"),
            "n_splits": metadata.get("n_splits"),
            "seed": metadata.get("seed"),
        },
        "does_not_read_step15": True,
        "sha256": sha256_file(output),
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(figure_metadata, indent=2) + "\n")


def write_audit(
    path: Path,
    *,
    predictions_tsv: Path,
    step07_metadata_json: Path,
    label_counts_tsv: Path,
    output_tsv: Path,
    metadata_out: Path,
    table: pd.DataFrame,
    metadata: dict[str, object],
) -> None:
    row_totals = (
        table[["feature", "true_label", "row_prediction_total"]]
        .drop_duplicates()
        .groupby("feature")["row_prediction_total"]
        .sum()
        .astype(int)
        .to_dict()
    )
    audit = {
        "figure": "Figure 2",
        "bridge_script": "pipeline/step07_gene_class_prediction/scripts/export_figure2_gene_type_confusion_matrices.py",
        "purpose": "Connect Step07 XGBoost held-out predictions to the Figure 2 plotting table.",
        "does_not_read_step15": True,
        "input_paths": {
            "predictions_tsv": display_path(predictions_tsv),
            "step07_metadata_json": display_path(step07_metadata_json),
            "label_counts_tsv": display_path(label_counts_tsv),
        },
        "output_paths": {
            "plotting_table": display_path(output_tsv),
            "metadata": display_path(metadata_out),
        },
        "sha256": {
            "predictions_tsv": sha256_file(predictions_tsv),
            "step07_metadata_json": sha256_file(step07_metadata_json),
            "label_counts_tsv": sha256_file(label_counts_tsv),
            "plotting_table": sha256_file(output_tsv),
            "metadata": sha256_file(metadata_out),
        },
        "classifier": "XGB",
        "features": list(FEATURES),
        "n_classes": int(table["true_label"].nunique()),
        "n_rows": int(len(table)),
        "row_totals_by_feature": row_totals,
        "step07_design": {
            "n_repeats": metadata.get("n_repeats"),
            "n_splits": metadata.get("n_splits"),
            "seed": metadata.get("seed"),
        },
        "validated": {
            "prediction_counts_match_step07": True,
            "row_percent_recomputed_from_step07": True,
            "row_prediction_total_includes_zero_prediction_cells": True,
        },
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(audit, indent=2) + "\n")


def main() -> None:
    args = parse_args()
    predictions_tsv = repo_path(args.predictions_tsv)
    step07_metadata_json = repo_path(args.step07_metadata_json)
    label_counts_tsv = repo_path(args.label_counts_tsv)
    output_tsv = repo_path(args.output_tsv)
    metadata_out = repo_path(args.metadata_out)
    audit_json = repo_path(args.audit_json)

    metadata = load_metadata(step07_metadata_json)
    class_order, label_counts = load_label_counts(label_counts_tsv, metadata)
    predictions = read_predictions(predictions_tsv, args.classifier)
    table = build_plotting_table(predictions, class_order, label_counts)
    validate_design(table, label_counts, metadata)

    previous_table_status = write_table(table, output_tsv, strict_existing=args.strict_existing)
    write_metadata(metadata_out, output_tsv, args.classifier, class_order, metadata)
    write_audit(
        audit_json,
        predictions_tsv=predictions_tsv,
        step07_metadata_json=step07_metadata_json,
        label_counts_tsv=label_counts_tsv,
        output_tsv=output_tsv,
        metadata_out=metadata_out,
        table=table,
        metadata=metadata,
    )

    print("Figure 2 Step07 bridge OK")
    print(f"Rows: {len(table):,}")
    print(f"Plotting table: {display_path(output_tsv)}")
    print(f"Metadata: {display_path(metadata_out)}")
    print(f"Audit JSON: {display_path(audit_json)}")
    print(f"Existing plotting table status before write: {previous_table_status}")


if __name__ == "__main__":
    main()
