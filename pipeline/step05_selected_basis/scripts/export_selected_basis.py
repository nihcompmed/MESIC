#!/usr/bin/env python
"""Export the selected Step04 RossPCA fit as the canonical Step05 basis.

Step05 does not fit a model. It reads the generated Step04 model-selection
table, applies the documented `auto_upper_left` selection rule by default,
copies the selected Step04 RossPCA NPZ to a canonical Step05 filename, and
copies the selected fit metadata/metrics with repository-relative paths.

Required generated upstream inputs:

    results/step04_rosspca_sweep/summary/combined_model_selection_points.tsv
    results/step04_rosspca_sweep/fits/<selected_fit_tag>/pubmedbert_ross_p.npz
    results/step01_ncbi_summary_pubmedbert_input/
    n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv

No top-level `data/` input or Supplemental Data file is read directly by this
step. Supplemental Data enters earlier when Step01 materializes the PubMedBERT
input TSV.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_SELECTED_FIT_TAG = "auto_upper_left"
PLOT_X_MIN = 14.5
PLOT_X_MAX = 27.5
PLOT_Y_MIN = 0.013
PLOT_Y_MAX = 0.056
STEP01_INPUT_TSV = (
    "results/step01_ncbi_summary_pubmedbert_input/"
    "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_"
    "external-download-cleaned.tsv"
)
STEP04_OUTBASE = "results/step04_rosspca_sweep"
STEP05_OUTDIR = "results/step05_selected_basis"
STEP04_SELECTION_POINTS = "summary/combined_model_selection_points.tsv"
DEFAULT_SELECTION_RATIONALE = (
    "Most top-left random-initialized RossPCA fit, defined as the smallest "
    "Euclidean distance to the upper-left corner after normalizing by the "
    "model-selection plot axes."
)


def default_path(env_name: str, relative: str) -> Path:
    value = os.environ.get(env_name)
    return Path(value) if value else ROOT / relative


def parse_args():
    ap = argparse.ArgumentParser(description="Export the selected cleaned PubMedBERT/RossPCA basis.")
    ap.add_argument("--selected-fit-tag", default=os.environ.get("SELECTED_FIT_TAG", DEFAULT_SELECTED_FIT_TAG))
    ap.add_argument(
        "--selection-points-tsv",
        default=os.environ.get("SELECTION_POINTS_TSV", ""),
        help=(
            "Generated Step04 combined model-selection table. If omitted, the "
            "script uses SOURCE_OUTBASE/summary/combined_model_selection_points.tsv "
            "when --source-outbase is provided, otherwise the local Step04 results path."
        ),
    )
    ap.add_argument(
        "--input-tsv",
        default=str(
            default_path(
                "INPUT_TSV",
                STEP01_INPUT_TSV,
            )
        ),
    )
    ap.add_argument("--gene-column", default=os.environ.get("GENE_COLUMN", "gene_name"))
    ap.add_argument(
        "--source-outbase",
        default=os.environ.get("STEP04_SOURCE_OUTBASE", ""),
        help=(
            "Optional Step04 result root used to find generated Step04 selection "
            "tables and fit directories stored outside this checkout. Metadata is "
            "still written with public repo-relative Step04 paths."
        ),
    )
    ap.add_argument("--outdir", default=str(ROOT / STEP05_OUTDIR))
    ap.add_argument(
        "--canonical-npz-name",
        default="genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz",
    )
    ap.add_argument("--selection-rationale", default=DEFAULT_SELECTION_RATIONALE)
    return ap.parse_args()


def normalize_path_string(value):
    if not isinstance(value, str):
        return value

    text = value
    prefixes = [
        "/data/duanx3/GeneSPAR/",
        "/Users/duanx3/Documents/GeneSPAR/",
    ]
    for prefix in prefixes:
        if text.startswith(prefix):
            text = text[len(prefix) :]

    replacements = [
        ("redopipeline/results/04_rosspca_sweep", STEP04_OUTBASE),
        ("results/04_rosspca_sweep", STEP04_OUTBASE),
        ("redopipeline/results/05_selected_basis", STEP05_OUTDIR),
        ("results/05_selected_basis", STEP05_OUTDIR),
        ("redopipeline/results/01_pubmedbert_m", "results/step02_pubmedbert_embedding"),
        ("results/01_pubmedbert_m", "results/step02_pubmedbert_embedding"),
        (
            "redopipeline/results/00_clean_input/"
            "n21788_geneSPAR-2026-current-summary-only_external-download-cleaned.tsv",
            STEP01_INPUT_TSV,
        ),
        (
            "results/00_clean_input/"
            "n21788_geneSPAR-2026-current-summary-only_external-download-cleaned.tsv",
            STEP01_INPUT_TSV,
        ),
        ("Step 02 cleaned PubMedBERT Horn result", "Step03 cleaned PubMedBERT Horn result"),
    ]
    for old, new in replacements:
        text = text.replace(old, new)
    return text


def normalize_object(value):
    if isinstance(value, dict):
        return {key: normalize_object(val) for key, val in value.items()}
    if isinstance(value, list):
        return [normalize_object(item) for item in value]
    return normalize_path_string(value)


def repo_path(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(ROOT).as_posix()
    except ValueError:
        return normalize_path_string(str(path))


def copy_json_normalized(source: Path, dest: Path) -> None:
    payload = json.loads(source.read_text())
    dest.write_text(json.dumps(normalize_object(payload), indent=2) + "\n")


def copy_tsv_normalized(source: Path, dest: Path) -> None:
    table = pd.read_csv(source, sep="\t", dtype=str, keep_default_na=False)
    for column in table.columns:
        table[column] = table[column].map(normalize_path_string)
    table.to_csv(dest, sep="\t", index=False)


def write_tsv(path: Path, rows: list[dict]):
    if not rows:
        return
    columns = []
    for row in rows:
        for key in row:
            if key not in columns:
                columns.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def resolve_fit_dir(outbase: Path, row: pd.Series, source_outbase: Path | None = None) -> Path:
    fit_tag = str(row["fit_tag"])
    local_fit_dir = outbase / "fits" / fit_tag
    if local_fit_dir.exists():
        return local_fit_dir

    if source_outbase is not None:
        source_fit_dir = source_outbase / "fits" / fit_tag
        if source_fit_dir.exists():
            return source_fit_dir

    fit_dir_value = str(row.get("fit_dir", ""))
    if fit_dir_value:
        fit_dir = Path(fit_dir_value)
        if fit_dir.exists():
            return fit_dir
    raise FileNotFoundError(f"Could not resolve selected fit directory for {fit_tag}")


def validate_basis(npz_path: Path, input_tsv: Path, gene_column: str):
    z = np.load(npz_path, allow_pickle=False)
    required = ["genes", "P", "Z", "W", "mean"]
    missing = [key for key in required if key not in z.files]
    if missing:
        raise SystemExit(f"Selected basis is missing required arrays: {missing}")
    genes = np.asarray(z["genes"]).astype(str)
    P = np.asarray(z["P"])
    Z = np.asarray(z["Z"])
    W = np.asarray(z["W"])
    mean = np.asarray(z["mean"])
    if P.shape != Z.shape:
        raise SystemExit(f"P and Z shapes differ: P={P.shape}, Z={Z.shape}")
    if P.shape[0] != len(genes):
        raise SystemExit(f"P row count {P.shape[0]} does not match genes {len(genes)}")
    if W.shape[0] != P.shape[1]:
        raise SystemExit(f"W component count {W.shape[0]} does not match P columns {P.shape[1]}")
    if W.shape[1] != mean.shape[0]:
        raise SystemExit(f"W embedding dimension {W.shape[1]} does not match mean {mean.shape[0]}")

    input_df = pd.read_csv(input_tsv, sep="\t", dtype=str).fillna("")
    input_genes = input_df[gene_column].astype(str).to_numpy()
    if not np.array_equal(genes, input_genes):
        raise SystemExit("Selected basis gene order does not match cleaned input TSV.")

    return {
        "n_genes": int(P.shape[0]),
        "k": int(P.shape[1]),
        "embedding_dim": int(W.shape[1]),
        "genes_dtype": str(genes.dtype),
        "P_dtype": str(P.dtype),
        "Z_dtype": str(Z.dtype),
        "W_dtype": str(W.dtype),
        "mean_dtype": str(mean.dtype),
        "W_orientation": "component_by_embedding_dimension",
    }


def add_upper_left_distance(selection_points: pd.DataFrame) -> pd.DataFrame:
    out = selection_points.copy()
    out["median_core_size"] = pd.to_numeric(out["median_core_size"], errors="coerce")
    out["median_energy_retained"] = pd.to_numeric(out["median_energy_retained"], errors="coerce")
    x_norm = (out["median_core_size"] - PLOT_X_MIN) / (PLOT_X_MAX - PLOT_X_MIN)
    y_gap_norm = (PLOT_Y_MAX - out["median_energy_retained"]) / (PLOT_Y_MAX - PLOT_Y_MIN)
    out["upper_left_distance_plot_normalized"] = np.sqrt(np.square(x_norm) + np.square(y_gap_norm))
    return out


def select_row(selection_points: pd.DataFrame, selected_fit_tag: str) -> pd.Series:
    if selected_fit_tag != "auto_upper_left":
        matches = selection_points[selection_points["fit_tag"].astype(str) == selected_fit_tag]
        if len(matches) != 1:
            raise SystemExit(f"Expected one selected row for {selected_fit_tag}, found {len(matches)}")
        return matches.iloc[0]

    candidates = selection_points[
        (selection_points["model_type"].astype(str) == "rosspca")
        & (selection_points["init"].astype(str) == "random_normalized")
    ].copy()
    candidates = candidates.dropna(subset=["upper_left_distance_plot_normalized"])
    if candidates.empty:
        raise SystemExit("No random-initialized RossPCA candidates were available for auto_upper_left selection.")
    return candidates.sort_values(
        ["upper_left_distance_plot_normalized", "median_core_size", "median_energy_retained"],
        ascending=[True, True, False],
    ).iloc[0]


def main():
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    source_outbase = Path(args.source_outbase) if args.source_outbase else None
    if args.selection_points_tsv:
        selection_points_tsv = Path(args.selection_points_tsv)
    elif source_outbase is not None:
        selection_points_tsv = source_outbase / STEP04_SELECTION_POINTS
    else:
        selection_points_tsv = ROOT / STEP04_OUTBASE / STEP04_SELECTION_POINTS
    input_tsv = Path(args.input_tsv)

    if not selection_points_tsv.exists():
        raise FileNotFoundError(
            f"Missing Step04 model-selection table: {selection_points_tsv}. "
            "Run Step04 first or pass --selection-points-tsv."
        )
    if not input_tsv.exists():
        raise FileNotFoundError(
            f"Missing Step01 gene-order TSV: {input_tsv}. Run Step01 first."
        )

    selection_points_raw = pd.read_csv(
        selection_points_tsv, sep="\t", dtype=str, keep_default_na=False
    )
    selection_points = add_upper_left_distance(selection_points_raw)
    selected_row = select_row(selection_points, args.selected_fit_tag)
    resolved_selected_fit_tag = str(selected_row["fit_tag"])

    outbase = selection_points_tsv.resolve().parents[1]
    fit_dir = resolve_fit_dir(outbase, selected_row, source_outbase=source_outbase)
    source_npz = fit_dir / "pubmedbert_ross_p.npz"
    if not source_npz.exists():
        raise FileNotFoundError(source_npz)

    canonical_npz = outdir / args.canonical_npz_name
    exact_npz = outdir / f"{resolved_selected_fit_tag}_pubmedbert_ross_p.npz"
    shutil.copy2(source_npz, canonical_npz)
    shutil.copy2(source_npz, exact_npz)

    json_copies = ["metadata.json", "lambda_sweep_metrics.json"]
    tsv_copies = ["lambda_sweep_metrics.tsv", "component_summary.tsv"]
    for filename in json_copies:
        source = fit_dir / filename
        if source.exists():
            copy_json_normalized(source, outdir / f"selected_{filename}")
    for filename in tsv_copies:
        source = fit_dir / filename
        if source.exists():
            copy_tsv_normalized(source, outdir / f"selected_{filename}")

    time_file = fit_dir / "time_v.txt"
    if time_file.exists():
        shutil.copy2(time_file, outdir / "selected_time_v.txt")

    validation = validate_basis(canonical_npz, input_tsv, args.gene_column)
    selected_dict = normalize_object(selection_points_raw.iloc[selected_row.name].to_dict())
    selected_dict["upper_left_distance_plot_normalized"] = float(
        selected_row["upper_left_distance_plot_normalized"]
    )
    audit = selection_points[
        (selection_points["model_type"].astype(str) == "rosspca")
        & (selection_points["init"].astype(str) == "random_normalized")
    ].sort_values("upper_left_distance_plot_normalized")
    for column in audit.columns:
        if audit[column].dtype == object:
            audit[column] = audit[column].map(normalize_path_string)
    audit_path = outdir / "selected_basis_upper_left_distance_audit.tsv"
    audit.to_csv(audit_path, sep="\t", index=False)
    metadata = {
        "selected_fit_tag": resolved_selected_fit_tag,
        "requested_selected_fit_tag": args.selected_fit_tag,
        "selection_rule": "auto_upper_left_random_initialized_rosspca",
        "selection_rationale": args.selection_rationale,
        "plot_axis_limits": {
            "x_min": PLOT_X_MIN,
            "x_max": PLOT_X_MAX,
            "y_min": PLOT_Y_MIN,
            "y_max": PLOT_Y_MAX,
        },
        "upper_left_distance_plot_normalized": float(
            selected_row["upper_left_distance_plot_normalized"]
        ),
        "source_fit_dir": f"{STEP04_OUTBASE}/fits/{resolved_selected_fit_tag}",
        "source_npz": f"{STEP04_OUTBASE}/fits/{resolved_selected_fit_tag}/pubmedbert_ross_p.npz",
        "canonical_npz": repo_path(canonical_npz),
        "exact_npz": repo_path(exact_npz),
        "upper_left_distance_audit_tsv": repo_path(audit_path),
        "selection_points_tsv": repo_path(selection_points_tsv),
        "input_tsv": repo_path(input_tsv),
        "gene_column": args.gene_column,
        "selected_model_selection_row": selected_dict,
        **validation,
    }
    (outdir / "selected_basis_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    write_tsv(outdir / "selected_basis_model_selection_row.tsv", [selected_dict])
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
