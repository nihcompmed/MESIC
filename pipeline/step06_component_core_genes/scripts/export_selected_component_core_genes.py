#!/usr/bin/env python
"""Export fixed-point participation-ratio core genes for the MESIC basis.

This Step06 script reads the selected Step05 basis NPZ, verifies that its gene
order matches the Step01 PubMedBERT input TSV, computes a fixed-point
participation-ratio core for each selected component, and writes component-core
gene tables under `results/step06_component_core_genes/`.

The script is a deterministic table exporter. It does not refit RossPCA, does
not read top-level `data/`, and does not run any Slurm or swarm job. Its only
inputs are generated upstream pipeline outputs: the Step05 selected basis, the
Step01 summary-text TSV used to define gene order, and the Step05 component
summary used for validation. It also reads the Step05 selected-basis metadata
JSON to record the selected fit tag in Step06 outputs.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
STEP01_INPUT_TSV = (
    "results/step01_ncbi_summary_pubmedbert_input/"
    "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_"
    "external-download-cleaned.tsv"
)
STEP05_OUTDIR = "results/step05_selected_basis"
STEP06_OUTDIR = "results/step06_component_core_genes"


def default_path(env_name: str, relative: str) -> Path:
    value = os.environ.get(env_name)
    return Path(value) if value else ROOT / relative


def parse_args():
    ap = argparse.ArgumentParser(
        description="Export fixed-point PR core genes from the selected cleaned PubMedBERT/RossPCA P matrix."
    )
    ap.add_argument(
        "--basis-npz",
        default=str(
            default_path(
                "SELECTED_BASIS_NPZ",
                f"{STEP05_OUTDIR}/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz",
            )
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
        "--component-summary",
        default=str(
            default_path(
                "SELECTED_COMPONENT_SUMMARY_TSV",
                f"{STEP05_OUTDIR}/selected_component_summary.tsv",
            )
        ),
    )
    ap.add_argument(
        "--selected-metadata",
        default=str(
            default_path(
                "SELECTED_BASIS_METADATA_JSON",
                f"{STEP05_OUTDIR}/selected_basis_metadata.json",
            )
        ),
    )
    ap.add_argument(
        "--outdir",
        default=str(default_path("COMPONENT_CORE_OUTBASE", STEP06_OUTDIR)),
    )
    ap.add_argument("--max-iter", type=int, default=1000)
    ap.add_argument("--top-preview", type=int, default=20)
    return ap.parse_args()


def repo_path(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)


def write_tsv(path: Path, rows: list[dict], fieldnames: list[str] | None = None):
    rows = list(rows)
    if not rows:
        raise ValueError(f"No rows to write for {path}")
    if fieldnames is None:
        columns: list[str] = []
        for row in rows:
            for key in row:
                if key not in columns:
                    columns.append(key)
    else:
        columns = list(fieldnames)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def read_selected_fit_tag(metadata_path: Path, basis_npz: Path) -> str:
    if metadata_path.exists():
        metadata = json.loads(metadata_path.read_text())
        value = str(metadata.get("selected_fit_tag", "")).strip()
        if value:
            return value
    name = basis_npz.name
    suffix = "_pubmedbert_ross_p.npz"
    if name.endswith(suffix):
        return name[: -len(suffix)]
    return "selected"


def iterpr_counts_and_energy(P: np.ndarray, max_iter: int):
    P = np.asarray(P, dtype=np.float32)
    n_genes, n_components = P.shape
    sq = np.square(P.astype(np.float64, copy=False))
    sorted_sq = np.sort(sq, axis=0)[::-1, :]
    csum = np.cumsum(sorted_sq, axis=0)
    csum2 = np.cumsum(np.square(sorted_sq), axis=0)
    total_energy = csum[-1, :]
    dense_pr = np.square(total_energy) / (csum2[-1, :] + 1e-300)

    k = np.clip(np.rint(dense_pr).astype(np.int64), 1, n_genes)
    converged = np.zeros(n_components, dtype=bool)
    n_steps = np.zeros(n_components, dtype=np.int64)
    component_index = np.arange(n_components)
    for step in range(1, max_iter + 1):
        idx = k - 1
        pr_at_k = np.square(csum[idx, component_index]) / (
            csum2[idx, component_index] + 1e-300
        )
        next_k = np.clip(np.rint(pr_at_k).astype(np.int64), 1, n_genes)
        newly_converged = (~converged) & (next_k == k)
        n_steps[newly_converged] = step
        converged |= newly_converged
        k = next_k
        if bool(converged.all()):
            break

    n_steps[~converged] = max_iter
    selected_energy = csum[k - 1, component_index]
    energy_retained = selected_energy / (total_energy + 1e-300)
    return dense_pr, k, energy_retained, n_steps, converged


def ordered_indices_by_abs_score(scores: np.ndarray) -> np.ndarray:
    # Stable sorting preserves input gene order for exact ties, which can occur
    # when multiple genes have identical summary text and therefore identical rows.
    return np.argsort(-np.abs(scores), kind="mergesort")


def sign_label(value: float) -> str:
    if value > 0:
        return "positive"
    if value < 0:
        return "negative"
    return "zero"


def validate_gene_order(genes: np.ndarray, input_tsv: Path, gene_column: str) -> None:
    df = pd.read_csv(input_tsv, sep="\t", dtype=str).fillna("")
    if gene_column not in df.columns:
        raise SystemExit(f"Missing gene column {gene_column!r} in {input_tsv}")
    input_genes = df[gene_column].astype(str).to_numpy()
    if not np.array_equal(genes, input_genes):
        raise SystemExit("Selected basis gene order does not match cleaned input TSV.")


def validate_against_component_summary(
    component_summary_path: Path,
    simple_rows: list[dict],
    fit_tag: str,
) -> dict:
    if not component_summary_path.exists():
        return {
            "component_summary_tsv": repo_path(component_summary_path),
            "component_summary_validation": "skipped_missing_file",
        }

    observed = pd.DataFrame(simple_rows)
    expected = pd.read_csv(component_summary_path, sep="\t")
    expected = expected[expected["component"].astype(int).between(0, len(simple_rows) - 1)]
    if len(expected) != len(simple_rows):
        raise SystemExit(
            f"Expected {len(simple_rows)} component rows in {component_summary_path}, found {len(expected)}"
        )

    merged = observed.merge(
        expected[["component", "iter_pr_count", "iter_energy_retained", "iter_steps", "iter_converged"]],
        left_on="component_0based",
        right_on="component",
        how="left",
        validate="one_to_one",
    )
    count_match = (
        merged["iterpr_gene_count"].astype(int).to_numpy()
        == merged["iter_pr_count"].astype(int).to_numpy()
    )
    step_match = (
        merged["iterpr_steps"].astype(int).to_numpy()
        == merged["iter_steps"].astype(int).to_numpy()
    )
    conv_match = (
        merged["iterpr_converged"].astype(int).to_numpy()
        == merged["iter_converged"].astype(int).to_numpy()
    )
    energy_delta = np.abs(
        merged["iterpr_retained_energy"].astype(float).to_numpy()
        - merged["iter_energy_retained"].astype(float).to_numpy()
    )
    if not (bool(count_match.all()) and bool(step_match.all()) and bool(conv_match.all())):
        bad = merged.loc[~(count_match & step_match & conv_match), "component_1based"].tolist()
        raise SystemExit(f"Step06 iterPR metadata disagrees with Step04 summary for components: {bad}")
    if float(energy_delta.max()) > 1e-10:
        raise SystemExit(
            f"Step06 retained energy disagrees with Step04 summary; max abs delta={energy_delta.max()}"
        )
    return {
        "component_summary_tsv": repo_path(component_summary_path),
        "component_summary_validation": "matched",
        "validated_fit_tag": fit_tag,
        "max_abs_iterpr_energy_delta_vs_step04": float(energy_delta.max()),
    }


def main():
    args = parse_args()
    basis_npz = Path(args.basis_npz)
    input_tsv = Path(args.input_tsv)
    component_summary_path = Path(args.component_summary)
    selected_metadata_path = Path(args.selected_metadata)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    z = np.load(basis_npz, allow_pickle=False)
    if "genes" not in z.files:
        raise SystemExit(f"{basis_npz} is missing genes")
    if "P" not in z.files and "Z" not in z.files:
        raise SystemExit(f"{basis_npz} is missing P/Z")
    genes = np.asarray(z["genes"]).astype(str)
    P = np.asarray(z["P"] if "P" in z.files else z["Z"], dtype=np.float32)
    if P.ndim != 2:
        raise SystemExit(f"Expected a 2D P matrix, got shape {P.shape}")
    if P.shape[0] != len(genes):
        raise SystemExit(f"P row count {P.shape[0]} does not match genes {len(genes)}")
    validate_gene_order(genes, input_tsv, args.gene_column)

    fit_tag = read_selected_fit_tag(selected_metadata_path, basis_npz)
    dense_pr, counts, energies, steps, converged = iterpr_counts_and_energy(P, args.max_iter)
    n_genes, n_components = P.shape

    simple_rows: list[dict] = []
    summary_rows: list[dict] = []
    long_rows: list[dict] = []
    preview_rows: list[dict] = []
    component_core_gene_lists: list[list[str]] = []
    membership = np.zeros((n_genes, n_components), dtype=bool)

    for component in range(n_components):
        scores = P[:, component].astype(np.float64, copy=False)
        sq = np.square(scores)
        total_energy = float(sq.sum())
        order = ordered_indices_by_abs_score(scores)
        selected = order[: int(counts[component])]
        membership[selected, component] = True
        selected_scores = scores[selected]
        selected_sq = sq[selected]
        selected_genes = genes[selected]
        component_core_gene_lists.append(selected_genes.tolist())
        cumulative = np.cumsum(selected_sq)
        pos_energy = float(selected_sq[selected_scores > 0].sum())
        neg_energy = float(selected_sq[selected_scores < 0].sum())
        zero_energy = float(selected_sq[selected_scores == 0].sum())

        gene_symbols = ",".join(selected_genes.tolist())
        simple_rows.append(
            {
                "component_0based": component,
                "component_1based": component + 1,
                "iterpr_gene_count": int(counts[component]),
                "iterpr_retained_energy": float(energies[component]),
                "iterpr_steps": int(steps[component]),
                "iterpr_converged": int(converged[component]),
                "gene_symbols": gene_symbols,
            }
        )
        summary_rows.append(
            {
                "fit_tag": fit_tag,
                "component_0based": component,
                "component_1based": component + 1,
                "component_code": f"C{component + 1:02d}",
                "iterpr_gene_count": int(counts[component]),
                "iterpr_retained_energy": float(energies[component]),
                "iterpr_steps": int(steps[component]),
                "iterpr_converged": int(converged[component]),
                "dense_pr": float(dense_pr[component]),
                "n_positive_core_genes": int(np.sum(selected_scores > 0)),
                "n_negative_core_genes": int(np.sum(selected_scores < 0)),
                "n_zero_core_genes": int(np.sum(selected_scores == 0)),
                "positive_core_energy_fraction_of_core": pos_energy / (float(selected_sq.sum()) + 1e-300),
                "negative_core_energy_fraction_of_core": neg_energy / (float(selected_sq.sum()) + 1e-300),
                "zero_core_energy_fraction_of_core": zero_energy / (float(selected_sq.sum()) + 1e-300),
                "positive_core_energy_fraction_of_component": pos_energy / (total_energy + 1e-300),
                "negative_core_energy_fraction_of_component": neg_energy / (total_energy + 1e-300),
                "core_abs_score_min": float(np.min(np.abs(selected_scores))) if len(selected_scores) else 0.0,
                "core_abs_score_max": float(np.max(np.abs(selected_scores))) if len(selected_scores) else 0.0,
                "top_gene_symbols": ",".join(selected_genes[: args.top_preview].tolist()),
            }
        )

        for rank, gene_index in enumerate(selected.tolist(), start=1):
            row = {
                "fit_tag": fit_tag,
                "component_0based": component,
                "component_1based": component + 1,
                "component_code": f"C{component + 1:02d}",
                "iterpr_rank": rank,
                "gene_index_0based": int(gene_index),
                "gene_symbol": str(genes[gene_index]),
                "score": float(scores[gene_index]),
                "abs_score": float(abs(scores[gene_index])),
                "score_sign": sign_label(float(scores[gene_index])),
                "score_squared": float(sq[gene_index]),
                "score_energy_fraction_of_component": float(sq[gene_index] / (total_energy + 1e-300)),
                "cumulative_energy_fraction_of_component": float(
                    cumulative[rank - 1] / (total_energy + 1e-300)
                ),
            }
            long_rows.append(row)
            if rank <= args.top_preview:
                preview_rows.append(row)

    wide_columns = [f"C{component + 1:02d}" for component in range(n_components)]
    max_core_count = max(len(gene_list) for gene_list in component_core_gene_lists)
    wide_rows = [
        {
            component_code: component_core_gene_lists[component][rank]
            if rank < len(component_core_gene_lists[component])
            else ""
            for component, component_code in enumerate(wide_columns)
        }
        for rank in range(max_core_count)
    ]

    simple_path = outdir / "selected_component_iterpr_gene_sets_simple.tsv"
    gmt_path = outdir / "selected_component_iterpr_gene_sets_simple.gmt"
    summary_path = outdir / "selected_component_core_gene_summary.tsv"
    long_path = outdir / "selected_component_core_genes_long.tsv"
    wide_path = outdir / "selected_component_core_genes_wide.tsv"
    preview_path = outdir / f"selected_component_core_genes_top{args.top_preview}_preview.tsv"
    background_path = outdir / "selected_n21788_modeled_gene_background.txt"
    metadata_path = outdir / "step06_component_core_genes_metadata.json"

    write_tsv(simple_path, simple_rows)
    write_tsv(summary_path, summary_rows)
    write_tsv(long_path, long_rows)
    write_tsv(wide_path, wide_rows, fieldnames=wide_columns)
    write_tsv(preview_path, preview_rows)
    background_path.write_text("\n".join(genes.tolist()) + "\n")
    with gmt_path.open("w") as handle:
        for row in simple_rows:
            component_code = f"C{int(row['component_1based']):02d}"
            genes_for_component = row["gene_symbols"].split(",") if row["gene_symbols"] else []
            handle.write(
                "\t".join(
                    [
                        component_code,
                        f"fixed-point PR core for {fit_tag} component {component_code}",
                        *genes_for_component,
                    ]
                )
                + "\n"
            )

    fit_specific_simple = outdir / f"{fit_tag}_component_iterpr_gene_sets_simple.tsv"
    fit_specific_gmt = outdir / f"{fit_tag}_component_iterpr_gene_sets_simple.gmt"
    write_tsv(fit_specific_simple, simple_rows)
    fit_specific_gmt.write_text(gmt_path.read_text())

    comps_per_gene = membership.sum(axis=1)
    validation = validate_against_component_summary(component_summary_path, simple_rows, fit_tag)
    metadata = {
        "step": "06_component_core_genes",
        "purpose": "Fixed-point PR core genes for each selected P component.",
        "basis_npz": repo_path(basis_npz),
        "input_tsv": repo_path(input_tsv),
        "gene_column": args.gene_column,
        "fit_tag": fit_tag,
        "score_matrix_key": "P" if "P" in z.files else "Z",
        "n_genes": int(n_genes),
        "n_components": int(n_components),
        "max_iter": int(args.max_iter),
        "iterpr_definition": (
            "For each component, square scores, sort genes by descending absolute score, "
            "start with round(dense PR), and iterate k <- round(PR of the top-k squared "
            "scores) until k is unchanged."
        ),
        "tie_breaking": "Stable sort by descending absolute score; exact ties retain input gene order.",
        "n_unique_core_genes": int(np.sum(comps_per_gene > 0)),
        "n_core_gene_rows": int(membership.sum()),
        "n_genes_in_multiple_component_cores": int(np.sum(comps_per_gene > 1)),
        "mean_components_per_core_gene": float(comps_per_gene[comps_per_gene > 0].mean())
        if np.any(comps_per_gene > 0)
        else 0.0,
        "max_components_per_gene": int(comps_per_gene.max()) if len(comps_per_gene) else 0,
        "component_core_count_min": int(counts.min()),
        "component_core_count_median": float(np.median(counts)),
        "component_core_count_max": int(counts.max()),
        "component_retained_energy_min": float(energies.min()),
        "component_retained_energy_median": float(np.median(energies)),
        "component_retained_energy_max": float(energies.max()),
        "outputs": {
            "simple_tsv": repo_path(simple_path),
            "simple_gmt": repo_path(gmt_path),
            "fit_specific_simple_tsv": repo_path(fit_specific_simple),
            "fit_specific_simple_gmt": repo_path(fit_specific_gmt),
            "summary_tsv": repo_path(summary_path),
            "long_tsv": repo_path(long_path),
            "wide_tsv": repo_path(wide_path),
            "preview_tsv": repo_path(preview_path),
            "background_txt": repo_path(background_path),
        },
        **validation,
    }
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
