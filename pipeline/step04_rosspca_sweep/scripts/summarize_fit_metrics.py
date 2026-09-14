#!/usr/bin/env python
"""Summarize one Step04 fit into selection metrics.

Input is one generated fit directory containing a RossPCA/sparse-projection or
ordinary PCA NPZ. The script reads coordinate matrix `Z` if present, otherwise
`P`, and reads loading matrix `W`.

For each component it computes:

* one-time participation ratio of the full component-coordinate vector;
* rounded one-time PR core size;
* fixed-point PR core size after sorting squared coordinates;
* retained squared-coordinate fraction in that fixed-point core;
* fixed-point iteration diagnostics.

Across components it writes median/mean/min/max/quartile summaries and
row-normalized `W` orthogonality diagnostics. Outputs are:

    lambda_sweep_metrics.json
    lambda_sweep_metrics.tsv
    component_summary.tsv

These files are generated per fit under `results/step04_rosspca_sweep/fits/`
or `results/step04_rosspca_sweep/pca_baseline/`; `collect_ross_sweep.py`
combines them into generated Step04 summary tables.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[3]


def report_path(value: str | Path) -> str:
    path = Path(value)
    if path.is_absolute():
        try:
            return str(path.relative_to(REPO_ROOT))
        except ValueError:
            pass
    text = str(value)
    if "redopipeline/results/04_rosspca_sweep/" in text:
        return "results/step04_rosspca_sweep/" + text.split(
            "redopipeline/results/04_rosspca_sweep/", 1
        )[1]
    if "redopipeline/results/01_pubmedbert_m/" in text:
        return "results/step02_pubmedbert_embedding/" + text.split(
            "redopipeline/results/01_pubmedbert_m/", 1
        )[1]
    return text


def participation_ratio(Z):
    Z = np.asarray(Z, dtype=np.float64)
    z2 = np.square(Z).sum(axis=0)
    z4 = np.square(np.square(Z)).sum(axis=0)
    return z2 ** 2 / (z4 + 1e-300)


def iterpr_counts_and_energy(P, max_iter=1000):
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
        pr_at_k = np.square(csum[idx, component_index]) / (csum2[idx, component_index] + 1e-300)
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


def w_orthonormality(W):
    W = np.asarray(W, dtype=np.float64)
    row_norm = np.sqrt(np.square(W).sum(axis=1, keepdims=True) + 1e-300)
    Wn = W / row_norm
    gram = Wn @ Wn.T
    ident = np.eye(gram.shape[0])
    diff = gram - ident
    off = diff.copy()
    np.fill_diagonal(off, 0.0)
    return {
        "w_gram_fro_error": float(np.linalg.norm(diff, ord="fro")),
        "w_gram_fro_error_per_component": float(np.linalg.norm(diff, ord="fro") / np.sqrt(W.shape[0])),
        "w_ortho_mean_squared_error": float(np.mean(np.square(diff))),
        "w_max_abs_offdiag": float(np.max(np.abs(off))) if off.size else 0.0,
        "w_mean_abs_offdiag": float(np.sum(np.abs(off)) / max(off.size - W.shape[0], 1)),
    }


def size_summary(values, prefix):
    values = np.asarray(values)
    return {
        f"{prefix}_mean": float(values.mean()),
        f"{prefix}_median": float(np.median(values)),
        f"{prefix}_min": float(values.min()),
        f"{prefix}_max": float(values.max()),
        f"{prefix}_q25": float(np.percentile(values, 25)),
        f"{prefix}_q75": float(np.percentile(values, 75)),
    }


def write_tsv(rows, path):
    rows = list(rows)
    if not rows:
        return
    columns = []
    for row in rows:
        for key in row:
            if key not in columns:
                columns.append(key)
    with Path(path).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def parse_args():
    ap = argparse.ArgumentParser(description="Summarize PR, iterPR energy, and W orthogonality for one fit.")
    ap.add_argument("--fit-dir", required=True)
    ap.add_argument("--npz-name", default="pubmedbert_ross_p.npz")
    ap.add_argument("--model", default="pubmedbert_clean")
    ap.add_argument("--method", default=None)
    ap.add_argument("--lambda-score", type=float, default=None)
    ap.add_argument("--lambda-ortho", type=float, default=None)
    ap.add_argument("--max-iter", type=int, default=1000)
    return ap.parse_args()


def main():
    args = parse_args()
    fit_dir = Path(args.fit_dir)
    npz_path = fit_dir / args.npz_name
    if not npz_path.exists():
        raise FileNotFoundError(npz_path)

    metadata_path = fit_dir / "metadata.json"
    meta = json.loads(metadata_path.read_text()) if metadata_path.exists() else {}
    z = np.load(npz_path, allow_pickle=True)
    P = np.asarray(z["Z"] if "Z" in z.files else z["P"], dtype=np.float32)
    W = np.asarray(z["W"], dtype=np.float32)

    one_pr = participation_ratio(P)
    one_counts = np.clip(np.rint(one_pr).astype(int), 1, P.shape[0])
    dense_pr, iter_counts, energies, n_steps, converged = iterpr_counts_and_energy(P, max_iter=args.max_iter)

    row = {
        "model": args.model,
        "method": args.method or meta.get("method", ""),
        "lambda_score": args.lambda_score if args.lambda_score is not None else meta.get("lambda_score", ""),
        "lambda_ortho": args.lambda_ortho if args.lambda_ortho is not None else meta.get("lambda_ortho", ""),
        "init": meta.get("init", ""),
        "seed": meta.get("seed", ""),
        "n_genes": int(P.shape[0]),
        "k": int(P.shape[1]),
        "embedding_dim": int(W.shape[1]),
        **size_summary(one_pr, "one_time_pr"),
        **size_summary(one_counts, "one_time_pr_count"),
        **size_summary(dense_pr, "dense_pr"),
        **size_summary(iter_counts, "iter_pr_count"),
        **size_summary(energies, "iter_energy_retained"),
        **size_summary(n_steps, "iter_steps"),
        "n_iter_converged": int(np.sum(converged)),
        **w_orthonormality(W),
        "fit_dir": report_path(fit_dir),
        "npz_path": report_path(npz_path),
    }
    for key in [
        "total_steps",
        "batch_size",
        "subsample_fraction",
        "pca_recon_loss",
        "fit_elapsed_seconds",
        "embedding_path",
        "embedding_key",
        "explained_variance_ratio_sum",
        "pca_fit_elapsed_seconds",
    ]:
        if key in meta:
            if key in {"embedding_path"}:
                row[key] = report_path(meta[key])
            else:
                row[key] = meta[key]

    component_rows = []
    fit_tag = fit_dir.name
    for component in range(P.shape[1]):
        component_rows.append(
            {
                "fit_tag": fit_tag,
                "method": row["method"],
                "lambda_score": row["lambda_score"],
                "lambda_ortho": row["lambda_ortho"],
                "init": row["init"],
                "seed": row["seed"],
                "component": component,
                "one_time_pr": float(one_pr[component]),
                "one_time_pr_count": int(one_counts[component]),
                "dense_pr": float(dense_pr[component]),
                "iter_pr_count": int(iter_counts[component]),
                "iter_energy_retained": float(energies[component]),
                "iter_steps": int(n_steps[component]),
                "iter_converged": int(converged[component]),
            }
        )

    with (fit_dir / "lambda_sweep_metrics.json").open("w") as handle:
        json.dump(row, handle, indent=2)
    write_tsv([row], fit_dir / "lambda_sweep_metrics.tsv")
    write_tsv(component_rows, fit_dir / "component_summary.tsv")
    print(json.dumps(row, indent=2))


if __name__ == "__main__":
    main()
