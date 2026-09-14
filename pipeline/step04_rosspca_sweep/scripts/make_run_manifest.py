#!/usr/bin/env python
"""Create the Step04 RossPCA sweep manifest.

This script defines the Step04 hyperparameter grid; it does not fit models.
The `rosspca` name is a repository alias for the Step04 sparse-projection PCA
method; `rosspca` and `ross_proj` refer to the same implementation in this
pipeline.
The historical repository defaults are:

    k = 50
    lambda_score = 0.01, 0.1, 0.5, 1.0
    random_normalized seeds = 1..100 for each lambda_score
    pca initialization seed = 2023 for each lambda_score

The generated manifest has 404 RossPCA rows: 400 random-normalized fits and
4 PCA-initialized fits. Rows are indexed `1..404`, and the Slurm array job uses
these `run_index` values to decide which fit to run.

Output:

    results/step04_rosspca_sweep/manifest/rosspca_run_manifest.tsv

The manifest records `run_index`, `k`, `lambda_score`, `init`, `seed`,
`fit_tag`, `outdir`, `expected_npz`, and `expected_metrics`.
"""
from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTBASE = REPO_ROOT / "results" / "step04_rosspca_sweep"


def tag_float(value: str) -> str:
    return str(value).replace("-", "m").replace(".", "p").replace("+", "").replace("e", "e")


def fit_tag(k: int, lambda_score: str, seed: int, init: str) -> str:
    return f"k{int(k)}_ls{tag_float(lambda_score)}_seed{int(seed):03d}_{init}"


def parse_seed_list(value: str) -> list[int]:
    seeds: list[int] = []
    for token in str(value).replace(",", " ").split():
        if token:
            seeds.append(int(token))
    return seeds


def parse_args():
    ap = argparse.ArgumentParser(description="Create the Step 04 RossPCA run manifest.")
    ap.add_argument("--outbase", default=os.environ.get("ROSS_OUTBASE", str(DEFAULT_OUTBASE)))
    ap.add_argument("--k", type=int, default=int(os.environ.get("ROSS_K", "50")))
    ap.add_argument("--lambda-scores", default=os.environ.get("ROSS_LAMBDA_SCORES", "0.01 0.1 0.5 1"))
    ap.add_argument("--random-seed-start", type=int, default=int(os.environ.get("ROSS_RANDOM_SEED_START", "1")))
    ap.add_argument("--random-seed-end", type=int, default=int(os.environ.get("ROSS_RANDOM_SEED_END", "100")))
    ap.add_argument("--pca-init-seeds", default=os.environ.get("ROSS_PCA_INIT_SEEDS", "2023"))
    return ap.parse_args()


def main():
    args = parse_args()
    outbase = Path(args.outbase)
    manifest_dir = outbase / "manifest"
    manifest_dir.mkdir(parents=True, exist_ok=True)
    fits_dir = Path("fits")

    lambdas = [x for x in args.lambda_scores.split() if x]
    random_seeds = list(range(args.random_seed_start, args.random_seed_end + 1))
    pca_seeds = parse_seed_list(args.pca_init_seeds)

    rows = []
    run_index = 1
    for lambda_score in lambdas:
        for seed in random_seeds:
            init = "random_normalized"
            tag = fit_tag(args.k, lambda_score, seed, init)
            outdir = fits_dir / tag
            rows.append(
                {
                    "run_index": run_index,
                    "k": args.k,
                    "lambda_score": lambda_score,
                    "init": init,
                    "seed": seed,
                    "fit_tag": tag,
                    "outdir": str(outdir),
                    "expected_npz": str(outdir / "pubmedbert_ross_p.npz"),
                    "expected_metrics": str(outdir / "lambda_sweep_metrics.json"),
                }
            )
            run_index += 1

    for lambda_score in lambdas:
        for seed in pca_seeds:
            init = "pca"
            tag = fit_tag(args.k, lambda_score, seed, init)
            outdir = fits_dir / tag
            rows.append(
                {
                    "run_index": run_index,
                    "k": args.k,
                    "lambda_score": lambda_score,
                    "init": init,
                    "seed": seed,
                    "fit_tag": tag,
                    "outdir": str(outdir),
                    "expected_npz": str(outdir / "pubmedbert_ross_p.npz"),
                    "expected_metrics": str(outdir / "lambda_sweep_metrics.json"),
                }
            )
            run_index += 1

    path = manifest_dir / "rosspca_run_manifest.tsv"
    fields = [
        "run_index",
        "k",
        "lambda_score",
        "init",
        "seed",
        "fit_tag",
        "outdir",
        "expected_npz",
        "expected_metrics",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    n_random = len(lambdas) * len(random_seeds)
    n_pca = len(lambdas) * len(pca_seeds)
    print(path)
    print(f"n_random_init_fits={n_random}")
    print(f"n_pca_init_fits={n_pca}")
    print(f"n_rosspca_fits_total={len(rows)}")


if __name__ == "__main__":
    main()
