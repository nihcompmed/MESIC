#!/usr/bin/env python
"""Compute the ordinary dense PCA baseline for Step04.

Input is the uncentered Step02 PubMedBERT matrix NPZ. This script reads the
`embeddings` key by default, centers the matrix across genes, and runs
`sklearn.utils.extmath.randomized_svd` with `k=50`, `seed=2023`, and
`n_iter=5` for the historical configuration.

Output is written under:

    results/step04_rosspca_sweep/pca_baseline/

The generated NPZ `pubmedbert_pca_baseline.npz` stores `genes`, `P`, `Z`,
`W`, `mean`, `singular_values`, `explained_variance`, and
`explained_variance_ratio`. Here `P` and `Z` are the centered-matrix PCA
scores. The accompanying `metadata.json` is later summarized by
`summarize_fit_metrics.py`.
"""
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import numpy as np
from sklearn.utils.extmath import randomized_svd


REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_INPUT_NPZ = (
    REPO_ROOT
    / "results"
    / "step02_pubmedbert_embedding"
    / "genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz"
)
DEFAULT_OUTBASE = REPO_ROOT / "results" / "step04_rosspca_sweep"


def report_path(value: str | Path) -> str:
    path = Path(value)
    if path.is_absolute():
        try:
            return str(path.relative_to(REPO_ROOT))
        except ValueError:
            pass
    return str(value)


def parse_args():
    ap = argparse.ArgumentParser(description="Compute ordinary dense PCA baseline for cleaned PubMedBERT M.")
    ap.add_argument("--npz", default=os.environ.get("PUBMEDBERT_NPZ", str(DEFAULT_INPUT_NPZ)))
    ap.add_argument("--embedding-key", default=os.environ.get("ROSS_EMBEDDING_KEY", "embeddings"))
    ap.add_argument("--k", type=int, default=int(os.environ.get("ROSS_K", "50")))
    ap.add_argument("--seed", type=int, default=2023)
    ap.add_argument(
        "--outdir",
        default=str(Path(os.environ.get("ROSS_OUTBASE", DEFAULT_OUTBASE)) / "pca_baseline"),
    )
    return ap.parse_args()


def main():
    t0 = time.time()
    args = parse_args()
    if not args.npz:
        raise SystemExit("--npz or PUBMEDBERT_NPZ is required")
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    z = np.load(args.npz, allow_pickle=True)
    genes = np.asarray(z["genes"]).astype(str)
    key = args.embedding_key if args.embedding_key in z.files else "raw_embeddings"
    X = np.asarray(z[key], dtype=np.float64)
    mean = X.mean(axis=0)
    Xc = X - mean

    U, singular_values, Vt = randomized_svd(
        Xc,
        n_components=args.k,
        random_state=args.seed,
        n_iter=5,
    )
    P = Xc @ Vt.T
    total_variance = float(np.square(Xc).sum())
    explained = np.square(singular_values)
    explained_ratio = explained / (total_variance + 1e-300)

    np.savez_compressed(
        outdir / "pubmedbert_pca_baseline.npz",
        genes=genes,
        P=np.asarray(P, dtype=np.float32),
        Z=np.asarray(P, dtype=np.float32),
        W=np.asarray(Vt, dtype=np.float32),
        mean=np.asarray(mean, dtype=np.float32),
        singular_values=np.asarray(singular_values, dtype=np.float32),
        explained_variance=np.asarray(explained, dtype=np.float32),
        explained_variance_ratio=np.asarray(explained_ratio, dtype=np.float32),
    )

    meta = {
        "model": "pubmedbert_clean",
        "method": "ordinary_pca",
        "embedding_path": report_path(args.npz),
        "embedding_key": key,
        "n_genes": int(X.shape[0]),
        "embedding_dim": int(X.shape[1]),
        "k": int(args.k),
        "k_source": "Step03 cleaned PubMedBERT Horn result",
        "seed": int(args.seed),
        "init": "ordinary_pca",
        "lambda_score": "",
        "lambda_ortho": "",
        "explained_variance_ratio_sum": float(explained_ratio.sum()),
        "pca_fit_elapsed_seconds": float(time.time() - t0),
    }
    with (outdir / "metadata.json").open("w") as handle:
        json.dump(meta, handle, indent=2)
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
