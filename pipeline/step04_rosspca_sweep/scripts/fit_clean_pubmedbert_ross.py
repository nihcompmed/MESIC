#!/usr/bin/env python
"""Fit one Step04 RossPCA sparse-projection model for a manifest row.

Naming note: `ross`, `RossPCA`, `rosspca`, and the vendored Python module name
`ross_proj`/`ROSS-Proj` are repository aliases for the same Step04
sparse-projection PCA method; they are not separate algorithms in this
pipeline. The manuscript describes this estimator generically as a sparse
PCA-like method because the standalone ROSS-PCA method manuscript was under
review at the time of submission.

Input is the uncentered Step02 PubMedBERT matrix NPZ:

    results/step02_pubmedbert_embedding/
    genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz

The script reads the `embeddings` key by default, calls the vendored
`ross_proj.fit_projection` implementation, and passes the uncentered matrix to
that estimator. The estimator centers internally and returns the feature mean,
loadings `W`, and coordinate matrix `Z`.

For the historical sweep, this script is run once for each of the 404 rows in
`results/step04_rosspca_sweep/manifest/rosspca_run_manifest.tsv`. Shared
defaults are `k=50`, `lambda_ortho=0.1`, `total_steps=5000`, and
`subsample_fraction=0.05`; `lambda_score`, `init`, and `seed` come from the
manifest row.

Per-fit output is written to `results/step04_rosspca_sweep/fits/<fit_tag>/`.
The generated NPZ `pubmedbert_ross_p.npz` stores `genes`, `P`, `Z`, `W`, and
`mean`. For the historical dimensions, `P` and `Z` are 21,788 x 50, `W` is
50 x 768, and `mean` is length 768. `P` is the same coordinate matrix as `Z` in
this export.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np


STEP_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_INPUT_NPZ = (
    REPO_ROOT
    / "results"
    / "step02_pubmedbert_embedding"
    / "genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz"
)
LOCAL_SRC = STEP_DIR / "code" / "src"
if LOCAL_SRC.exists():
    sys.path.insert(0, str(LOCAL_SRC))

from ross_proj.fit import fit_projection


def report_path(value: str | Path) -> str:
    path = Path(value)
    if path.is_absolute():
        try:
            return str(path.relative_to(REPO_ROOT))
        except ValueError:
            pass
    return str(value)


def parse_args():
    ap = argparse.ArgumentParser(description="Fit Step04 RossPCA on cleaned n21788 PubMedBERT embeddings.")
    ap.add_argument("--npz", default=os.environ.get("PUBMEDBERT_NPZ", str(DEFAULT_INPUT_NPZ)))
    ap.add_argument("--embedding-key", default=os.environ.get("ROSS_EMBEDDING_KEY", "embeddings"))
    ap.add_argument("--k", type=int, default=int(os.environ.get("ROSS_K", "50")))
    ap.add_argument("--seed", type=int, default=2023)
    ap.add_argument("--init", default="random_normalized", choices=["pca", "random_normalized"])
    ap.add_argument("--lambda-score", type=float, required=True)
    ap.add_argument("--lambda-ortho", type=float, default=float(os.environ.get("LAMBDA_ORTHO", "0.1")))
    ap.add_argument("--total-steps", type=int, default=int(os.environ.get("TOTAL_STEPS", "5000")))
    ap.add_argument("--batch-size", type=int, default=None)
    ap.add_argument("--subsample-fraction", type=float, default=float(os.environ.get("SUBSAMPLE_FRACTION", "0.05")))
    ap.add_argument("--outdir", required=True)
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

    fit_kwargs = {
        "total_steps": args.total_steps,
        "random_state": args.seed,
        "init": args.init,
        "verbose": True,
        "log_interval": 100,
        "subsample_fraction": args.subsample_fraction,
    }
    if args.batch_size is not None:
        fit_kwargs["batch_size"] = args.batch_size

    fit = fit_projection(
        X,
        n_components=args.k,
        lambda_score=args.lambda_score,
        lambda_ortho=args.lambda_ortho,
        **fit_kwargs,
    )

    np.savez_compressed(
        outdir / "pubmedbert_ross_p.npz",
        genes=genes,
        P=np.asarray(fit.Z, dtype=np.float32),
        Z=np.asarray(fit.Z, dtype=np.float32),
        W=np.asarray(fit.W, dtype=np.float32),
        mean=np.asarray(fit.mean, dtype=np.float32),
    )

    meta = {
        "model": "pubmedbert_clean",
        "method": "rosspca",
        "embedding_path": report_path(args.npz),
        "embedding_key": key,
        "n_genes": int(X.shape[0]),
        "embedding_dim": int(X.shape[1]),
        "k": int(args.k),
        "k_source": "Step03 cleaned PubMedBERT Horn result",
        "init": args.init,
        "seed": int(args.seed),
        "lambda_score": float(args.lambda_score),
        "lambda_ortho": float(args.lambda_ortho),
        "total_steps": int(args.total_steps),
        "batch_size": args.batch_size,
        "subsample_fraction": float(args.subsample_fraction),
        "pca_recon_loss": float(fit.pca_recon_loss),
        "fit_elapsed_seconds": float(time.time() - t0),
    }
    with (outdir / "metadata.json").open("w") as handle:
        json.dump(meta, handle, indent=2)
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
