#!/usr/bin/env python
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
    ap = argparse.ArgumentParser(description="Fit RossPCA on cleaned n21788 PubMedBERT embeddings.")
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
