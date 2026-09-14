#!/usr/bin/env python
"""Compute one Step03 Horn parallel-analysis chunk.

Input is the uncentered Step02 PubMedBERT matrix:

    results/step02_pubmedbert_embedding/
    genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz

The script reads the `embeddings` key by default, centers the matrix across
genes, computes the real eigenvalue spectrum as squared singular values, and
then computes null spectra from independently coordinate-permuted matrices.
The Slurm array grid is controlled by `--chunk-id`, `--n-chunks`, and
`--n-perm`; this chunk handles permutation IDs satisfying
`perm_id % n_chunks == chunk_id`.

For the historical run, `n_chunks=20`, `n_perm=200`, and `seed=2023`, giving
10 null permutations per chunk. Output chunk NPZ files are written under:

    results/step03_horn_parallel_analysis/chunks/

Each chunk NPZ stores `real_eigs`, `null_eigs`, `perm_ids`, `genes`, and run
metadata. The final `k` is selected later by `collect_horn.py`.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_INPUT_NPZ = (
    REPO_ROOT
    / "results"
    / "step02_pubmedbert_embedding"
    / "genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz"
)
DEFAULT_OUTBASE = REPO_ROOT / "results" / "step03_horn_parallel_analysis"
RESULT_PREFIX = "pubmedbert_clean_n21788_horn"


def eigenvalues(Xc):
    s = np.linalg.svd(np.asarray(Xc, dtype=np.float64), compute_uv=False)
    return s ** 2


def permute_columns(X, rng):
    idx = np.argsort(rng.random(X.shape), axis=0)
    return np.take_along_axis(X, idx, axis=0)


def parse_args():
    ap = argparse.ArgumentParser(
        description="Compute one Horn parallel-analysis chunk for cleaned PubMedBERT M."
    )
    ap.add_argument("--npz", default=os.environ.get("PUBMEDBERT_NPZ", str(DEFAULT_INPUT_NPZ)))
    ap.add_argument("--embedding-key", default=os.environ.get("HORN_EMBEDDING_KEY", "embeddings"))
    ap.add_argument("--chunk-id", type=int, required=True)
    ap.add_argument("--n-chunks", type=int, default=int(os.environ.get("HORN_N_CHUNKS", "20")))
    ap.add_argument("--n-perm", type=int, default=int(os.environ.get("HORN_N_PERM", "200")))
    ap.add_argument("--seed", type=int, default=int(os.environ.get("HORN_SEED", "2023")))
    ap.add_argument("--outbase", default=os.environ.get("HORN_OUTBASE", str(DEFAULT_OUTBASE)))
    return ap.parse_args()


def main():
    args = parse_args()
    if not args.npz or not args.outbase:
        raise SystemExit(
            "Missing PUBMEDBERT_NPZ/HORN_OUTBASE. Source step03_env.sh or pass arguments."
        )
    if not Path(args.npz).exists():
        raise SystemExit(f"Missing Step02 PubMedBERT M NPZ: {args.npz}")
    if args.chunk_id < 0 or args.chunk_id >= args.n_chunks:
        raise SystemExit(f"chunk-id must be in [0, {args.n_chunks}), got {args.chunk_id}")

    outbase = Path(args.outbase)
    chunk_dir = outbase / "chunks"
    chunk_dir.mkdir(parents=True, exist_ok=True)

    z = np.load(args.npz, allow_pickle=True)
    genes = np.asarray(z["genes"]).astype(str)
    key = args.embedding_key if args.embedding_key in z.files else "raw_embeddings"
    X = np.asarray(z[key], dtype=np.float64)
    Xc = X - X.mean(axis=0)
    real = eigenvalues(Xc)

    perm_ids = [p for p in range(args.n_perm) if p % args.n_chunks == args.chunk_id]
    null = np.empty((len(perm_ids), real.size), dtype=np.float64)
    for row, perm_id in enumerate(perm_ids):
        rng = np.random.default_rng(args.seed + perm_id)
        Xp = permute_columns(X, rng)
        Xpc = Xp - Xp.mean(axis=0)
        null[row] = eigenvalues(Xpc)

    out = chunk_dir / f"{RESULT_PREFIX}_chunk{args.chunk_id:03d}of{args.n_chunks:03d}.npz"
    np.savez_compressed(
        out,
        model="pubmedbert_clean",
        genes=genes,
        real_eigs=real,
        null_eigs=null,
        perm_ids=np.asarray(perm_ids, dtype=np.int64),
        chunk_id=args.chunk_id,
        n_chunks=args.n_chunks,
        n_perm=args.n_perm,
        seed=args.seed,
        embedding_path=str(args.npz),
        embedding_key=key,
    )

    meta = {
        "model": "pubmedbert_clean",
        "chunk_id": int(args.chunk_id),
        "n_chunks": int(args.n_chunks),
        "n_perm_total": int(args.n_perm),
        "n_perm_in_chunk": int(len(perm_ids)),
        "perm_ids": perm_ids,
        "shape": list(X.shape),
        "embedding_path": str(args.npz),
        "embedding_key": key,
        "out": str(out),
    }
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
