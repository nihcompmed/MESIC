#!/usr/bin/env python
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTBASE = REPO_ROOT / "results" / "step03_horn_parallel_analysis"
DEFAULT_INPUT_NPZ = (
    REPO_ROOT
    / "results"
    / "step02_pubmedbert_embedding"
    / "genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz"
)
DEFAULT_INPUT_PATH_FOR_SUMMARY = (
    "results/step02_pubmedbert_embedding/"
    "genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz"
)
RESULT_PREFIX = "pubmedbert_clean_n21788_horn"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_args():
    ap = argparse.ArgumentParser(
        description="Collect cleaned PubMedBERT Horn chunks and select k."
    )
    ap.add_argument("--indir", default=None)
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--outbase", default=os.environ.get("HORN_OUTBASE", str(DEFAULT_OUTBASE)))
    ap.add_argument(
        "--percentile",
        type=float,
        default=float(os.environ.get("HORN_PERCENTILE", "95")),
    )
    ap.add_argument(
        "--expected-n-perm",
        type=int,
        default=int(os.environ.get("HORN_N_PERM", "200")),
    )
    ap.add_argument(
        "--expected-n-chunks",
        type=int,
        default=int(os.environ.get("HORN_N_CHUNKS", "20")),
    )
    ap.add_argument("--input-npz", default=os.environ.get("PUBMEDBERT_NPZ", str(DEFAULT_INPUT_NPZ)))
    ap.add_argument(
        "--embedding-path-for-summary",
        default=os.environ.get("HORN_SUMMARY_INPUT_PATH", DEFAULT_INPUT_PATH_FOR_SUMMARY),
        help="Path string recorded in the result JSON/TSV for the Step02 M input.",
    )
    return ap.parse_args()


def main():
    args = parse_args()
    if not args.outbase and (not args.indir or not args.outdir):
        raise SystemExit(
            "Missing HORN_OUTBASE. Source step03_env.sh or pass --indir/--outdir."
        )

    outbase = Path(args.outbase) if args.outbase else None
    indir = Path(args.indir) if args.indir else outbase / "chunks"
    outdir = Path(args.outdir) if args.outdir else outbase / "summary"
    outdir.mkdir(parents=True, exist_ok=True)

    files = sorted(indir.glob(f"{RESULT_PREFIX}_chunk*.npz"))
    if not files:
        raise SystemExit(f"No Horn chunks found in {indir}")
    if len(files) != args.expected_n_chunks:
        raise SystemExit(
            f"Found {len(files)} Horn chunks in {indir}; expected {args.expected_n_chunks}."
        )

    real = None
    null_parts = []
    perm_ids = []
    embedding_path = None
    embedding_key = None
    seed = None
    for path in files:
        z = np.load(path, allow_pickle=True)
        this_real = z["real_eigs"]
        if real is None:
            real = this_real
            embedding_path = str(z["embedding_path"]) if "embedding_path" in z.files else ""
            embedding_key = str(z["embedding_key"]) if "embedding_key" in z.files else ""
            seed = int(z["seed"]) if "seed" in z.files else None
        elif not np.allclose(real, this_real):
            raise ValueError(f"Real eigenvalues differ in {path}")
        null_parts.append(z["null_eigs"])
        perm_ids.extend(z["perm_ids"].astype(int).tolist())

    null = np.concatenate(null_parts, axis=0)
    order = np.argsort(perm_ids)
    null = null[order]
    perm_ids = np.asarray(perm_ids, dtype=np.int64)[order]
    expected_perm_ids = np.arange(args.expected_n_perm, dtype=np.int64)
    if not np.array_equal(perm_ids, expected_perm_ids):
        raise SystemExit(
            f"Permutation IDs are incomplete or duplicated. "
            f"Found {len(perm_ids)} IDs from {perm_ids.min() if len(perm_ids) else 'NA'} "
            f"to {perm_ids.max() if len(perm_ids) else 'NA'}; expected 0..{args.expected_n_perm - 1}."
        )

    null_pct = np.percentile(null, args.percentile, axis=0)
    null_mean = null.mean(axis=0)

    below = np.where(real <= null_pct)[0]
    k_cross = int(below[0]) if below.size else int(real.size)
    k_count = int(np.sum(real > null_pct))
    below_mean = np.where(real <= null_mean)[0]
    k_mean = int(below_mean[0]) if below_mean.size else int(real.size)

    cum = np.cumsum(real) / real.sum()
    d80 = int(np.searchsorted(cum, 0.80) + 1)
    d90 = int(np.searchsorted(cum, 0.90) + 1)
    ve_k = float(np.sum(real[:k_cross]) / real.sum())

    input_npz = Path(args.input_npz)
    input_npz_sha256 = sha256_file(input_npz) if input_npz.exists() else ""

    np.savez_compressed(
        outdir / f"{RESULT_PREFIX}_result.npz",
        real_eigs=real,
        null_eigs=null,
        null_percentile=null_pct,
        null_mean=null_mean,
        perm_ids=perm_ids,
    )
    result = {
        "model": "pubmedbert_clean",
        "embedding_path": args.embedding_path_for_summary or embedding_path,
        "embedding_key": embedding_key,
        "input_npz_sha256": input_npz_sha256,
        "n_chunks_found": int(len(files)),
        "n_perm": int(null.shape[0]),
        "seed": seed,
        "percentile": float(args.percentile),
        "k": k_cross,
        "k_cross": k_cross,
        "k_count": k_count,
        "k_mean": k_mean,
        "d80": d80,
        "d90": d90,
        "variance_explained_by_horn_k": ve_k,
    }
    with (outdir / f"{RESULT_PREFIX}_result.json").open("w") as f:
        json.dump(result, f, indent=2)
    with (outdir / f"{RESULT_PREFIX}_result.tsv").open("w") as f:
        keys = list(result.keys())
        f.write("\t".join(keys) + "\n")
        f.write("\t".join(str(result[k]) for k in keys) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
