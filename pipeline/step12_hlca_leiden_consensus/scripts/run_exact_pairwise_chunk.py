#!/usr/bin/env python
from __future__ import annotations

import argparse
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--setting-id", required=True)
    parser.add_argument("--chunk-index", type=int, required=True)
    parser.add_argument("--start-i", type=int, required=True)
    parser.add_argument("--stop-i", type=int, required=True)
    return parser.parse_args()


def comb2_sum(counts: np.ndarray) -> float:
    c = counts.astype(np.float64, copy=False)
    return float(np.sum(c * (c - 1.0) / 2.0))


def ari_dense_uint8(a: np.ndarray, b: np.ndarray, a_comb2: float, b_comb2: float, comb_n: float) -> float:
    # Cluster IDs are dense and small. The 4-bit packing is valid for these K<=12 sweeps.
    if int(a.max()) >= 16 or int(b.max()) >= 16:
        key = a.astype(np.int16, copy=False) * (int(b.max()) + 1) + b.astype(np.int16, copy=False)
        counts = np.bincount(key, minlength=(int(a.max()) + 1) * (int(b.max()) + 1))
    else:
        key = np.bitwise_or(np.left_shift(a, 4), b)
        counts = np.bincount(key, minlength=256)
    sum_comb = comb2_sum(counts)
    expected = (a_comb2 * b_comb2) / comb_n
    denom = 0.5 * (a_comb2 + b_comb2) - expected
    if denom == 0:
        return 1.0
    return float((sum_comb - expected) / denom)


def main() -> None:
    args = parse_args()
    outdir = Path(os.environ["OUTDIR"])
    labels_dir = outdir / "exact_pairwise_labels"
    chunk_dir = outdir / "exact_pairwise_chunks" / args.setting_id
    chunk_dir.mkdir(parents=True, exist_ok=True)

    out_npz = chunk_dir / f"exact_pairwise_ari__{args.setting_id}__chunk{args.chunk_index:04d}.npz"
    out_tsv = chunk_dir / f"exact_pairwise_ari__{args.setting_id}__chunk{args.chunk_index:04d}.summary.tsv"
    if os.environ.get("FORCE_RERUN", "0") != "1" and out_npz.exists() and out_tsv.exists() and out_npz.stat().st_size > 0:
        print(f"[skip] {out_npz}", flush=True)
        return

    matrix_path = labels_dir / f"labels_dense_uint8__{args.setting_id}.npy"
    stats_path = labels_dir / f"label_stats__{args.setting_id}.tsv"
    labels = np.load(matrix_path, mmap_mode="r")
    stats = pd.read_csv(stats_path, sep="\t")
    row_comb = stats["row_comb2_sum"].to_numpy(dtype=np.float64)
    n_runs, n_cells = labels.shape
    comb_n = n_cells * (n_cells - 1.0) / 2.0

    if args.start_i < 0 or args.stop_i > n_runs - 1 or args.start_i >= args.stop_i:
        raise SystemExit(f"Bad i range: start_i={args.start_i} stop_i={args.stop_i} n_runs={n_runs}")

    n_pairs = sum(n_runs - i - 1 for i in range(args.start_i, args.stop_i))
    ari = np.empty(n_pairs, dtype=np.float64)
    k = 0
    started = time.perf_counter()
    for i in range(args.start_i, args.stop_i):
        a = np.asarray(labels[i])
        for j in range(i + 1, n_runs):
            ari[k] = ari_dense_uint8(a, np.asarray(labels[j]), row_comb[i], row_comb[j], comb_n)
            k += 1
        if (i - args.start_i + 1) % 25 == 0:
            print(f"[{args.setting_id} chunk={args.chunk_index}] completed i={i} pairs={k}/{n_pairs}", flush=True)

    seconds = time.perf_counter() - started
    np.savez_compressed(
        out_npz,
        ari=ari,
        setting_id=args.setting_id,
        chunk_index=args.chunk_index,
        start_i=args.start_i,
        stop_i=args.stop_i,
        n_pairs=n_pairs,
        seconds=seconds,
    )
    pd.DataFrame(
        [
            {
                "setting_id": args.setting_id,
                "chunk_index": args.chunk_index,
                "start_i": args.start_i,
                "stop_i": args.stop_i,
                "n_pairs": n_pairs,
                "seconds": seconds,
                "median_ari": float(np.median(ari)),
                "p05_ari": float(np.quantile(ari, 0.05)),
                "p95_ari": float(np.quantile(ari, 0.95)),
                "min_ari": float(np.min(ari)),
                "max_ari": float(np.max(ari)),
                "npz": str(out_npz),
            }
        ]
    ).to_csv(out_tsv, sep="\t", index=False)
    print(f"[done] {args.setting_id} chunk={args.chunk_index} pairs={n_pairs} seconds={seconds:.1f}", flush=True)


if __name__ == "__main__":
    main()
