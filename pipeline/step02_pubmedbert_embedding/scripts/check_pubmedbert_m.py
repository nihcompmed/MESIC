#!/usr/bin/env python3
"""Validate the merged PubMedBERT embedding matrix produced by Step02.

This is a reviewer-facing file-contract check, not an embedding run. It reads
the Step01 21,788-row NCBI summary TSV and the Step02 merged NPZ, then verifies
that:

* the matrix has shape 21,788 x 768 by default;
* NPZ gene order matches the Step01 TSV gene order;
* all embedding values are finite;
* `token_lengths` is present;
* an optional expected NPZ SHA-256 matches.

The matrix checked here is the uncentered Step02 PubMedBERT matrix `M`, stored
in the NPZ `embeddings` key. Centering is intentionally left to later
Horn/PCA-related steps.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_INPUT_TSV = (
    REPO_ROOT
    / "results"
    / "step01_ncbi_summary_pubmedbert_input"
    / "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv"
)
DEFAULT_NPZ = (
    REPO_ROOT
    / "results"
    / "step02_pubmedbert_embedding"
    / "genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz"
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_genes(path: Path, gene_column: str) -> list[str]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if gene_column not in (reader.fieldnames or []):
            raise SystemExit(f"Input TSV missing gene column: {gene_column}")
        return [row[gene_column] for row in reader]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-tsv", type=Path, default=DEFAULT_INPUT_TSV)
    parser.add_argument("--npz", type=Path, default=DEFAULT_NPZ)
    parser.add_argument("--gene-column", default="gene_name")
    parser.add_argument("--expected-n-genes", type=int, default=21788)
    parser.add_argument("--expected-dim", type=int, default=768)
    parser.add_argument("--expected-npz-sha256", default="")
    parser.add_argument("--summary-json", type=Path)
    parser.add_argument("--summary-tsv", type=Path)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.input_tsv.exists():
        raise SystemExit(f"Missing Step01 input TSV: {args.input_tsv}")
    if not args.npz.exists():
        raise SystemExit(f"Missing Step02 PubMedBERT NPZ: {args.npz}")

    expected_genes = np.asarray(read_genes(args.input_tsv, args.gene_column)).astype(str)
    loaded = np.load(args.npz, allow_pickle=True)
    genes = np.asarray(loaded["genes"]).astype(str)
    key = "embeddings" if "embeddings" in loaded.files else "raw_embeddings"
    embeddings = np.asarray(loaded[key])
    token_lengths = (
        np.asarray(loaded["token_lengths"]) if "token_lengths" in loaded.files else None
    )
    npz_sha256 = sha256_file(args.npz)

    report = {
        "npz": str(args.npz),
        "npz_sha256": npz_sha256,
        "embedding_key_checked": key,
        "n_genes": int(embeddings.shape[0]),
        "embedding_dim": int(embeddings.shape[1]) if embeddings.ndim == 2 else None,
        "dtype": str(embeddings.dtype),
        "finite": bool(np.isfinite(embeddings).all()),
        "genes_match_input_tsv": bool(np.array_equal(genes, expected_genes)),
        "source_indices_present": "source_indices" in loaded.files,
        "token_lengths_present": token_lengths is not None,
        "min_token_length": int(token_lengths.min()) if token_lengths is not None else None,
        "median_token_length": float(np.median(token_lengths))
        if token_lengths is not None
        else None,
        "max_token_length": int(token_lengths.max()) if token_lengths is not None else None,
    }

    failures: list[str] = []
    if embeddings.shape != (args.expected_n_genes, args.expected_dim):
        failures.append(
            f"unexpected embedding shape {embeddings.shape}; expected "
            f"({args.expected_n_genes}, {args.expected_dim})"
        )
    if not np.array_equal(genes, expected_genes):
        failures.append("NPZ gene order does not match Step01 input TSV")
    if not np.isfinite(embeddings).all():
        failures.append("embedding matrix contains non-finite values")
    if token_lengths is None:
        failures.append("token_lengths array is missing")
    if args.expected_npz_sha256 and npz_sha256 != args.expected_npz_sha256:
        failures.append(
            f"NPZ SHA-256 mismatch: expected {args.expected_npz_sha256}, observed {npz_sha256}"
        )

    if failures:
        raise SystemExit(json.dumps(report, indent=2) + "\n" + "\n".join(failures))

    if args.summary_json:
        args.summary_json.parent.mkdir(parents=True, exist_ok=True)
        args.summary_json.write_text(json.dumps(report, indent=2) + "\n")
    if args.summary_tsv:
        args.summary_tsv.parent.mkdir(parents=True, exist_ok=True)
        with args.summary_tsv.open("w") as handle:
            keys = list(report.keys())
            handle.write("\t".join(keys) + "\n")
            handle.write("\t".join(str(report[key]) for key in keys) + "\n")

    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
