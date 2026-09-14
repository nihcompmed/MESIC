#!/usr/bin/env python3
"""Merge Step02 PubMedBERT chunk NPZ files into the final matrix `M`.

Input chunks are produced by `embed_pubmedbert_chunk.py` from the Step01
21,788-row NCBI summary TSV. This script requires all chunk NPZ files to be
present, concatenates their uncentered PubMedBERT embeddings, sorts rows by the
stored `source_indices`, and checks that the merged gene order exactly matches
the Step01 input TSV.

The final output is:

    results/step02_pubmedbert_embedding/
    genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz

The final NPZ stores `genes`, `embeddings`, `raw_embeddings`,
`source_indices`, and `token_lengths`. For the historical analysis,
`embeddings` is the uncentered 21,788 x 768 PubMedBERT matrix `M`; centering is
performed downstream, not in Step02.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_INPUT_TSV = (
    REPO_ROOT
    / "results"
    / "step01_ncbi_summary_pubmedbert_input"
    / "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv"
)
DEFAULT_OUTBASE = REPO_ROOT / "results" / "step02_pubmedbert_embedding"
DEFAULT_MODEL_TAG = "pubmedbert_base_uncased_abstract_fulltext"
OUTPUT_PREFIX = "genespar_2026_summary_only_external_download_cleaned"
FINAL_NPZ_NAME = (
    "genespar_2026_summary_only_external_download_cleaned_n21788_"
    "pubmedbert_dense.npz"
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_genes(path: Path, gene_column: str) -> np.ndarray:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if gene_column not in (reader.fieldnames or []):
            raise SystemExit(f"Input TSV missing gene column: {gene_column}")
        return np.asarray([row[gene_column] for row in reader]).astype(str)


def scalar_string(value: np.ndarray) -> str:
    return str(value.item()) if getattr(value, "shape", None) == () else str(value)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-tsv",
        type=Path,
        default=Path(os.environ.get("INPUT_TSV", str(DEFAULT_INPUT_TSV))),
    )
    parser.add_argument(
        "--outbase",
        type=Path,
        default=Path(os.environ.get("M_OUTBASE", str(DEFAULT_OUTBASE))),
    )
    parser.add_argument("--model-tag", default=os.environ.get("PUBMEDBERT_TAG", DEFAULT_MODEL_TAG))
    parser.add_argument("--n-chunks", type=int, default=int(os.environ.get("N_CHUNKS", "20")))
    parser.add_argument("--gene-column", default=os.environ.get("GENE_COLUMN", "gene_name"))
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.input_tsv.exists():
        raise SystemExit(f"Missing Step02 input TSV: {args.input_tsv}")
    if args.n_chunks < 1:
        raise SystemExit(f"--n-chunks must be >= 1, got {args.n_chunks}")

    chunk_dir = args.outbase / "chunks"
    summary_dir = args.outbase / "summary"
    summary_dir.mkdir(parents=True, exist_ok=True)

    genes_parts = []
    embedding_parts = []
    index_parts = []
    token_parts = []
    text_hash_parts = []
    missing = []
    for idx in range(args.n_chunks):
        path = chunk_dir / (
            f"{OUTPUT_PREFIX}_{args.model_tag}_chunk{idx:03d}of{args.n_chunks:03d}.npz"
        )
        if not path.exists():
            missing.append(str(path))
            continue
        loaded = np.load(path, allow_pickle=True)
        genes_parts.append(np.asarray(loaded["genes"]).astype(str))
        embedding_parts.append(np.asarray(loaded["embeddings"]).astype(np.float32))
        index_parts.append(np.asarray(loaded["source_indices"]).astype(np.int64))
        token_parts.append(np.asarray(loaded["token_lengths"]).astype(np.int32))
        text_hash_parts.append(
            scalar_string(loaded["text_sha256"]) if "text_sha256" in loaded.files else ""
        )

    if missing:
        print("MISSING CHUNKS:")
        for path in missing:
            print(path)
        raise SystemExit(2)

    genes = np.concatenate(genes_parts)
    embeddings = np.concatenate(embedding_parts, axis=0)
    source_indices = np.concatenate(index_parts)
    token_lengths = np.concatenate(token_parts)
    order = np.argsort(source_indices)
    genes = genes[order]
    embeddings = embeddings[order]
    source_indices = source_indices[order]
    token_lengths = token_lengths[order]

    expected_indices = np.arange(len(source_indices), dtype=np.int64)
    if not np.array_equal(source_indices, expected_indices):
        raise RuntimeError("Merged source indices are not contiguous after sorting.")

    expected_genes = read_genes(args.input_tsv, args.gene_column)
    if not np.array_equal(genes, expected_genes):
        raise RuntimeError("Merged gene order does not match Step01 input TSV order.")

    out_npz = args.outbase / FINAL_NPZ_NAME
    np.savez_compressed(
        out_npz,
        genes=genes,
        embeddings=embeddings,
        raw_embeddings=embeddings,
        source_indices=source_indices,
        token_lengths=token_lengths,
    )
    info = {
        "out_npz": str(out_npz),
        "out_npz_sha256": sha256_file(out_npz),
        "input_tsv": str(args.input_tsv),
        "input_sha256": sha256_file(args.input_tsv),
        "n_genes": int(len(genes)),
        "embedding_dim": int(embeddings.shape[1]),
        "dtype": str(embeddings.dtype),
        "n_chunks": int(args.n_chunks),
        "chunk_text_sha256": text_hash_parts,
        "token_length_min": int(token_lengths.min()),
        "token_length_median": float(np.median(token_lengths)),
        "token_length_max": int(token_lengths.max()),
    }
    summary_json = summary_dir / "pubmedbert_clean_n21788_summary_only_embedding_summary.json"
    summary_tsv = summary_dir / "pubmedbert_clean_n21788_summary_only_embedding_summary.tsv"
    with summary_json.open("w") as handle:
        json.dump(info, handle, indent=2)
        handle.write("\n")
    with summary_tsv.open("w") as handle:
        keys = list(info.keys())
        handle.write("\t".join(keys) + "\n")
        handle.write(
            "\t".join(
                json.dumps(info[key]) if isinstance(info[key], list) else str(info[key])
                for key in keys
            )
            + "\n"
        )
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
