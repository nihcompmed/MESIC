#!/usr/bin/env python3
"""Embed one Step02 PubMedBERT chunk from the Step01 summary TSV."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from tqdm import tqdm
from transformers import AutoModel, AutoTokenizer


REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_INPUT_TSV = (
    REPO_ROOT
    / "results"
    / "step01_ncbi_summary_texts"
    / "n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv"
)
DEFAULT_OUTBASE = REPO_ROOT / "results" / "step02_pubmedbert_embedding"
DEFAULT_MODEL_NAME = "microsoft/BiomedNLP-PubMedBERT-base-uncased-abstract-fulltext"
DEFAULT_MODEL_REVISION = "e1354b7a3a09615f6aba48dfad4b7a613eef7062"
DEFAULT_MODEL_TAG = "pubmedbert_base_uncased_abstract_fulltext"
OUTPUT_PREFIX = "genespar_2026_summary_only_external_download_cleaned"


def mean_pool(last_hidden_state: torch.Tensor, attention_mask: torch.Tensor) -> torch.Tensor:
    mask = attention_mask.unsqueeze(-1).to(last_hidden_state.dtype)
    summed = (last_hidden_state * mask).sum(dim=1)
    denom = mask.sum(dim=1).clamp(min=1e-9)
    return summed / denom


def cls_pool(last_hidden_state: torch.Tensor) -> torch.Tensor:
    return last_hidden_state[:, 0, :]


def sha256_texts(texts: list[str]) -> str:
    digest = hashlib.sha256()
    for text in texts:
        digest.update(str(text).encode("utf-8"))
        digest.update(b"\0")
    return digest.hexdigest()


def env_flag(name: str, default: str = "0") -> bool:
    return os.environ.get(name, default).strip().lower() in {"1", "true", "yes", "on"}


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
    parser.add_argument("--model-name", default=os.environ.get("PUBMEDBERT_MODEL", DEFAULT_MODEL_NAME))
    parser.add_argument(
        "--model-revision",
        default=os.environ.get("PUBMEDBERT_MODEL_REVISION", DEFAULT_MODEL_REVISION),
    )
    parser.add_argument("--model-tag", default=os.environ.get("PUBMEDBERT_TAG", DEFAULT_MODEL_TAG))
    parser.add_argument("--n-chunks", type=int, default=int(os.environ.get("N_CHUNKS", "20")))
    parser.add_argument("--chunk-index", type=int, required=True)
    parser.add_argument("--batch-size", type=int, default=int(os.environ.get("BATCH_SIZE", "32")))
    parser.add_argument("--max-length", type=int, default=int(os.environ.get("MAX_LENGTH", "512")))
    parser.add_argument("--pooling", choices=["mean", "cls"], default=os.environ.get("POOLING", "mean"))
    parser.add_argument("--text-column", default=os.environ.get("TEXT_COLUMN", "embedding_text_summary_only"))
    parser.add_argument("--gene-column", default=os.environ.get("GENE_COLUMN", "gene_name"))
    parser.add_argument("--use-fp16", action="store_true", default=env_flag("PUBMEDBERT_USE_FP16"))
    parser.add_argument("--local-files-only", action="store_true", default=env_flag("HF_LOCAL_FILES_ONLY"))
    parser.add_argument("--overwrite", action="store_true", default=env_flag("OVERWRITE_CHUNKS"))
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    start_time = time.time()
    if args.n_chunks < 1:
        raise SystemExit(f"--n-chunks must be >= 1, got {args.n_chunks}")
    if args.chunk_index < 0 or args.chunk_index >= args.n_chunks:
        raise SystemExit(
            f"--chunk-index must be in [0, {args.n_chunks - 1}], got {args.chunk_index}"
        )
    if not args.input_tsv.exists():
        raise SystemExit(f"Missing Step02 input TSV: {args.input_tsv}")

    chunk_dir = args.outbase / "chunks"
    chunk_dir.mkdir(parents=True, exist_ok=True)

    prefix = (
        f"{OUTPUT_PREFIX}_{args.model_tag}_"
        f"chunk{args.chunk_index:03d}of{args.n_chunks:03d}"
    )
    out_npz = chunk_dir / f"{prefix}.npz"
    if out_npz.exists() and not args.overwrite:
        print(f"SKIP existing chunk: {out_npz}")
        return

    df = pd.read_csv(args.input_tsv, sep="\t", dtype=str).fillna("")
    required = {args.gene_column, args.text_column, "source_group"}
    missing = sorted(required - set(df.columns))
    if missing:
        raise SystemExit(f"Input TSV missing required columns: {missing}")

    indices = np.array_split(np.arange(len(df)), args.n_chunks)[args.chunk_index]
    sub = df.iloc[indices].copy()
    genes = sub[args.gene_column].astype(str).to_numpy()
    texts = sub[args.text_column].astype(str).tolist()

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    torch.backends.cudnn.benchmark = False
    model_kwargs = {"local_files_only": args.local_files_only}
    tokenizer_kwargs = {"local_files_only": args.local_files_only}
    if args.model_revision:
        model_kwargs["revision"] = args.model_revision
        tokenizer_kwargs["revision"] = args.model_revision

    tokenizer = AutoTokenizer.from_pretrained(args.model_name, **tokenizer_kwargs)
    model = AutoModel.from_pretrained(args.model_name, **model_kwargs).to(device)
    model.eval()
    if args.use_fp16 and device.type == "cuda":
        model = model.half()

    rows = []
    token_lengths: list[int] = []
    with torch.no_grad():
        for batch_start in tqdm(
            range(0, len(texts), args.batch_size),
            desc=f"chunk {args.chunk_index}/{args.n_chunks}",
        ):
            batch_texts = texts[batch_start : batch_start + args.batch_size]
            encoded = tokenizer(
                batch_texts,
                padding=True,
                truncation=True,
                max_length=args.max_length,
                return_tensors="pt",
            )
            token_lengths.extend(
                encoded["attention_mask"].sum(dim=1).cpu().numpy().astype(int).tolist()
            )
            encoded = {key: value.to(device) for key, value in encoded.items()}
            output = model(**encoded)
            if args.pooling == "mean":
                embedding = mean_pool(output.last_hidden_state, encoded["attention_mask"])
            else:
                embedding = cls_pool(output.last_hidden_state)
            rows.append(embedding.detach().float().cpu().numpy())

    embeddings = np.concatenate(rows, axis=0).astype(np.float32)
    text_sha256 = sha256_texts(texts)
    np.savez_compressed(
        out_npz,
        genes=genes,
        embeddings=embeddings,
        raw_embeddings=embeddings,
        source_indices=indices.astype(np.int64),
        token_lengths=np.asarray(token_lengths, dtype=np.int32),
        text_sha256=text_sha256,
    )
    sub[[args.gene_column, "source_group", args.text_column]].to_csv(
        chunk_dir / f"{prefix}_rows.tsv",
        sep="\t",
        index=False,
    )
    runinfo = {
        "input_tsv": str(args.input_tsv),
        "out_npz": str(out_npz),
        "model_name": args.model_name,
        "model_revision": args.model_revision or None,
        "model_tag": args.model_tag,
        "pooling": args.pooling,
        "n_chunks": int(args.n_chunks),
        "chunk_index": int(args.chunk_index),
        "n_rows": int(len(sub)),
        "embedding_dim": int(embeddings.shape[1]),
        "batch_size": int(args.batch_size),
        "max_length": int(args.max_length),
        "device": str(device),
        "use_fp16": bool(args.use_fp16 and device.type == "cuda"),
        "local_files_only": bool(args.local_files_only),
        "text_sha256": text_sha256,
        "seconds": float(time.time() - start_time),
    }
    with (chunk_dir / f"{prefix}_runinfo.json").open("w") as handle:
        json.dump(runinfo, handle, indent=2)
        handle.write("\n")
    print(json.dumps(runinfo, indent=2))


if __name__ == "__main__":
    main()
