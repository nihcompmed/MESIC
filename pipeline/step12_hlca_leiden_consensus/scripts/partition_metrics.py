"""Partition-label utilities shared by Step12 exact ARI and consensus scripts.

Inputs:
    Dense or raw integer label arrays loaded from Step12 partition NPZ files.

Outputs:
    Helper return values for dense relabeling, ARI/NMI calculation, Hungarian
    alignment to a reference partition, and rank-based cluster names.

Role:
    Library module only. It does not read Step11 inputs or generate Step12
    output files by itself.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
from sklearn.metrics.cluster import contingency_matrix


def load_labels(path: str | Path) -> np.ndarray:
    with np.load(path, allow_pickle=True) as zf:
        labels = np.asarray(zf["labels"])
    return labels.astype(np.int32, copy=False)


def dense_codes(labels: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    values, codes = np.unique(labels, return_inverse=True)
    return codes.astype(np.uint8, copy=False), values.astype(np.int32, copy=False)


def comb2_sum(counts: np.ndarray) -> float:
    c = counts.astype(np.float64, copy=False)
    return float(np.sum(c * (c - 1.0) / 2.0))


def ari_dense_uint8(a: np.ndarray, b: np.ndarray, a_comb2: float, b_comb2: float, comb_n: float) -> float:
    if int(a.max()) >= 16 or int(b.max()) >= 16:
        n_b = int(b.max()) + 1
        key = a.astype(np.int16, copy=False) * n_b + b.astype(np.int16, copy=False)
        counts = np.bincount(key, minlength=(int(a.max()) + 1) * n_b)
    else:
        key = np.bitwise_or(np.left_shift(a, 4), b)
        counts = np.bincount(key, minlength=256)
    sum_comb = comb2_sum(counts)
    expected = (a_comb2 * b_comb2) / comb_n
    denom = 0.5 * (a_comb2 + b_comb2) - expected
    if denom == 0:
        return 1.0
    return float((sum_comb - expected) / denom)


def ari_nmi(a: np.ndarray, b: np.ndarray) -> tuple[float, float]:
    return float(adjusted_rand_score(a, b)), float(normalized_mutual_info_score(a, b))


def match_to_reference(reference_codes: np.ndarray, query_codes: np.ndarray) -> dict:
    reference_dense, reference_values = dense_codes(reference_codes)
    query_dense, query_values = dense_codes(query_codes)
    cm = contingency_matrix(reference_dense, query_dense, sparse=False)
    rows, cols = linear_sum_assignment(-cm)
    query_to_ref = np.full(cm.shape[1], -1, dtype=np.int16)
    for r, c in zip(rows, cols):
        if cm[r, c] > 0:
            query_to_ref[c] = int(r)
    aligned = query_to_ref[query_dense]
    return {
        "query_to_ref": query_to_ref,
        "aligned_ref_codes": aligned,
        "reference_values": reference_values,
        "query_values": query_values,
        "matched_fraction": float((aligned == reference_dense).mean()),
        "contingency": cm,
    }


def rank_cluster_names(labels: np.ndarray) -> tuple[np.ndarray, dict[int, str], np.ndarray]:
    counts = np.bincount(labels)
    order = np.argsort(-counts)
    code_to_rank = {int(code): i + 1 for i, code in enumerate(order)}
    code_to_name = {int(code): f"C{code_to_rank[int(code)]}" for code in range(len(counts))}
    names = np.asarray([code_to_name[int(c)] for c in labels], dtype=object)
    return names, code_to_name, counts
