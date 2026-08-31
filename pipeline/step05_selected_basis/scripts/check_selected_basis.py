#!/usr/bin/env python
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTDIR = ROOT / "results" / "step05_selected_basis"
FORBIDDEN_PATH_TOKENS = ["/data/", "/Users/", "redopipeline", "GeneSPARbiowulf"]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check_text_has_no_old_paths(path: Path) -> None:
    text = path.read_text(errors="replace")
    bad = [token for token in FORBIDDEN_PATH_TOKENS if token in text]
    if bad:
        raise SystemExit(f"{path} contains old path tokens: {bad}")


def check_npz(path: Path, expected: dict) -> None:
    with np.load(path, allow_pickle=False) as npz:
        arrays = expected["canonical_basis_npz"]["arrays"]
        missing = [key for key in arrays if key not in npz.files]
        if missing:
            raise SystemExit(f"Canonical basis NPZ is missing arrays: {missing}")

        for key, facts in arrays.items():
            arr = npz[key]
            if list(arr.shape) != facts["shape"]:
                raise SystemExit(f"{key} shape mismatch: {arr.shape} != {facts['shape']}")
            if str(arr.dtype) != facts["dtype"]:
                raise SystemExit(f"{key} dtype mismatch: {arr.dtype} != {facts['dtype']}")
            if key != "genes" and not np.isfinite(arr).all():
                raise SystemExit(f"{key} contains non-finite values")

        if bool(np.array_equal(npz["P"], npz["Z"])) != expected["canonical_basis_npz"]["P_equals_Z"]:
            raise SystemExit("P/Z identity check failed")


def main() -> None:
    ap = argparse.ArgumentParser(description="Check Step05 selected-basis outputs.")
    ap.add_argument("--outdir", default=str(DEFAULT_OUTDIR))
    args = ap.parse_args()

    outdir = Path(args.outdir)
    expected_path = outdir / "expected_outputs.json"
    expected = json.loads(expected_path.read_text())

    for relative_path, facts in expected["tracked_outputs"].items():
        path = ROOT / relative_path
        if not path.exists():
            raise SystemExit(f"Missing tracked Step05 output: {relative_path}")
        if path.stat().st_size != facts["bytes"]:
            raise SystemExit(f"Size mismatch for {relative_path}")
        if sha256_file(path) != facts["sha256"]:
            raise SystemExit(f"SHA256 mismatch for {relative_path}")
        if path.suffix in {".json", ".tsv", ".txt"}:
            check_text_has_no_old_paths(path)

    canonical = ROOT / expected["canonical_basis_npz"]["path"]
    check_npz(canonical, expected)

    metadata = json.loads((outdir / "selected_basis_metadata.json").read_text())
    selected = expected["selected_fit"]
    if metadata["selected_fit_tag"] != selected["fit_tag"]:
        raise SystemExit("Selected fit tag mismatch")
    if metadata["k"] != selected["k"]:
        raise SystemExit("Selected basis k mismatch")
    if metadata["n_genes"] != expected["canonical_basis_npz"]["arrays"]["genes"]["shape"][0]:
        raise SystemExit("Selected basis n_genes mismatch")
    if metadata["embedding_dim"] != expected["canonical_basis_npz"]["arrays"]["W"]["shape"][1]:
        raise SystemExit("Selected basis embedding_dim mismatch")

    selection_rows = read_tsv(outdir / "selected_basis_model_selection_row.tsv")
    if len(selection_rows) != 1:
        raise SystemExit("Selected model-selection row table should contain exactly one row")
    row = selection_rows[0]
    if row["fit_tag"] != selected["fit_tag"]:
        raise SystemExit("Selected model-selection row has the wrong fit tag")
    if row["median_energy_retained"] != str(selected["median_energy_retained"]):
        raise SystemExit("Selected median energy retained changed")

    audit_rows = read_tsv(outdir / "selected_basis_upper_left_distance_audit.tsv")
    if len(audit_rows) != 400:
        raise SystemExit("Upper-left audit should contain the 400 random-initialized candidates")
    if audit_rows[0]["fit_tag"] != selected["fit_tag"]:
        raise SystemExit("Selected fit is not first in upper-left distance audit")

    print(
        json.dumps(
            {
                "status": "ok",
                "outdir": str(outdir),
                "selected_fit_tag": selected["fit_tag"],
                "n_genes": metadata["n_genes"],
                "k": metadata["k"],
                "embedding_dim": metadata["embedding_dim"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
