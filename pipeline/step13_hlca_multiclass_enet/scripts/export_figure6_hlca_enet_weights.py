#!/usr/bin/env python3
"""Export and validate the Figure 6 component-weight input from Step13.

This Step13 script is the executable bridge between the Step13 multinomial
elastic-net output and
``figure_plotting/notebooks/figure6_hlca_enet_component_weights_3x2.ipynb``.

Inputs
------
Step13-derived input:

- ``results/step13_hlca_multiclass_enet/multiclass_enet_within_0p5pp_sparse_component_coefficients_long.tsv``

Figure 6 plotting output to write or validate:

- ``figure_plotting/data/figure6_hlca_enet_top_component_weights.tsv``

The short labels in this script are display abbreviations of the Step08-derived
component labels carried in the Step13 coefficient table. They do not affect
the selected model, coefficient values, ranks, or plotted percentages.

Derivation
----------
For each ``cluster_L`` in the Step13 primary ``within_0p5pp_sparse`` coefficient
table, the script squares each ``raw_coefficient``, normalizes those squared
values to percentages that sum to 100 within the cluster, sorts components by
that percentage, keeps the top five rows, and writes the ``plot_label`` and
``relative_weight_percent`` columns read by the Figure 6 3x2 notebook.

Outputs
-------
By default, the script writes the Figure 6 notebook-schema table:

- ``figure_plotting/data/figure6_hlca_enet_top_component_weights.tsv``

and the audit JSON:

- ``figure_plotting/data/figure6_hlca_enet_step13_link_audit.json``

If the output table already exists, the script checks whether the old contents
match the Step13-derived table before writing the refreshed table. Use
``--strict-existing`` to fail instead of overwriting a mismatched existing
table. The weight definition is ``100 * raw_coefficient^2 / sum(raw_coefficient^2)``
within each ``cluster_L`` using the Step13 primary ``within_0p5pp_sparse``
model. This script lives under Step13 because it derives the Figure 6 plotting
input from Step13 outputs. This script does not read Step15 manuscript-support
files.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal


SELECTION = "within_0p5pp_sparse"
TOP_N = 5
WEIGHT_DEFINITION = "100 * raw_coefficient^2 / sum(raw_coefficient^2) within each cluster_L"

DISPLAY_SHORT_LABELS = {
    1: "unresolved",
    3: "innate defense",
    5: "GTPase activator",
    9: "hexosyltransferase",
    11: "calcium entry/cation channel",
    12: "unresolved",
    13: "lens/antigen",
    15: "postsynaptic receptor",
    19: "DNA repair",
    20: "sperm flagellum",
    21: "Ig/TCR",
    22: "kinase/phosphate",
    26: "snoRNA",
    29: "mRNA stress",
    30: "respiratory chain",
    32: "unresolved",
    35: "centriole dynamics",
    36: "methyltransferase",
    40: "mitoribosome QC",
    41: "GTPase regulator",
    43: "keratin/GTPase",
    44: "RNA catabolism",
    46: "RNAP II TFs",
    50: "epidermis/cilium",
}

OUTPUT_COLUMNS = [
    "cluster_L",
    "cluster_C",
    "cluster_title",
    "rank",
    "component_1based",
    "component_code",
    "short_label",
    "plot_label",
    "relative_weight_percent",
    "coefficient_energy",
    "raw_coefficient",
    "support_direction",
]


def find_repo_root() -> Path:
    """Find the MESIC repository root from the current working directory."""
    start = Path.cwd().resolve()
    for candidate in [start, *start.parents]:
        if (candidate / "figure_plotting").is_dir() and (
            candidate / "pipeline" / "step13_hlca_multiclass_enet"
        ).is_dir():
            return candidate
    raise RuntimeError("Could not find repository root. Run this script from the repository or a subdirectory.")


ROOT = find_repo_root()
DATA_DIR = ROOT / "figure_plotting" / "data"
DEFAULT_COEFFICIENTS = (
    ROOT
    / "results"
    / "step13_hlca_multiclass_enet"
    / f"multiclass_enet_{SELECTION}_component_coefficients_long.tsv"
)
DEFAULT_WEIGHTS = DATA_DIR / "figure6_hlca_enet_top_component_weights.tsv"
DEFAULT_AUDIT = DATA_DIR / "figure6_hlca_enet_step13_link_audit.json"


def repo_path(path: Path) -> Path:
    return path if path.is_absolute() else ROOT / path


def display_path(path: Path) -> str:
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def require_file(path: Path, label: str) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty {label}: {path}")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def clean_component_label(label: object) -> str:
    text = "" if pd.isna(label) else str(label).strip()
    if not text or text.lower().startswith("unresolved by selected gene-set libraries"):
        return "unresolved"
    return text


def short_label(row: pd.Series) -> str:
    component = int(row["component_1based"])
    if component in DISPLAY_SHORT_LABELS:
        return DISPLAY_SHORT_LABELS[component]
    return clean_component_label(row.get("suggested_component_label", ""))


def cluster_sort_key(label: str) -> tuple[int, int | str]:
    text = str(label)
    if len(text) >= 2 and text[0] in {"C", "L"} and text[1:].isdigit():
        return (0, int(text[1:]))
    return (1, text)


def read_coefficients(path: Path, selection: str) -> pd.DataFrame:
    require_file(path, "Step13 coefficient table")
    coeff = pd.read_csv(path, sep="\t")
    required = {
        "selection",
        "cluster_C",
        "cluster_L",
        "cluster_title",
        "component_1based",
        "component_code",
        "suggested_component_label",
        "raw_coefficient",
    }
    missing = required.difference(coeff.columns)
    if missing:
        raise ValueError(f"Step13 coefficient table is missing columns: {sorted(missing)}")
    data = coeff[coeff["selection"].astype(str).eq(selection)].copy()
    if data.empty:
        raise ValueError(f"No rows found for selection {selection!r}")
    return data


def build_weights(coefficients: pd.DataFrame, top_n: int) -> pd.DataFrame:
    if top_n < 1:
        raise ValueError("--top-n must be positive")
    data = coefficients.copy()
    data["component_1based"] = data["component_1based"].astype(int)
    data["raw_coefficient"] = data["raw_coefficient"].astype(float)
    data["coefficient_energy"] = data["raw_coefficient"] ** 2
    data["relative_weight_percent"] = data.groupby("cluster_L")["coefficient_energy"].transform(
        lambda values: 100.0 * values / values.sum()
    )
    data["support_direction"] = np.where(
        data["raw_coefficient"] >= 0,
        "high_component_score_supports_cluster",
        "low_component_score_supports_cluster",
    )
    data["cluster_order"] = data["cluster_L"].map(lambda value: cluster_sort_key(str(value))[1])
    data = data.sort_values(
        ["cluster_order", "relative_weight_percent", "component_1based"],
        ascending=[True, False, True],
    ).copy()
    data["rank"] = data.groupby("cluster_L").cumcount() + 1
    data = data.loc[data["rank"].le(top_n)].copy()
    data["short_label"] = data.apply(short_label, axis=1)
    data["plot_label"] = data["component_code"].astype(str) + "\n" + data["short_label"].astype(str)
    return data.loc[:, OUTPUT_COLUMNS].reset_index(drop=True)


def assert_same_table(actual: pd.DataFrame, expected: pd.DataFrame) -> None:
    try:
        assert_frame_equal(
            actual.reset_index(drop=True),
            expected.reset_index(drop=True),
            check_dtype=False,
            rtol=1e-12,
            atol=1e-12,
        )
    except AssertionError as exc:
        raise ValueError("Existing Figure 6 table does not match Step13-derived values.") from exc


def write_tsv(table: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(path, sep="\t", index=False)


def build_audit(
    coefficients_path: Path,
    weights_path: Path,
    weights: pd.DataFrame,
    selection: str,
    top_n: int,
    previous_table_status: str,
) -> dict[str, object]:
    cluster_counts = weights["cluster_L"].value_counts().sort_index().astype(int).to_dict()
    top_components = {
        cluster: sub["component_code"].astype(str).tolist()
        for cluster, sub in weights.groupby("cluster_L", sort=False)
    }
    return {
        "bridge_script": "pipeline/step13_hlca_multiclass_enet/scripts/export_figure6_hlca_enet_weights.py",
        "figure_plotting_wrapper": "figure_plotting/scripts/figure6_hlca_enet_weights_from_step13.py",
        "step13_coefficients_tsv": display_path(coefficients_path),
        "figure6_weights_tsv": display_path(weights_path),
        "does_not_read_step15": True,
        "selection": selection,
        "top_n_per_cluster": int(top_n),
        "weight_definition": WEIGHT_DEFINITION,
        "n_rows": int(len(weights)),
        "previous_table_status": previous_table_status,
        "cluster_row_counts": cluster_counts,
        "top_components_by_cluster": top_components,
        "sha256": {
            "step13_coefficients_tsv": sha256_file(coefficients_path),
            "figure6_weights_tsv": sha256_file(weights_path) if weights_path.exists() else None,
        },
        "display_label_role": "Short labels are plotting abbreviations only; they do not affect model selection or weights.",
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--coefficients-tsv", type=Path, default=DEFAULT_COEFFICIENTS)
    parser.add_argument("--weights-tsv", type=Path, default=DEFAULT_WEIGHTS)
    parser.add_argument("--selection", default=SELECTION)
    parser.add_argument("--top-n", type=int, default=TOP_N)
    parser.add_argument("--audit-out", type=Path, default=DEFAULT_AUDIT)
    parser.add_argument("--no-audit", action="store_true", help="Validate without writing the audit JSON.")
    parser.add_argument(
        "--strict-existing",
        action="store_true",
        help="Fail if an existing --weights-tsv differs from the Step13-derived table before rewriting it.",
    )
    parser.add_argument("--weights-out", type=Path, help="Optional additional copy of the Figure 6 weights TSV.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    coefficients_path = repo_path(args.coefficients_tsv)
    weights_path = repo_path(args.weights_tsv)
    audit_out = repo_path(args.audit_out)

    coefficients = read_coefficients(coefficients_path, args.selection)
    weights = build_weights(coefficients, top_n=args.top_n)

    previous_table_status = "absent"
    if weights_path.exists() and weights_path.stat().st_size > 0:
        existing = pd.read_csv(weights_path, sep="\t")
        missing = set(OUTPUT_COLUMNS).difference(existing.columns)
        if missing:
            raise ValueError(f"Figure 6 prepared table is missing columns: {sorted(missing)}")
        try:
            assert_same_table(existing.loc[:, OUTPUT_COLUMNS], weights)
            previous_table_status = "matched_step13_derived_table"
        except ValueError:
            previous_table_status = "mismatched_step13_derived_table"
            if args.strict_existing:
                raise

    write_tsv(weights, weights_path)

    if args.weights_out is not None:
        write_tsv(weights, repo_path(args.weights_out))

    if not args.no_audit:
        audit_out.parent.mkdir(parents=True, exist_ok=True)
        audit_out.write_text(
            json.dumps(
                build_audit(
                    coefficients_path,
                    weights_path,
                    weights,
                    args.selection,
                    args.top_n,
                    previous_table_status,
                ),
                indent=2,
            )
            + "\n"
        )

    print("Figure 6 Step13 bridge OK")
    print(f"Selection: {args.selection}")
    print(f"Rows: {len(weights):,}")
    print(f"Weights TSV: {display_path(weights_path)}")
    print(f"Previous table status: {previous_table_status}")
    print(f"Weight definition: {WEIGHT_DEFINITION}")
    if not args.no_audit:
        print(f"Audit JSON: {display_path(audit_out)}")


if __name__ == "__main__":
    main()
