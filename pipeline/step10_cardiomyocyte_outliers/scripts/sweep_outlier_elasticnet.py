#!/usr/bin/env python3
"""Fit the Step10 outlier-vs-rest elastic-net logistic-regression sweep.

Inputs
------
The response variable is `global_top_0p01` from the Step10 Mahalanobis ranked
table. Predictors are the standardized Step09 cardiomyocyte MESIC scores in
`X_leiden`, after dropping components with zero cardiomyocyte core-gene overlap
according to the Step09 component-overlap audit. For the manuscript run, this
drops C25 and leaves 49 predictors. Step08 component labels are used only to
annotate coefficient tables for readers.

Method
------
The model is scikit-learn logistic regression with `solver="saga"`,
`penalty="elasticnet"`, no class weighting, `max_iter=200000`, `tol=0.0001`,
and `random_state=21`. The sweep crosses 16 `C` values with 6 `l1_ratio`
values, giving 96 hyperparameter settings and 480 fits in 5-fold stratified
cross-validation. Disease, SubCluster, and other metadata labels are not used as
model predictors.

Selection rule
--------------
Only settings converged in all folds are eligible. Eligible settings must lie
within the documented tolerances of the best AUROC, average precision, F1 at
prevalence, and accuracy at prevalence. The final setting minimizes
coefficient-energy effective number, then breaks ties by larger top-five energy
fraction, AUROC, and F1.

Outputs
-------
The script writes generated cross-validation metrics, coefficient ledgers,
candidate settings, the selected model summary, selected coefficients, and a
JSON run manifest under the requested output directory.
"""

from __future__ import annotations

import argparse
import json
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    f1_score,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import StratifiedKFold


ROOT = Path(__file__).resolve().parents[3]

DEFAULT_C_GRID = [
    0.001,
    0.002,
    0.003,
    0.005,
    0.0075,
    0.01,
    0.015,
    0.02,
    0.03,
    0.05,
    0.075,
    0.1,
    0.15,
    0.2,
    0.5,
    1.0,
]
DEFAULT_L1_RATIO_GRID = [0.1, 0.3, 0.5, 0.7, 0.9, 1.0]

SELECTION_TOLERANCES = {
    "mean_val_roc_auc": 0.01,
    "mean_val_average_precision": 0.03,
    "mean_val_f1_at_prevalence": 0.03,
    "mean_val_accuracy_at_prevalence": 0.005,
}


def require_file(path: Path, label: str) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit("Missing or empty %s: %s" % (label, path))


def parse_float_list(text: str) -> list[float]:
    return [float(x.strip()) for x in text.split(",") if x.strip()]


def gini(values: np.ndarray) -> float:
    x = np.sort(np.asarray(values, dtype=float))
    if x.sum() <= 0:
        return 0.0
    n = len(x)
    idx = np.arange(1, n + 1)
    return float(2 * np.sum(idx * x) / (n * x.sum()) - (n + 1) / n)


def hoyer(values: np.ndarray) -> float:
    x = np.abs(np.asarray(values, dtype=float))
    l2 = np.sqrt(np.sum(x * x))
    if l2 <= 0:
        return 1.0
    return float((np.sqrt(len(x)) - x.sum() / l2) / (np.sqrt(len(x)) - 1))


def concentration_metrics(beta: np.ndarray) -> dict[str, float | int]:
    abs_beta = np.abs(np.asarray(beta, dtype=float))
    energy = abs_beta * abs_beta
    if energy.sum() <= 0:
        return {
            "top1_energy_fraction": 0.0,
            "top2_energy_fraction": 0.0,
            "top3_energy_fraction": 0.0,
            "top5_energy_fraction": 0.0,
            "top10_energy_fraction": 0.0,
            "effective_n_energy_ipr": np.inf,
            "effective_n_energy_entropy": np.inf,
            "gini_energy": 0.0,
            "hoyer_abs_coef": 1.0,
            "n_components_to_50pct_energy": 0,
            "n_components_to_80pct_energy": 0,
            "n_components_to_90pct_energy": 0,
        }
    sorted_energy = np.sort(energy)[::-1]
    p = energy / energy.sum()
    cumulative = np.cumsum(sorted_energy / energy.sum())
    entropy = -float(np.sum(p * np.log(p + 1e-300)))

    def n_to_fraction(target: float) -> int:
        return int(np.searchsorted(cumulative, target, side="left") + 1)

    return {
        "top1_energy_fraction": float(sorted_energy[:1].sum() / energy.sum()),
        "top2_energy_fraction": float(sorted_energy[:2].sum() / energy.sum()),
        "top3_energy_fraction": float(sorted_energy[:3].sum() / energy.sum()),
        "top5_energy_fraction": float(sorted_energy[:5].sum() / energy.sum()),
        "top10_energy_fraction": float(sorted_energy[:10].sum() / energy.sum()),
        "effective_n_energy_ipr": float(1.0 / np.sum(p * p)),
        "effective_n_energy_entropy": float(np.exp(entropy)),
        "gini_energy": gini(energy),
        "hoyer_abs_coef": hoyer(abs_beta),
        "n_components_to_50pct_energy": n_to_fraction(0.5),
        "n_components_to_80pct_energy": n_to_fraction(0.8),
        "n_components_to_90pct_energy": n_to_fraction(0.9),
    }


def prevalence_matched_predictions(y_true: np.ndarray, prob: np.ndarray) -> tuple[np.ndarray, float]:
    n_positive = int(np.sum(y_true))
    if n_positive <= 0:
        return np.zeros_like(y_true, dtype=int), 1.0
    order = np.argsort(prob)[::-1]
    pred = np.zeros_like(y_true, dtype=int)
    pred[order[:n_positive]] = 1
    return pred, float(prob[order[n_positive - 1]])


def load_core_overlap(path: Path) -> pd.DataFrame:
    table = pd.read_csv(path, sep="\t")
    if "matched_core_gene_count" in table.columns:
        table["n_core_genes_in_heart_matched"] = table["matched_core_gene_count"].astype(int)
    elif "n_core_genes_in_heart_matched" not in table.columns:
        raise SystemExit("Core-overlap table lacks matched core-gene count column")
    if "matched_core_fraction" in table.columns:
        table["fraction_core_genes_in_heart_matched"] = table["matched_core_fraction"].astype(float)
    elif "fraction_core_genes_in_heart_matched" not in table.columns:
        table["fraction_core_genes_in_heart_matched"] = np.nan
    if "matched_core_genes" in table.columns:
        table["core_genes_in_heart_matched"] = table["matched_core_genes"].fillna("").astype(str)
    elif "core_genes_in_heart_matched" not in table.columns:
        table["core_genes_in_heart_matched"] = ""
    if "core_gene_count" in table.columns:
        table["iterpr_gene_count"] = table["core_gene_count"].astype(int)
    elif "iterpr_gene_count" not in table.columns:
        table["iterpr_gene_count"] = np.nan
    return table


def load_inputs(
    z_npz: Path,
    ranked_tsv: Path,
    core_overlap_tsv: Path,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, pd.DataFrame]:
    require_file(z_npz, "STEP09_Z_NPZ")
    require_file(ranked_tsv, "GLOBAL_RANKED_TSV")
    require_file(core_overlap_tsv, "COMPONENT_CORE_OVERLAP_TSV")
    with np.load(z_npz, allow_pickle=False) as zf:
        x_full = np.asarray(zf["X_leiden"], dtype=np.float64)
        cell_ids = zf["cell_ids"].astype(str)

    core_overlap = load_core_overlap(core_overlap_tsv)
    drop_components = set(
        core_overlap.loc[core_overlap["n_core_genes_in_heart_matched"].eq(0), "component_1based"]
        .astype(int)
        .to_list()
    )
    keep_components = np.array([i for i in range(1, x_full.shape[1] + 1) if i not in drop_components], dtype=int)
    x = x_full[:, keep_components - 1]

    ranked = pd.read_csv(ranked_tsv, sep="\t")
    ranked = ranked.set_index("cell_id").loc[cell_ids].reset_index()
    y = ranked["global_top_0p01"].astype(bool).astype(int).to_numpy()
    return x, y, keep_components, core_overlap


def annotation_table(keep_components: np.ndarray, core_overlap: pd.DataFrame, component_labels_tsv: Path) -> pd.DataFrame:
    require_file(component_labels_tsv, "COMPONENT_LABELS_TSV")
    cards = pd.read_csv(component_labels_tsv, sep="\t")
    core_cols = [
        "component_1based",
        "iterpr_gene_count",
        "n_core_genes_in_heart_matched",
        "fraction_core_genes_in_heart_matched",
        "core_genes_in_heart_matched",
    ]
    return (
        cards.loc[cards["component_1based"].isin(keep_components)]
        .merge(core_overlap[core_cols], on="component_1based", how="left")
        .sort_values("component_1based")
    )


def make_model(args: argparse.Namespace, c_value: float, l1_ratio: float) -> LogisticRegression:
    return LogisticRegression(
        penalty="elasticnet",
        solver="saga",
        C=float(c_value),
        l1_ratio=float(l1_ratio),
        class_weight=None,
        max_iter=args.max_iter,
        tol=args.tol,
        random_state=args.random_state,
        n_jobs=1,
    )


def fit_and_score_fold(
    args: argparse.Namespace,
    config_id: int,
    c_value: float,
    l1_ratio: float,
    fold: int,
    x_train: np.ndarray,
    y_train: np.ndarray,
    x_val: np.ndarray,
    y_val: np.ndarray,
) -> tuple[dict[str, Any], list[float]]:
    model = make_model(args, c_value, l1_ratio)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model.fit(x_train, y_train)
    convergence_warning = any(issubclass(w.category, ConvergenceWarning) for w in caught)
    prob = model.predict_proba(x_val)[:, 1]
    pred_prev, threshold_prev = prevalence_matched_predictions(y_val, prob)
    pred_0p5 = (prob >= 0.5).astype(int)
    beta = model.coef_.ravel().astype(float)

    row = {
        "config_id": int(config_id),
        "C": float(c_value),
        "l1_ratio": float(l1_ratio),
        "fold": int(fold),
        "converged": bool((not convergence_warning) and int(model.n_iter_[0]) < args.max_iter),
        "convergence_warning": bool(convergence_warning),
        "n_iter": int(model.n_iter_[0]),
        "val_n": int(len(y_val)),
        "val_positive_n": int(y_val.sum()),
        "val_roc_auc": float(roc_auc_score(y_val, prob)),
        "val_average_precision": float(average_precision_score(y_val, prob)),
        "val_threshold_at_prevalence": threshold_prev,
        "val_accuracy_at_prevalence": float(accuracy_score(y_val, pred_prev)),
        "val_balanced_accuracy_at_prevalence": float(balanced_accuracy_score(y_val, pred_prev)),
        "val_precision_at_prevalence": float(precision_score(y_val, pred_prev, zero_division=0)),
        "val_recall_at_prevalence": float(recall_score(y_val, pred_prev, zero_division=0)),
        "val_f1_at_prevalence": float(f1_score(y_val, pred_prev, zero_division=0)),
        "val_accuracy_at_0p5": float(accuracy_score(y_val, pred_0p5)),
        "val_balanced_accuracy_at_0p5": float(balanced_accuracy_score(y_val, pred_0p5)),
        "val_precision_at_0p5": float(precision_score(y_val, pred_0p5, zero_division=0)),
        "val_recall_at_0p5": float(recall_score(y_val, pred_0p5, zero_division=0)),
        "val_f1_at_0p5": float(f1_score(y_val, pred_0p5, zero_division=0)),
        "n_nonzero_abs_gt_1e_8": int(np.sum(np.abs(beta) > 1e-8)),
        "n_nonzero_abs_gt_1e_4": int(np.sum(np.abs(beta) > 1e-4)),
        "n_nonzero_abs_gt_1e_3": int(np.sum(np.abs(beta) > 1e-3)),
        **concentration_metrics(beta),
    }
    return row, beta.tolist()


def aggregate_sweep(fold_metrics: pd.DataFrame) -> pd.DataFrame:
    metric_cols = [
        "val_roc_auc",
        "val_average_precision",
        "val_accuracy_at_prevalence",
        "val_balanced_accuracy_at_prevalence",
        "val_precision_at_prevalence",
        "val_recall_at_prevalence",
        "val_f1_at_prevalence",
        "val_accuracy_at_0p5",
        "val_balanced_accuracy_at_0p5",
        "val_precision_at_0p5",
        "val_recall_at_0p5",
        "val_f1_at_0p5",
        "n_iter",
        "n_nonzero_abs_gt_1e_8",
        "n_nonzero_abs_gt_1e_4",
        "n_nonzero_abs_gt_1e_3",
        "top1_energy_fraction",
        "top2_energy_fraction",
        "top3_energy_fraction",
        "top5_energy_fraction",
        "top10_energy_fraction",
        "effective_n_energy_ipr",
        "effective_n_energy_entropy",
        "gini_energy",
        "hoyer_abs_coef",
        "n_components_to_50pct_energy",
        "n_components_to_80pct_energy",
        "n_components_to_90pct_energy",
    ]
    rows = []
    for keys, group in fold_metrics.groupby(["config_id", "C", "l1_ratio"], as_index=False):
        config_id, c_value, l1_ratio = keys
        row: dict[str, Any] = {
            "config_id": int(config_id),
            "C": float(c_value),
            "l1_ratio": float(l1_ratio),
            "n_folds": int(len(group)),
            "n_converged_folds": int(group["converged"].sum()),
            "all_folds_converged": bool(group["converged"].all()),
        }
        for col in metric_cols:
            row["mean_%s" % col] = float(group[col].mean())
            row["sd_%s" % col] = float(group[col].std(ddof=1)) if len(group) > 1 else 0.0
        rows.append(row)
    return pd.DataFrame(rows)


def fit_final_model(
    args: argparse.Namespace,
    c_value: float,
    l1_ratio: float,
    x: np.ndarray,
    y: np.ndarray,
) -> tuple[LogisticRegression, dict[str, Any]]:
    model = make_model(args, c_value, l1_ratio)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model.fit(x, y)
    convergence_warning = any(issubclass(w.category, ConvergenceWarning) for w in caught)
    prob = model.predict_proba(x)[:, 1]
    pred_prev, threshold_prev = prevalence_matched_predictions(y, prob)
    pred_0p5 = (prob >= 0.5).astype(int)
    beta = model.coef_.ravel().astype(float)
    metrics = {
        "final_converged": bool((not convergence_warning) and int(model.n_iter_[0]) < args.max_iter),
        "final_convergence_warning": bool(convergence_warning),
        "final_n_iter": int(model.n_iter_[0]),
        "final_roc_auc_in_sample": float(roc_auc_score(y, prob)),
        "final_average_precision_in_sample": float(average_precision_score(y, prob)),
        "final_threshold_at_prevalence_in_sample": threshold_prev,
        "final_accuracy_at_prevalence_in_sample": float(accuracy_score(y, pred_prev)),
        "final_balanced_accuracy_at_prevalence_in_sample": float(balanced_accuracy_score(y, pred_prev)),
        "final_precision_at_prevalence_in_sample": float(precision_score(y, pred_prev, zero_division=0)),
        "final_recall_at_prevalence_in_sample": float(recall_score(y, pred_prev, zero_division=0)),
        "final_f1_at_prevalence_in_sample": float(f1_score(y, pred_prev, zero_division=0)),
        "final_accuracy_at_0p5_in_sample": float(accuracy_score(y, pred_0p5)),
        "final_balanced_accuracy_at_0p5_in_sample": float(balanced_accuracy_score(y, pred_0p5)),
        "final_precision_at_0p5_in_sample": float(precision_score(y, pred_0p5, zero_division=0)),
        "final_recall_at_0p5_in_sample": float(recall_score(y, pred_0p5, zero_division=0)),
        "final_f1_at_0p5_in_sample": float(f1_score(y, pred_0p5, zero_division=0)),
        "final_n_nonzero_abs_gt_1e_8": int(np.sum(np.abs(beta) > 1e-8)),
        "final_n_nonzero_abs_gt_1e_4": int(np.sum(np.abs(beta) > 1e-4)),
        "final_n_nonzero_abs_gt_1e_3": int(np.sum(np.abs(beta) > 1e-3)),
        **{"final_%s" % k: v for k, v in concentration_metrics(beta).items()},
    }
    return model, metrics


def select_model(summary: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    converged = summary.loc[summary["all_folds_converged"].astype(bool)].copy()
    if converged.empty:
        raise RuntimeError("No hyperparameter setting converged in every fold.")
    best_values = {metric: float(converged[metric].max()) for metric in SELECTION_TOLERANCES}
    candidate_mask = np.ones(len(converged), dtype=bool)
    for metric, tolerance in SELECTION_TOLERANCES.items():
        candidate_mask &= converged[metric].to_numpy() >= best_values[metric] - tolerance
    candidates = converged.loc[candidate_mask].copy()
    candidates["selection_note"] = "all_folds_converged_within_metric_tolerances"
    candidates = candidates.sort_values(
        [
            "mean_effective_n_energy_ipr",
            "mean_top5_energy_fraction",
            "mean_val_roc_auc",
            "mean_val_f1_at_prevalence",
        ],
        ascending=[True, False, False, False],
    ).reset_index(drop=True)
    return candidates, candidates.iloc[0]


def relative_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--z-npz",
        type=Path,
        default=ROOT / "results/step09_expression_projection/cardiomyocyte/z_cell_k50_ls1_seed021.npz",
    )
    parser.add_argument(
        "--ranked-tsv",
        type=Path,
        default=ROOT
        / "results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_mahalanobis_ranked.tsv",
    )
    parser.add_argument(
        "--component-core-overlap-tsv",
        type=Path,
        default=ROOT
        / "results/step09_expression_projection/cardiomyocyte/cardiomyocyte_seed021_component_core_overlap.tsv",
    )
    parser.add_argument(
        "--component-labels-tsv",
        type=Path,
        default=ROOT / "results/step08_annotation_enrichment/component_card_display_table.tsv",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=ROOT
        / "results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core",
    )
    parser.add_argument("--c-grid", default=",".join(str(x) for x in DEFAULT_C_GRID))
    parser.add_argument("--l1-ratio-grid", default=",".join(str(x) for x in DEFAULT_L1_RATIO_GRID))
    parser.add_argument("--n-splits", type=int, default=5)
    parser.add_argument("--random-state", type=int, default=21)
    parser.add_argument("--max-iter", type=int, default=200000)
    parser.add_argument("--tol", type=float, default=1e-4)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    c_grid = parse_float_list(args.c_grid)
    l1_ratio_grid = parse_float_list(args.l1_ratio_grid)
    x, y, keep_components, core_overlap = load_inputs(args.z_npz, args.ranked_tsv, args.component_core_overlap_tsv)
    annotation = annotation_table(keep_components, core_overlap, args.component_labels_tsv)

    cv = StratifiedKFold(n_splits=args.n_splits, shuffle=True, random_state=args.random_state)
    configs = []
    config_id = 0
    for c_value in c_grid:
        for l1_ratio in l1_ratio_grid:
            config_id += 1
            configs.append((config_id, c_value, l1_ratio))

    fold_rows = []
    coefficient_rows = []
    splits = list(cv.split(x, y))
    for config_id, c_value, l1_ratio in configs:
        print("Config %d/%d: C=%g, l1_ratio=%g" % (config_id, len(configs), c_value, l1_ratio), flush=True)
        for fold, (train_idx, val_idx) in enumerate(splits, start=1):
            row, beta = fit_and_score_fold(
                args,
                config_id,
                c_value,
                l1_ratio,
                fold,
                x[train_idx],
                y[train_idx],
                x[val_idx],
                y[val_idx],
            )
            fold_rows.append(row)
            for component_1based, coef in zip(keep_components, beta):
                coefficient_rows.append(
                    {
                        "config_id": int(config_id),
                        "C": float(c_value),
                        "l1_ratio": float(l1_ratio),
                        "fold": int(fold),
                        "component_1based": int(component_1based),
                        "coefficient": float(coef),
                        "abs_coefficient": float(abs(coef)),
                    }
                )

    fold_metrics = pd.DataFrame(fold_rows)
    cv_coefficients = pd.DataFrame(coefficient_rows)
    sweep_summary = aggregate_sweep(fold_metrics)
    candidates, selected = select_model(sweep_summary)

    final_model, final_metrics = fit_final_model(args, float(selected["C"]), float(selected["l1_ratio"]), x, y)
    final_coef = final_model.coef_.ravel().astype(float)
    final_coefficients = pd.DataFrame(
        {
            "component_1based": keep_components.astype(int),
            "coefficient": final_coef,
            "abs_coefficient": np.abs(final_coef),
            "nonzero_abs_gt_1e_8": np.abs(final_coef) > 1e-8,
            "nonzero_abs_gt_1e_4": np.abs(final_coef) > 1e-4,
            "nonzero_abs_gt_1e_3": np.abs(final_coef) > 1e-3,
        }
    )
    final_coefficients = (
        final_coefficients.merge(annotation, on="component_1based", how="left")
        .sort_values(["abs_coefficient", "component_1based"], ascending=[False, True])
        .reset_index(drop=True)
    )
    final_coefficients["rank_abs_coefficient"] = np.arange(1, len(final_coefficients) + 1)
    energy = final_coefficients["abs_coefficient"].to_numpy() ** 2
    if energy.sum() > 0:
        final_coefficients["coefficient_energy_fraction"] = energy / energy.sum()
        final_coefficients["coefficient_energy_cumulative_fraction"] = final_coefficients[
            "coefficient_energy_fraction"
        ].cumsum()
    else:
        final_coefficients["coefficient_energy_fraction"] = 0.0
        final_coefficients["coefficient_energy_cumulative_fraction"] = 0.0
    final_coefficients["signed_direction_for_outlier"] = np.where(
        final_coefficients["coefficient"] > 0,
        "higher signed component score increases outlier probability",
        np.where(
            final_coefficients["coefficient"] < 0,
            "lower signed component score increases outlier probability",
            "zero coefficient",
        ),
    )
    selected_cv_coefficients = cv_coefficients.loc[cv_coefficients["config_id"].eq(int(selected["config_id"]))].copy()
    selected_cv_coefficient_summary = (
        selected_cv_coefficients.groupby("component_1based", as_index=False)
        .agg(
            mean_fold_coefficient=("coefficient", "mean"),
            sd_fold_coefficient=("coefficient", "std"),
            mean_fold_abs_coefficient=("abs_coefficient", "mean"),
            n_folds_abs_gt_1e_3=("coefficient", lambda x: int((np.abs(x) > 1e-3).sum())),
            n_folds_positive=("coefficient", lambda x: int((x > 0).sum())),
            n_folds_negative=("coefficient", lambda x: int((x < 0).sum())),
        )
        .merge(
            final_coefficients[
                [
                    "component_1based",
                    "rank_abs_coefficient",
                    "coefficient",
                    "abs_coefficient",
                    "coefficient_energy_fraction",
                    "coefficient_energy_cumulative_fraction",
                    "suggested_component_label",
                    "core_genes_in_heart_matched",
                ]
            ],
            on="component_1based",
            how="left",
            suffixes=("_cv", "_final"),
        )
        .sort_values(["rank_abs_coefficient", "component_1based"])
        .reset_index(drop=True)
    )

    selected_summary = selected.to_frame().T.copy()
    for key, value in final_metrics.items():
        selected_summary[key] = value

    fold_metrics.to_csv(args.outdir / "enet_saga_cv_fold_metrics.tsv", sep="\t", index=False)
    cv_coefficients.to_csv(args.outdir / "enet_saga_cv_coefficients_long.tsv", sep="\t", index=False)
    sweep_summary.to_csv(args.outdir / "enet_saga_cv_sweep_summary.tsv", sep="\t", index=False)
    candidates.to_csv(args.outdir / "enet_saga_cv_selection_candidates.tsv", sep="\t", index=False)
    selected_summary.to_csv(args.outdir / "enet_saga_selected_model_summary.tsv", sep="\t", index=False)
    final_coefficients.to_csv(args.outdir / "enet_saga_selected_final_coefficients.tsv", sep="\t", index=False)
    final_coefficients.head(25).to_csv(args.outdir / "enet_saga_selected_top25_coefficients.tsv", sep="\t", index=False)
    selected_cv_coefficient_summary.to_csv(
        args.outdir / "enet_saga_selected_cv_coefficient_summary.tsv",
        sep="\t",
        index=False,
    )

    metadata = {
        "experiment": "unweighted SAGA elastic-net logistic regression sweep, top1% outliers versus rest",
        "feature_mode": "signed column-standardized component scores after dropping zero-core-overlap component C25",
        "response": "global_top_0p01 from Step10 Ledoit-Wolf Mahalanobis analysis",
        "input_z_npz": relative_path(args.z_npz),
        "input_ranked_tsv": relative_path(args.ranked_tsv),
        "component_core_overlap_tsv": relative_path(args.component_core_overlap_tsv),
        "component_labels_tsv": relative_path(args.component_labels_tsv),
        "out_dir": relative_path(args.outdir),
        "n_cells": int(x.shape[0]),
        "n_features": int(x.shape[1]),
        "n_positive_top1_outliers": int(y.sum()),
        "n_negative_rest": int((1 - y).sum()),
        "dropped_components_1based": sorted(set(range(1, 51)) - set(keep_components.tolist())),
        "kept_components_1based": keep_components.tolist(),
        "model": {
            "sklearn_class": "LogisticRegression",
            "penalty": "elasticnet",
            "solver": "saga",
            "class_weight": None,
            "max_iter": args.max_iter,
            "tol": args.tol,
            "random_state": args.random_state,
            "n_splits": args.n_splits,
            "C_grid": c_grid,
            "l1_ratio_grid": l1_ratio_grid,
        },
        "selection_tolerances": SELECTION_TOLERANCES,
        "selection_rule": (
            "First restrict to hyperparameters converged in every CV fold. "
            "Then require mean validation AUROC, average precision, prevalence-matched F1, "
            "and prevalence-matched accuracy to be within declared tolerances of their best "
            "converged values. Among those candidates, choose the smallest mean "
            "coefficient-energy effective number (IPR), with higher top-5 energy fraction "
            "as the first tie-breaker."
        ),
        "selected_config_id": int(selected["config_id"]),
        "selected_C": float(selected["C"]),
        "selected_l1_ratio": float(selected["l1_ratio"]),
        "selected_cv_summary": selected.to_dict(),
        "selected_final_fit": final_metrics,
    }
    (args.outdir / "run_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")

    print("Selected model:")
    print(selected_summary.to_string(index=False))
    print("Selected top coefficients:")
    print(
        final_coefficients[
            [
                "rank_abs_coefficient",
                "component_1based",
                "coefficient",
                "abs_coefficient",
                "coefficient_energy_cumulative_fraction",
                "signed_direction_for_outlier",
                "suggested_component_label",
            ]
        ]
        .head(20)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
