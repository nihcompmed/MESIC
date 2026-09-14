#!/usr/bin/env python3
"""Fit the Step13 HLCA multiclass elastic-net interpretation model.

Inputs:
    The primary inputs are the Step09 Banovich/Kropski HLCA projection NPZ
    containing ``X_leiden`` and ``cell_ids``, the Step12 0.95 final Leiden
    consensus-label TSV, the Step09 component-overlap metadata TSV, and the
    Step08 component annotation summary TSV.

Outputs:
    The script writes cross-validation grid summaries, selected-model
    summaries, held-out test metrics, per-selection coefficient tables,
    top-component tables, an interpretation Markdown summary, ignored per-cell
    held-out predictions, and ignored diagnostic figures under
    ``results/step13_hlca_multiclass_enet``.

Role:
    Analysis-generating step. It fits scikit-learn multinomial logistic
    regression models with ``solver='saga'`` and ``penalty='elasticnet'``.
    The wrapper fixes BLAS/OpenMP thread defaults to one thread and the model
    itself uses ``n_jobs=1``. ``--reuse-cv-grid`` reuses only an existing CV
    grid table; selected and final models are still refit.
"""

from __future__ import annotations

import argparse
import json
import os
import textwrap
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    classification_report,
    confusion_matrix,
    f1_score,
    log_loss,
)
from sklearn.model_selection import StratifiedKFold, train_test_split

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/mesic_mpl_cache")
import matplotlib.pyplot as plt


CLUSTER_TITLES = {
    "L1": "L1 (Myeloid)",
    "L2": "L2 (Mixed)",
    "L3": "L3 (Epithelial)",
    "L4": "L4 (Lymphoid)",
    "L5": "L5 (Airway epithelium)",
    "L6": "L6 (Myeloid)",
}


def default_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / "pyproject.toml").exists() and (parent / "pipeline").is_dir():
            return parent
    return here.parents[3]


def display_path(path: Path | str) -> str:
    path = Path(path)
    root = default_root()
    try:
        return str(path.resolve().relative_to(root.resolve()))
    except (OSError, ValueError):
        return str(path)


def require_file(path: Path) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit(f"Missing/empty file: {path}")


def parse_float_list(text: str) -> list[float]:
    values = [float(x.strip()) for x in str(text).split(",") if x.strip()]
    if not values:
        raise ValueError(f"Expected a comma-separated float list, got {text!r}")
    return values


def cluster_sort_key(label: str) -> tuple[int, int | str]:
    label = str(label)
    if len(label) >= 2 and label[0] in {"C", "L"} and label[1:].isdigit():
        return (0, int(label[1:]))
    return (1, label)


def c_to_l(label: str) -> str:
    label = str(label)
    if label.startswith("C") and label[1:].isdigit():
        return f"L{int(label[1:])}"
    return label


def default_short_label_tsv() -> Path:
    return default_root() / "figure_plotting/data/figure6_hlca_enet_top_component_weights.tsv"


def component_int_from_code(code: object) -> int | None:
    text = str(code).strip()
    if text.startswith("C") and text[1:].isdigit():
        return int(text[1:])
    return None


def load_short_component_labels(path: Path | None = None) -> dict[int, str]:
    label_path = path or default_short_label_tsv()
    if not label_path.exists() or label_path.stat().st_size == 0:
        return {}
    labels = pd.read_csv(label_path, sep="\t")
    required = {"component_1based", "short_label"}
    missing = required.difference(labels.columns)
    if missing:
        raise SystemExit(f"Short-label table missing columns {sorted(missing)}: {label_path}")
    return {
        int(row.component_1based): str(row.short_label).strip()
        for row in labels.itertuples(index=False)
        if str(row.short_label).strip()
    }


def clean_component_label(label: object) -> str:
    text = "" if pd.isna(label) else str(label)
    text = text if text else "unlabeled"
    if text.lower().startswith("unresolved by selected gene-set libraries"):
        return "unresolved"
    return text


def compact_label(
    code: str,
    label: object,
    width: int = 42,
    short_labels: dict[int, str] | None = None,
) -> str:
    component = component_int_from_code(code)
    if short_labels is not None and component in short_labels:
        text = short_labels[component]
    else:
        text = clean_component_label(label)
    return f"{code}\n{textwrap.shorten(text, width=width, placeholder='...')}"


def load_component_metadata(component_tsv: Path, annotation_tsv: Path, n_features: int) -> pd.DataFrame:
    component = pd.read_csv(component_tsv, sep="\t")
    old_schema = {"newp_corefiltered_col_index", "original_component_1based", "original_component_label"}
    step09_schema = {"component_1based", "component_code"}
    if old_schema.issubset(component.columns):
        component = component.rename(
            columns={
                "newp_corefiltered_col_index": "feature_col_index",
                "original_component_1based": "component_1based",
                "original_component_label": "component_code",
            }
        )
    elif step09_schema.issubset(component.columns):
        if "zero_matched_core_overlap" in component.columns:
            zero = component["zero_matched_core_overlap"].astype(str).str.lower().isin({"true", "1", "yes"})
            component = component.loc[~zero].copy()
        component = component.sort_values("component_1based").reset_index(drop=True)
        component.insert(0, "feature_col_index", np.arange(len(component), dtype=int))
    else:
        missing = old_schema.difference(component.columns)
        raise SystemExit(f"Component metadata missing columns {sorted(missing)}: {component_tsv}")
    component["feature_col_index"] = component["feature_col_index"].astype(int)
    component["component_1based"] = component["component_1based"].astype(int)
    component["component_code"] = component["component_code"].astype(str)
    component = component.sort_values("feature_col_index").reset_index(drop=True)

    if len(component) != n_features:
        raise SystemExit(f"Component metadata rows={len(component):,}; expected n_features={n_features:,}")
    if not np.array_equal(component["feature_col_index"].to_numpy(), np.arange(n_features)):
        raise SystemExit("Component metadata feature_col_index is not 0..n_features-1")

    if annotation_tsv.exists() and annotation_tsv.stat().st_size > 0:
        annotations = pd.read_csv(annotation_tsv, sep="\t")
        keep = [c for c in ["component_code", "suggested_component_label", "status"] if c in annotations.columns]
        if "component_code" in keep:
            annotations = annotations[keep].drop_duplicates("component_code")
            component = component.merge(annotations, on="component_code", how="left")
    if "suggested_component_label" not in component.columns:
        component["suggested_component_label"] = ""
    if "status" not in component.columns:
        component["status"] = ""
    return component


def stratified_limit_indices(y: np.ndarray, max_cells: int, seed: int) -> np.ndarray:
    if max_cells <= 0 or max_cells >= y.size:
        return np.arange(y.size)
    rng = np.random.default_rng(seed)
    keep_parts = []
    labels, counts = np.unique(y, return_counts=True)
    for label, n_label in zip(labels, counts):
        n_take = max(1, int(round(max_cells * int(n_label) / y.size)))
        idx = np.flatnonzero(y == label)
        keep_parts.append(rng.choice(idx, size=min(n_take, len(idx)), replace=False))
    keep = np.sort(np.concatenate(keep_parts))
    if keep.size > max_cells:
        keep = np.sort(rng.choice(keep, size=max_cells, replace=False))
    return keep


def fit_model(
    x: np.ndarray,
    y: np.ndarray,
    c_value: float,
    l1_ratio: float,
    class_weight: str | None,
    max_iter: int,
    tol: float,
    random_state: int,
) -> tuple[LogisticRegression, float, bool]:
    model = LogisticRegression(
        C=float(c_value),
        penalty="elasticnet",
        solver="saga",
        l1_ratio=float(l1_ratio),
        class_weight=class_weight,
        max_iter=int(max_iter),
        tol=float(tol),
        random_state=int(random_state),
        n_jobs=1,
    )
    t0 = time.time()
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always", ConvergenceWarning)
        model.fit(x, y)
    fit_seconds = time.time() - t0
    has_warning = any(issubclass(w.category, ConvergenceWarning) for w in seen)
    return model, fit_seconds, has_warning


def score_model(model: LogisticRegression, x: np.ndarray, y: np.ndarray, labels: list[str]) -> dict[str, float]:
    pred = model.predict(x)
    prob = model.predict_proba(x)
    return {
        "accuracy": float(accuracy_score(y, pred)),
        "balanced_accuracy": float(balanced_accuracy_score(y, pred)),
        "macro_f1": float(f1_score(y, pred, average="macro")),
        "weighted_f1": float(f1_score(y, pred, average="weighted")),
        "multiclass_log_loss": float(log_loss(y, prob, labels=labels)),
    }


def nonzero_count(model: LogisticRegression, nonzero_tol: float) -> int:
    return int(np.count_nonzero(np.abs(model.coef_) > nonzero_tol))


def run_cv_grid(
    x_train: np.ndarray,
    y_train: np.ndarray,
    labels: list[str],
    c_values: list[float],
    l1_ratios: list[float],
    cv_folds: int,
    class_weight: str | None,
    max_iter: int,
    tol: float,
    random_state: int,
    nonzero_tol: float,
) -> pd.DataFrame:
    cv = StratifiedKFold(n_splits=cv_folds, shuffle=True, random_state=random_state)
    split_cache = list(cv.split(x_train, y_train))
    rows = []
    n_fits = len(c_values) * len(l1_ratios) * cv_folds
    fit_i = 0
    t0 = time.time()
    for c_value in c_values:
        for l1_ratio in l1_ratios:
            fold_rows = []
            for fold, (tr_idx, va_idx) in enumerate(split_cache, start=1):
                fit_i += 1
                model, fit_seconds, has_warning = fit_model(
                    x_train[tr_idx],
                    y_train[tr_idx],
                    c_value,
                    l1_ratio,
                    class_weight,
                    max_iter,
                    tol,
                    random_state + fold,
                )
                metrics = score_model(model, x_train[va_idx], y_train[va_idx], labels)
                fold_rows.append(
                    {
                        "C": float(c_value),
                        "l1_ratio": float(l1_ratio),
                        "fold": int(fold),
                        "fit_seconds": float(fit_seconds),
                        "has_convergence_warning": bool(has_warning),
                        "n_nonzero_coefficients": nonzero_count(model, nonzero_tol),
                        **metrics,
                    }
                )
                if fit_i == 1 or fit_i % max(1, min(cv_folds, 5)) == 0:
                    elapsed = time.time() - t0
                    print(
                        "[cv] "
                        f"{fit_i}/{n_fits} fits elapsed={elapsed:.1f}s "
                        f"C={c_value:g} l1={l1_ratio:g} fold={fold} "
                        f"bacc={metrics['balanced_accuracy']:.4f} nz={fold_rows[-1]['n_nonzero_coefficients']}",
                        flush=True,
                    )
            rows.extend(fold_rows)

    fold_df = pd.DataFrame(rows)
    metric_cols = ["accuracy", "balanced_accuracy", "macro_f1", "weighted_f1", "multiclass_log_loss"]
    agg = (
        fold_df.groupby(["C", "l1_ratio"], as_index=False)
        .agg(
            mean_fit_seconds=("fit_seconds", "mean"),
            any_convergence_warning=("has_convergence_warning", "max"),
            mean_n_nonzero_coefficients=("n_nonzero_coefficients", "mean"),
            median_n_nonzero_coefficients=("n_nonzero_coefficients", "median"),
            min_n_nonzero_coefficients=("n_nonzero_coefficients", "min"),
            max_n_nonzero_coefficients=("n_nonzero_coefficients", "max"),
            **{f"mean_cv_{m}": (m, "mean") for m in metric_cols},
            **{f"std_cv_{m}": (m, "std") for m in metric_cols},
        )
        .reset_index(drop=True)
    )
    for metric in metric_cols:
        agg[f"se_cv_{metric}"] = agg[f"std_cv_{metric}"] / np.sqrt(cv_folds)
    best_i = int(agg["mean_cv_balanced_accuracy"].idxmax())
    best_mean = float(agg.loc[best_i, "mean_cv_balanced_accuracy"])
    best_se = float(agg.loc[best_i, "se_cv_balanced_accuracy"])
    agg["is_max_balanced_accuracy"] = False
    agg.loc[best_i, "is_max_balanced_accuracy"] = True
    agg["one_se_threshold_balanced_accuracy"] = best_mean - best_se
    agg["is_within_1se_of_best_balanced_accuracy"] = (
        agg["mean_cv_balanced_accuracy"] >= agg["one_se_threshold_balanced_accuracy"]
    )

    fold_wide = fold_df.pivot_table(
        index=["C", "l1_ratio"],
        columns="fold",
        values="balanced_accuracy",
        aggfunc="first",
    )
    fold_wide.columns = [f"fold{int(c)}_balanced_accuracy" for c in fold_wide.columns]
    agg = agg.merge(fold_wide.reset_index(), on=["C", "l1_ratio"], how="left")
    return agg


def delta_selection_name(delta: float) -> str:
    pp = 100.0 * float(delta)
    if abs(pp - round(pp)) < 1e-9:
        text = str(int(round(pp)))
    else:
        text = f"{pp:g}".replace(".", "p")
    return f"within_{text}pp_sparse"


def select_models(cv_grid: pd.DataFrame, practical_deltas: list[float]) -> pd.DataFrame:
    best_row = cv_grid.loc[cv_grid["is_max_balanced_accuracy"]].iloc[0]
    sparse = cv_grid[cv_grid["is_within_1se_of_best_balanced_accuracy"]].copy()
    sparse = sparse.sort_values(
        ["mean_n_nonzero_coefficients", "mean_cv_balanced_accuracy", "C", "l1_ratio"],
        ascending=[True, False, True, False],
    )
    sparse_row = sparse.iloc[0]

    rows = [
        {
            "selection": "max_balanced_accuracy",
            "C": float(best_row["C"]),
            "l1_ratio": float(best_row["l1_ratio"]),
            "selection_rule": "highest mean cross-validated multiclass balanced accuracy",
        },
        {
            "selection": "one_se_sparse",
            "C": float(sparse_row["C"]),
            "l1_ratio": float(sparse_row["l1_ratio"]),
            "selection_rule": (
                "fewest mean nonzero coefficients among models within 1 SE of the best "
                "mean multiclass balanced accuracy; ties by higher balanced accuracy, "
                "smaller C, then higher l1_ratio"
            ),
        },
    ]
    best_mean = float(best_row["mean_cv_balanced_accuracy"])
    for delta in sorted({float(x) for x in practical_deltas if float(x) > 0}):
        eligible = cv_grid[cv_grid["mean_cv_balanced_accuracy"] >= best_mean - delta].copy()
        if eligible.empty:
            continue
        practical_row = eligible.sort_values(
            ["mean_n_nonzero_coefficients", "mean_cv_balanced_accuracy", "C", "l1_ratio"],
            ascending=[True, False, True, False],
        ).iloc[0]
        rows.append(
            {
                "selection": delta_selection_name(delta),
                "C": float(practical_row["C"]),
                "l1_ratio": float(practical_row["l1_ratio"]),
                "selection_rule": (
                    f"fewest mean nonzero coefficients among models within {100.0 * delta:g} "
                    "percentage points of the best mean multiclass balanced accuracy; ties "
                    "by higher balanced accuracy, smaller C, then higher l1_ratio"
                ),
            }
        )

    out = pd.DataFrame(rows).drop_duplicates(["selection", "C", "l1_ratio"])
    metric_cols = [
        "mean_cv_accuracy",
        "se_cv_accuracy",
        "mean_cv_balanced_accuracy",
        "se_cv_balanced_accuracy",
        "mean_cv_macro_f1",
        "se_cv_macro_f1",
        "mean_cv_weighted_f1",
        "se_cv_weighted_f1",
        "mean_cv_multiclass_log_loss",
        "se_cv_multiclass_log_loss",
        "mean_n_nonzero_coefficients",
        "median_n_nonzero_coefficients",
        "any_convergence_warning",
        "one_se_threshold_balanced_accuracy",
    ]
    out = out.merge(cv_grid[["C", "l1_ratio", *metric_cols]], on=["C", "l1_ratio"], how="left")
    out["delta_from_best_mean_cv_balanced_accuracy"] = best_mean - out["mean_cv_balanced_accuracy"]
    return out


def coefficient_tables(
    model: LogisticRegression,
    labels: list[str],
    component: pd.DataFrame,
    x_all: np.ndarray,
    y_all: np.ndarray,
    selection: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    raw = pd.DataFrame(model.coef_, index=labels, columns=component["component_code"].tolist())
    centered = raw - raw.mean(axis=0)
    global_mean = x_all.mean(axis=0)

    class_mean_rows = []
    for label in labels:
        mask = y_all == label
        class_mean_rows.append(x_all[mask].mean(axis=0))
    class_means = np.vstack(class_mean_rows)
    mean_centered = class_means - global_mean[None, :]

    rows = []
    for class_i, label in enumerate(labels):
        for feature_i, meta in component.iterrows():
            raw_coef = float(raw.iloc[class_i, feature_i])
            other_raw = np.delete(raw.iloc[:, feature_i].to_numpy(float), class_i)
            max_other_raw = float(np.max(other_raw))
            min_other_raw = float(np.min(other_raw))
            positive_margin = raw_coef - max_other_raw
            negative_margin = min_other_raw - raw_coef
            centered_coef = float(centered.iloc[class_i, feature_i])
            mean_value = float(class_means[class_i, feature_i])
            mean_deviation = float(mean_centered[class_i, feature_i])
            typical_support = float(centered_coef * mean_deviation)
            if mean_deviation >= 0:
                strict_support = float(positive_margin * mean_deviation)
                strict_direction = (
                    "high_component_score_specific_support"
                    if strict_support > 0
                    else "high_component_score_not_specific_against_nearest_competitor"
                )
            else:
                strict_support = float(negative_margin * (-mean_deviation))
                strict_direction = (
                    "low_component_score_specific_support"
                    if strict_support > 0
                    else "low_component_score_not_specific_against_nearest_competitor"
                )
            if centered_coef >= 0 and mean_deviation >= 0:
                support_direction = "high_component_score_supports_cluster"
            elif centered_coef < 0 and mean_deviation < 0:
                support_direction = "low_component_score_supports_cluster"
            elif centered_coef >= 0:
                support_direction = "positive_coefficient_but_cluster_mean_lower_than_global"
            else:
                support_direction = "negative_coefficient_but_cluster_mean_higher_than_global"
            rows.append(
                {
                    "selection": selection,
                    "cluster_C": label,
                    "cluster_L": c_to_l(label),
                    "cluster_title": CLUSTER_TITLES.get(c_to_l(label), c_to_l(label)),
                    "feature_col_index": int(meta["feature_col_index"]),
                    "component_1based": int(meta["component_1based"]),
                    "component_code": str(meta["component_code"]),
                    "suggested_component_label": str(meta.get("suggested_component_label", "")),
                    "raw_coefficient": raw_coef,
                    "max_other_raw_coefficient": max_other_raw,
                    "positive_margin_vs_nearest_competitor": positive_margin,
                    "min_other_raw_coefficient": min_other_raw,
                    "negative_margin_vs_nearest_competitor": negative_margin,
                    "centered_coefficient": centered_coef,
                    "abs_centered_coefficient": abs(centered_coef),
                    "class_mean_component_score": mean_value,
                    "global_mean_component_score": float(global_mean[feature_i]),
                    "class_minus_global_mean_component_score": mean_deviation,
                    "typical_support_vs_global": typical_support,
                    "support_direction": support_direction,
                    "strict_typical_support_vs_nearest_competitor": strict_support,
                    "strict_support_direction": strict_direction,
                }
            )
    long_df = pd.DataFrame(rows)
    wide_centered = centered.copy()
    wide_centered.index = [c_to_l(x) for x in wide_centered.index]
    wide_centered.index.name = "cluster_L"
    return long_df, wide_centered


def top_component_table(long_df: pd.DataFrame, top_n: int) -> pd.DataFrame:
    rows = []
    group_cols = ["selection", "cluster_C", "cluster_L", "cluster_title"]
    for keys, sub in long_df.groupby(group_cols, sort=False):
        base = dict(zip(group_cols, keys))
        for ranking, ordered in [
            ("positive_centered_coefficient", sub.sort_values("centered_coefficient", ascending=False)),
            ("negative_centered_coefficient", sub.sort_values("centered_coefficient", ascending=True)),
            ("typical_support_vs_global", sub.sort_values("typical_support_vs_global", ascending=False)),
            (
                "positive_specific_high_score_margin",
                sub.sort_values("positive_margin_vs_nearest_competitor", ascending=False),
            ),
            (
                "negative_specific_low_score_margin",
                sub.sort_values("negative_margin_vs_nearest_competitor", ascending=False),
            ),
            (
                "strict_typical_support_vs_nearest_competitor",
                sub.sort_values("strict_typical_support_vs_nearest_competitor", ascending=False),
            ),
        ]:
            for rank, (_, row) in enumerate(ordered.head(top_n).iterrows(), start=1):
                rows.append(
                    {
                        **base,
                        "ranking": ranking,
                        "rank": int(rank),
                        "component_1based": int(row["component_1based"]),
                        "component_code": row["component_code"],
                        "suggested_component_label": row["suggested_component_label"],
                        "raw_coefficient": float(row["raw_coefficient"]),
                        "max_other_raw_coefficient": float(row["max_other_raw_coefficient"]),
                        "positive_margin_vs_nearest_competitor": float(row["positive_margin_vs_nearest_competitor"]),
                        "min_other_raw_coefficient": float(row["min_other_raw_coefficient"]),
                        "negative_margin_vs_nearest_competitor": float(row["negative_margin_vs_nearest_competitor"]),
                        "centered_coefficient": float(row["centered_coefficient"]),
                        "abs_centered_coefficient": float(row["abs_centered_coefficient"]),
                        "class_minus_global_mean_component_score": float(
                            row["class_minus_global_mean_component_score"]
                        ),
                        "typical_support_vs_global": float(row["typical_support_vs_global"]),
                        "support_direction": row["support_direction"],
                        "strict_typical_support_vs_nearest_competitor": float(
                            row["strict_typical_support_vs_nearest_competitor"]
                        ),
                        "strict_support_direction": row["strict_support_direction"],
                    }
                )
    return pd.DataFrame(rows)


def plot_coefficient_heatmap(wide: pd.DataFrame, title: str, out_png: Path, out_pdf: Path) -> None:
    arr = wide.to_numpy(float)
    vmax = max(float(np.max(np.abs(arr))), 1e-6)
    fig, ax = plt.subplots(figsize=(20.5, 5.8))
    im = ax.imshow(arr, cmap="coolwarm", aspect="auto", vmin=-vmax, vmax=vmax)
    ax.set_xticks(np.arange(wide.shape[1]))
    ax.set_xticklabels(wide.columns, rotation=90, fontsize=15)
    ax.set_yticks(np.arange(wide.shape[0]))
    ax.set_yticklabels(wide.index, fontsize=19)
    ax.set_xlabel("MESIC component", fontsize=18)
    ax.set_ylabel("HLCA cluster", fontsize=18)
    ax.set_title(title, fontweight="bold", fontsize=22)
    ax.tick_params(axis="x", labelsize=15)
    ax.tick_params(axis="y", labelsize=19)
    fig.text(0.012, 0.986, "A", ha="left", va="top", fontsize=32, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax, fraction=0.018, pad=0.01)
    cbar.set_label("Centered multinomial coefficient", fontsize=18)
    cbar.ax.tick_params(labelsize=18)
    fig.tight_layout(rect=(0.018, 0, 1, 0.96))
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)


def plot_top_positive(top_df: pd.DataFrame, selection: str, out_png: Path, out_pdf: Path, top_n: int) -> None:
    data = top_df[
        top_df["selection"].eq(selection) & top_df["ranking"].eq("positive_specific_high_score_margin")
    ].copy()
    data = data[data["positive_margin_vs_nearest_competitor"] > 0].copy()
    clusters = sorted(data["cluster_L"].unique().tolist(), key=cluster_sort_key)
    short_labels = load_short_component_labels()
    fig, axes = plt.subplots(1, len(clusters), figsize=(5.7 * len(clusters), 5.8), sharex=False)
    if len(clusters) == 1:
        axes = [axes]
    for ax, cluster in zip(axes, clusters):
        sub = data[data["cluster_L"].eq(cluster)].head(top_n).sort_values("positive_margin_vs_nearest_competitor")
        labels = [
            compact_label(code, label, short_labels=short_labels)
            for code, label in zip(sub["component_code"], sub["suggested_component_label"])
        ]
        ax.barh(labels, sub["positive_margin_vs_nearest_competitor"], color="#4477AA")
        ax.set_title(CLUSTER_TITLES.get(cluster, cluster), fontweight="bold")
        ax.set_xlabel("Positive margin vs nearest competing class")
        ax.grid(axis="x", alpha=0.22)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
    fig.suptitle("Top specific high-score multinomial drivers (Enet-multinomial LR)", fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)


def plot_top_strict_support(top_df: pd.DataFrame, selection: str, out_png: Path, out_pdf: Path, top_n: int) -> None:
    from matplotlib.patches import Patch

    data = top_df[
        top_df["selection"].eq(selection)
        & top_df["ranking"].eq("strict_typical_support_vs_nearest_competitor")
    ].copy()
    data = data[data["strict_typical_support_vs_nearest_competitor"] > 0].copy()
    clusters = sorted(data["cluster_L"].unique().tolist(), key=cluster_sort_key)
    short_labels = load_short_component_labels()
    ncols = 3
    nrows = int(np.ceil(len(clusters) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(20.5, 6.0 * nrows), sharex=False)
    axes = np.asarray(axes).reshape(-1)
    for ax, cluster in zip(axes, clusters):
        sub = data[data["cluster_L"].eq(cluster)].head(top_n).sort_values(
            "strict_typical_support_vs_nearest_competitor"
        )
        labels = [
            compact_label(code, label, short_labels=short_labels)
            for code, label in zip(sub["component_code"], sub["suggested_component_label"])
        ]
        colors = [
            "#CC6677" if str(direction).startswith("low_") else "#4477AA"
            for direction in sub["strict_support_direction"]
        ]
        ax.barh(labels, sub["strict_typical_support_vs_nearest_competitor"], color=colors)
        ax.set_title(CLUSTER_TITLES.get(cluster, cluster), fontweight="bold", fontsize=20)
        ax.set_xlabel("")
        ax.tick_params(axis="both", labelsize=18)
        ax.grid(axis="x", alpha=0.22)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
    for ax in axes[len(clusters):]:
        ax.axis("off")
    fig.suptitle("Enet-multinomial LR component support", fontweight="bold", fontsize=22)
    fig.supxlabel("Strict support vs nearest competing class", fontsize=18, y=0.025)
    fig.text(0.012, 0.986, "B", ha="left", va="top", fontsize=32, fontweight="bold")
    fig.legend(
        handles=[
            Patch(facecolor="#4477AA", label="high component score supports cluster"),
            Patch(facecolor="#CC6677", label="low component score supports cluster"),
        ],
        loc="upper right",
        bbox_to_anchor=(0.985, 0.99),
        frameon=False,
        fontsize=17,
    )
    fig.tight_layout(rect=(0.018, 0.045, 1, 0.92), h_pad=3.0, w_pad=3.4)
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)


def plot_confusion(cm: np.ndarray, labels: list[str], out_png: Path, out_pdf: Path) -> None:
    row_sums = cm.sum(axis=1, keepdims=True)
    norm = np.divide(cm, row_sums, out=np.zeros_like(cm, dtype=float), where=row_sums != 0)
    l_labels = [c_to_l(x) for x in labels]
    fig, ax = plt.subplots(figsize=(6.3, 5.4))
    im = ax.imshow(norm, cmap="Blues", vmin=0, vmax=max(1e-6, float(norm.max())))
    ax.set_xticks(np.arange(len(labels)))
    ax.set_xticklabels(l_labels)
    ax.set_yticks(np.arange(len(labels)))
    ax.set_yticklabels(l_labels)
    ax.set_xlabel("Predicted cluster")
    ax.set_ylabel("True cluster")
    ax.set_title("Held-out confusion matrix, row-normalized", fontweight="bold")
    for i in range(norm.shape[0]):
        for j in range(norm.shape[1]):
            ax.text(j, i, f"{norm[i, j]:.2f}\n{cm[i, j]}", ha="center", va="center", fontsize=8)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Fraction of true class")
    fig.tight_layout()
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    plt.close(fig)


def write_markdown_summary(
    path: Path,
    selected: pd.DataFrame,
    test_metrics: pd.DataFrame,
    top_df: pd.DataFrame,
    selection: str,
    args: argparse.Namespace,
) -> None:
    metric = test_metrics[test_metrics["selection"].eq(selection)].iloc[0]
    pos = top_df[top_df["selection"].eq(selection) & top_df["ranking"].eq("positive_specific_high_score_margin")]
    support = top_df[
        top_df["selection"].eq(selection) & top_df["ranking"].eq("strict_typical_support_vs_nearest_competitor")
    ]

    lines = [
        "# HLCA L1-L6 Multiclass Elastic-Net Logistic Interpretation",
        "",
        f"Date: {time.strftime('%Y-%m-%d')}",
        "",
        "This run fits an Enet-multinomial logistic regression model over the six",
        "confident HLCA Leiden consensus labels. Coefficients are interpreted after",
        "centering each component coefficient across classes, because only",
        "class-relative logits are meaningful in a softmax model.",
        "",
        "## Held-Out Performance",
        "",
        (
            f"Test balanced accuracy = {metric['test_balanced_accuracy']:.4f}; "
            f"macro F1 = {metric['test_macro_f1']:.4f}; "
            f"accuracy = {metric['test_accuracy']:.4f}; "
            f"nonzero coefficients in final all-cell fit = {int(metric['final_all_fit_n_nonzero_coefficients'])}."
        ),
        "",
        "## Top Specific High-Score Drivers",
        "",
    ]
    for cluster in sorted(pos["cluster_L"].unique().tolist(), key=cluster_sort_key):
        sub = pos[pos["cluster_L"].eq(cluster) & (pos["positive_margin_vs_nearest_competitor"] > 0)].head(6)
        bits = [
            f"{r.component_code} ({r.positive_margin_vs_nearest_competitor:.3g}; {clean_component_label(r.suggested_component_label)})"
            for r in sub.itertuples(index=False)
        ]
        lines.append(f"- {cluster}: " + " | ".join(bits))

    lines.extend(
        [
            "",
            "## Top Strict Typical Model/Data Support",
            "",
            "This uses the sign of the cluster-vs-global mean component deviation",
            "and the pairwise margin to the nearest competing class. It is stricter",
            "than coefficient size alone.",
            "",
        ]
    )
    for cluster in sorted(support["cluster_L"].unique().tolist(), key=cluster_sort_key):
        sub = support[
            support["cluster_L"].eq(cluster) & (support["strict_typical_support_vs_nearest_competitor"] > 0)
        ].head(6)
        bits = [
            f"{r.component_code} ({r.strict_typical_support_vs_nearest_competitor:.3g}; {r.strict_support_direction}; {clean_component_label(r.suggested_component_label)})"
            for r in sub.itertuples(index=False)
        ]
        lines.append(f"- {cluster}: " + " | ".join(bits))

    lines.extend(
        [
            "",
            "## Caveat",
            "",
            "This is a discriminative six-way model. It is more comprehensive than six",
            "separate one-vs-rest fits, but coefficient interpretation is still not a",
            "cell-state mechanism by itself. Components shared across related clusters",
            "can be downweighted even when they are biologically real.",
            "",
            "## Inputs",
            "",
            f"- Z NPZ: `{display_path(args.z_npz)}`",
            f"- Obs TSV: `{display_path(args.obs_tsv)}`",
            f"- Feature key: `{args.feature_key}`",
            f"- Label column: `{args.label_col}`",
            f"- Class weight: `{args.class_weight}`",
        ]
    )
    path.write_text("\n".join(lines) + "\n")


def parse_args() -> argparse.Namespace:
    root = default_root()
    task_dir = root / "pipeline/step13_hlca_multiclass_enet"
    default_z = (
        root
        / "results/step09_expression_projection/hlca_banovich_kropski"
        / "banovich_newP_corefiltered_for_leiden_precompute.npz"
    )
    default_obs = (
        root
        / "results/step12_hlca_leiden_consensus/consensus/final_labels/final_consensus_labels_threshold_0p95.tsv"
    )
    default_component = (
        root
        / "results/step09_expression_projection/hlca_banovich_kropski"
        / "hlca_banovich_kropski_seed021_corefiltered_component_core_overlap.tsv"
    )
    default_annotation = root / "results/step08_annotation_enrichment/component_go_reactome_rnacentral_theme_coverage_summary.tsv"
    parser = argparse.ArgumentParser(
        description="Fit a multiclass elastic-net logistic model for HLCA L1-L6 cluster interpretation."
    )
    parser.add_argument("--z-npz", default=os.environ.get("Z49_NPZ", str(default_z)))
    parser.add_argument(
        "--obs-tsv",
        default=os.environ.get(
            "OBS_TSV",
            str(default_obs),
        ),
    )
    parser.add_argument(
        "--component-metadata-tsv",
        default=os.environ.get("COMPONENT_METADATA_TSV", str(default_component)),
    )
    parser.add_argument("--annotation-tsv", default=os.environ.get("ANNOTATION_TSV", str(default_annotation)))
    parser.add_argument("--outdir", default=os.environ.get("OUTDIR", str(root / "results/step13_hlca_multiclass_enet")))
    parser.add_argument("--feature-key", default=os.environ.get("FEATURE_KEY", "X_leiden"))
    parser.add_argument("--label-col", default=os.environ.get("LABEL_COL", "leiden_final_label"))
    parser.add_argument("--exclude-labels", default=os.environ.get("EXCLUDE_LABELS", "uncertain"))
    parser.add_argument(
        "--c-values",
        default=os.environ.get(
            "LR_C_VALUES",
            "0.0001,0.0002,0.0003,0.0005,0.0007,0.001,0.0015,0.002,0.003,0.005,0.007,0.01,0.015,0.02,0.03,0.05,0.07,0.1",
        ),
    )
    parser.add_argument("--l1-ratios", default=os.environ.get("LR_L1_RATIOS", "0.9,1.0"))
    parser.add_argument("--cv-folds", type=int, default=int(os.environ.get("LR_CV_FOLDS", "4")))
    parser.add_argument("--test-size", type=float, default=float(os.environ.get("TEST_SIZE", "0.2")))
    parser.add_argument("--class-weight", default=os.environ.get("LR_CLASS_WEIGHT", "balanced"))
    parser.add_argument("--max-iter", type=int, default=int(os.environ.get("LR_MAX_ITER", "4000")))
    parser.add_argument("--tol", type=float, default=float(os.environ.get("LR_TOL", "0.001")))
    parser.add_argument("--random-state", type=int, default=int(os.environ.get("LR_RANDOM_STATE", "20260824")))
    parser.add_argument("--nonzero-tol", type=float, default=float(os.environ.get("NONZERO_TOL", "1e-8")))
    parser.add_argument("--max-train-cells", type=int, default=int(os.environ.get("MAX_TRAIN_CELLS", "0")))
    parser.add_argument("--top-n", type=int, default=int(os.environ.get("TOP_N", "10")))
    parser.add_argument(
        "--practical-deltas",
        default=os.environ.get("PRACTICAL_DELTAS", "0.005,0.01"),
        help=(
            "Comma-separated absolute balanced-accuracy deltas for practical-equivalence "
            "sparse selections. 0.005 means within 0.5 percentage points of the best CV "
            "balanced accuracy."
        ),
    )
    parser.add_argument(
        "--reuse-cv-grid",
        action="store_true",
        help="Reuse an existing multiclass_enet_cv_grid.tsv in --outdir and only refit selected/final models.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    z_npz = Path(args.z_npz)
    obs_tsv = Path(args.obs_tsv)
    component_tsv = Path(args.component_metadata_tsv)
    annotation_tsv = Path(args.annotation_tsv)
    outdir = Path(args.outdir)
    figdir = outdir / "figures"
    outdir.mkdir(parents=True, exist_ok=True)
    figdir.mkdir(parents=True, exist_ok=True)

    for path in [z_npz, obs_tsv, component_tsv]:
        require_file(path)

    exclude = {x.strip() for x in str(args.exclude_labels).split(",") if x.strip()}
    c_values = parse_float_list(args.c_values)
    l1_ratios = parse_float_list(args.l1_ratios)
    practical_deltas = parse_float_list(args.practical_deltas)
    class_weight = None if str(args.class_weight).lower() in {"", "none", "null"} else str(args.class_weight)

    with np.load(z_npz, allow_pickle=True) as zf:
        if args.feature_key not in zf.files:
            raise SystemExit(f"{args.feature_key!r} not found in {z_npz}; keys={zf.files}")
        x = np.asarray(zf[args.feature_key], dtype=np.float32)
        cell_ids = pd.Series(np.asarray(zf["cell_ids"]).astype(str), name="cell_id")

    obs_columns = pd.read_csv(obs_tsv, sep="\t", nrows=0).columns.tolist()
    if "cell_id" in obs_columns:
        obs = pd.read_csv(obs_tsv, sep="\t", usecols=["cell_id", args.label_col])
    elif "cell_index" in obs_columns:
        obs_raw = pd.read_csv(obs_tsv, sep="\t", usecols=["cell_index", args.label_col])
        idx = obs_raw["cell_index"].to_numpy(dtype=np.int64)
        if not np.array_equal(idx, np.arange(x.shape[0], dtype=np.int64)):
            raise SystemExit("cell_index order mismatch between consensus label TSV and NPZ")
        obs = pd.DataFrame({"cell_id": cell_ids.to_numpy(), args.label_col: obs_raw[args.label_col].astype(str)})
    else:
        raise SystemExit(f"Obs/label TSV must contain either cell_id or cell_index: {obs_tsv}")

    if len(obs) != x.shape[0]:
        raise SystemExit(f"Row mismatch: obs={len(obs):,}, X={x.shape[0]:,}")
    if not obs["cell_id"].astype(str).equals(cell_ids.astype(str)):
        raise SystemExit("cell_id order mismatch between obs TSV and NPZ")

    y_all_raw = obs[args.label_col].astype(str).to_numpy()
    keep = ~np.isin(y_all_raw, sorted(exclude))
    x_all = x[keep]
    y_all = y_all_raw[keep]
    cell_ids_all = cell_ids[keep].reset_index(drop=True).to_numpy()
    labels = sorted(np.unique(y_all).tolist(), key=cluster_sort_key)
    component = load_component_metadata(component_tsv, annotation_tsv, x_all.shape[1])

    split_input_indices = np.arange(y_all.size)
    train_idx, test_idx = train_test_split(
        split_input_indices,
        test_size=args.test_size,
        stratify=y_all,
        random_state=args.random_state,
    )
    if args.max_train_cells > 0:
        limited_rel = stratified_limit_indices(y_all[train_idx], args.max_train_cells, args.random_state)
        train_idx_for_cv = train_idx[limited_rel]
    else:
        train_idx_for_cv = train_idx

    x_train = x_all[train_idx_for_cv]
    y_train = y_all[train_idx_for_cv]
    x_test = x_all[test_idx]
    y_test = y_all[test_idx]

    print(
        "[input] "
        f"confident_cells={x_all.shape[0]:,} train_for_cv={x_train.shape[0]:,} "
        f"heldout_test={x_test.shape[0]:,} features={x_all.shape[1]:,}",
        flush=True,
    )
    print(f"[input] labels={labels}", flush=True)
    print(f"[grid] C={c_values}", flush=True)
    print(f"[grid] l1_ratio={l1_ratios} cv_folds={args.cv_folds} class_weight={class_weight}", flush=True)

    cv_path = outdir / "multiclass_enet_cv_grid.tsv"
    selected_path = outdir / "multiclass_enet_selected_models.tsv"
    t0 = time.time()
    if args.reuse_cv_grid and cv_path.exists() and cv_path.stat().st_size > 0:
        print(f"[cv] reusing {cv_path}", flush=True)
        cv_grid = pd.read_csv(cv_path, sep="\t")
    else:
        cv_grid = run_cv_grid(
            x_train,
            y_train,
            labels,
            c_values,
            l1_ratios,
            args.cv_folds,
            class_weight,
            args.max_iter,
            args.tol,
            args.random_state,
            args.nonzero_tol,
        )
    selected = select_models(cv_grid, practical_deltas)
    cv_grid.to_csv(cv_path, sep="\t", index=False)
    selected.to_csv(selected_path, sep="\t", index=False)

    long_parts = []
    test_metric_rows = []
    top_parts = []
    for row in selected.itertuples(index=False):
        selection = str(row.selection)
        c_value = float(row.C)
        l1_ratio = float(row.l1_ratio)
        print(f"[fit selected] {selection}: C={c_value:g} l1={l1_ratio:g}", flush=True)

        train_model, train_fit_seconds, train_warning = fit_model(
            x_train,
            y_train,
            c_value,
            l1_ratio,
            class_weight,
            args.max_iter,
            args.tol,
            args.random_state,
        )
        test_metrics = score_model(train_model, x_test, y_test, labels)
        test_pred = train_model.predict(x_test)
        test_prob = train_model.predict_proba(x_test)
        cm = confusion_matrix(y_test, test_pred, labels=labels)

        prediction = pd.DataFrame(
            {
                "cell_id": cell_ids_all[test_idx],
                "true_cluster_C": y_test,
                "true_cluster_L": [c_to_l(x) for x in y_test],
                "predicted_cluster_C": test_pred,
                "predicted_cluster_L": [c_to_l(x) for x in test_pred],
            }
        )
        for class_i, label in enumerate(labels):
            prediction[f"prob_{c_to_l(label)}"] = test_prob[:, class_i]
        pred_path = outdir / f"multiclass_enet_{selection}_heldout_predictions.tsv"
        prediction.to_csv(pred_path, sep="\t", index=False)

        report = classification_report(y_test, test_pred, labels=labels, output_dict=True, zero_division=0)
        report_df = pd.DataFrame(report).T.reset_index(names="label")
        report_df.to_csv(outdir / f"multiclass_enet_{selection}_heldout_classification_report.tsv", sep="\t", index=False)
        pd.DataFrame(cm, index=[c_to_l(x) for x in labels], columns=[c_to_l(x) for x in labels]).to_csv(
            outdir / f"multiclass_enet_{selection}_heldout_confusion_matrix.tsv",
            sep="\t",
        )
        plot_confusion(
            cm,
            labels,
            figdir / f"multiclass_enet_{selection}_heldout_confusion_matrix.png",
            figdir / f"multiclass_enet_{selection}_heldout_confusion_matrix.pdf",
        )

        final_model, final_fit_seconds, final_warning = fit_model(
            x_all,
            y_all,
            c_value,
            l1_ratio,
            class_weight,
            args.max_iter,
            args.tol,
            args.random_state,
        )
        long_df, wide_centered = coefficient_tables(final_model, labels, component, x_all, y_all, selection)
        long_parts.append(long_df)
        top = top_component_table(long_df, args.top_n)
        top_parts.append(top)

        wide_centered.to_csv(outdir / f"multiclass_enet_{selection}_centered_coefficients_wide.tsv", sep="\t")
        long_df.to_csv(outdir / f"multiclass_enet_{selection}_component_coefficients_long.tsv", sep="\t", index=False)
        plot_coefficient_heatmap(
            wide_centered,
            "Centered Enet-multinomial LR coefficients",
            figdir / f"multiclass_enet_{selection}_centered_coefficient_heatmap.png",
            figdir / f"multiclass_enet_{selection}_centered_coefficient_heatmap.pdf",
        )

        test_metric_rows.append(
            {
                "selection": selection,
                "C": c_value,
                "l1_ratio": l1_ratio,
                "train_fit_seconds": float(train_fit_seconds),
                "train_fit_convergence_warning": bool(train_warning),
                "final_all_fit_seconds": float(final_fit_seconds),
                "final_all_fit_convergence_warning": bool(final_warning),
                "train_fit_n_nonzero_coefficients": nonzero_count(train_model, args.nonzero_tol),
                "final_all_fit_n_nonzero_coefficients": nonzero_count(final_model, args.nonzero_tol),
                "heldout_predictions_tsv": display_path(pred_path),
                **{f"test_{k}": v for k, v in test_metrics.items()},
            }
        )

    coef_long = pd.concat(long_parts, ignore_index=True)
    top_df = pd.concat(top_parts, ignore_index=True)
    test_metrics = pd.DataFrame(test_metric_rows)

    coef_long_path = outdir / "multiclass_enet_component_coefficients_long.tsv"
    top_path = outdir / f"multiclass_enet_top{args.top_n}_components.tsv"
    test_metrics_path = outdir / "multiclass_enet_heldout_test_metrics.tsv"
    coef_long.to_csv(coef_long_path, sep="\t", index=False)
    top_df.to_csv(top_path, sep="\t", index=False)
    test_metrics.to_csv(test_metrics_path, sep="\t", index=False)

    primary_selection = "within_0p5pp_sparse" if "within_0p5pp_sparse" in set(selected["selection"]) else "one_se_sparse"
    plot_top_positive(
        top_df,
        primary_selection,
        figdir / f"multiclass_enet_{primary_selection}_top_positive_components.png",
        figdir / f"multiclass_enet_{primary_selection}_top_positive_components.pdf",
        min(6, args.top_n),
    )
    plot_top_strict_support(
        top_df,
        primary_selection,
        figdir / f"multiclass_enet_{primary_selection}_top_strict_support_components.png",
        figdir / f"multiclass_enet_{primary_selection}_top_strict_support_components.pdf",
        min(6, args.top_n),
    )

    markdown_path = outdir / "multiclass_enet_interpretation_summary.md"
    write_markdown_summary(markdown_path, selected, test_metrics, top_df, primary_selection, args)

    summary = {
        "script": display_path(Path(__file__).resolve()),
        "z_npz": display_path(z_npz),
        "obs_tsv": display_path(obs_tsv),
        "component_metadata_tsv": display_path(component_tsv),
        "annotation_tsv": display_path(annotation_tsv),
        "outdir": display_path(outdir),
        "feature_key": args.feature_key,
        "label_col": args.label_col,
        "excluded_labels": sorted(exclude),
        "class_weight": class_weight,
        "n_cells_confident": int(x_all.shape[0]),
        "n_cells_train_for_cv": int(x_train.shape[0]),
        "n_cells_heldout_test": int(x_test.shape[0]),
        "n_features": int(x_all.shape[1]),
        "labels_C": labels,
        "labels_L": [c_to_l(x) for x in labels],
        "c_values": c_values,
        "l1_ratios": l1_ratios,
        "practical_deltas": practical_deltas,
        "primary_selection": primary_selection,
        "cv_folds": int(args.cv_folds),
        "test_size": float(args.test_size),
        "max_iter": int(args.max_iter),
        "tol": float(args.tol),
        "random_state": int(args.random_state),
        "nonzero_tol": float(args.nonzero_tol),
        "max_train_cells": int(args.max_train_cells),
        "total_seconds": float(time.time() - t0),
        "outputs": {
            "cv_grid_tsv": display_path(cv_path),
            "selected_models_tsv": display_path(selected_path),
            "heldout_test_metrics_tsv": display_path(test_metrics_path),
            "component_coefficients_long_tsv": display_path(coef_long_path),
            "top_components_tsv": display_path(top_path),
            "interpretation_summary_md": display_path(markdown_path),
            "figures_dir": display_path(figdir),
        },
    }
    summary_path = outdir / "multiclass_enet_run_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")

    print(f"[done] wrote {cv_path}", flush=True)
    print(f"[done] wrote {selected_path}", flush=True)
    print(f"[done] wrote {test_metrics_path}", flush=True)
    print(f"[done] wrote {top_path}", flush=True)
    print(selected.to_string(index=False), flush=True)
    print(test_metrics.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
