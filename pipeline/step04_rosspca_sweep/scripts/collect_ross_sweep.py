#!/usr/bin/env python
"""Collect Step04 RossPCA sweep metrics into generated summary tables.

Inputs are:

    results/step04_rosspca_sweep/manifest/rosspca_run_manifest.tsv
    results/step04_rosspca_sweep/fits/<fit_tag>/lambda_sweep_metrics.json
    results/step04_rosspca_sweep/fits/<fit_tag>/component_summary.tsv
    results/step04_rosspca_sweep/pca_baseline/lambda_sweep_metrics.json

The collector requires all 404 RossPCA fit metrics unless `--allow-partial` is
given. It writes the sweep-level metrics table, grouped lambda/init summaries,
component-level metrics, ordinary PCA baseline metrics, a combined
model-selection table, and collection metadata under:

    results/step04_rosspca_sweep/summary/

The combined model-selection table contains all RossPCA candidate rows plus
the ordinary PCA baseline. It does not itself mark the selected fit; selection
is defined by the rule documented in the Step04 README, plotted by the Step04
figure script, and exported by Step05.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import statistics as st
from collections import defaultdict
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_OUTBASE = REPO_ROOT / "results" / "step04_rosspca_sweep"


def report_path(value):
    text = str(value)
    path = Path(text)
    if path.is_absolute():
        try:
            return str(path.relative_to(REPO_ROOT))
        except ValueError:
            pass
    if "redopipeline/results/04_rosspca_sweep/" in text:
        return "results/step04_rosspca_sweep/" + text.split(
            "redopipeline/results/04_rosspca_sweep/", 1
        )[1]
    if "redopipeline/results/01_pubmedbert_m/" in text:
        return "results/step02_pubmedbert_embedding/" + text.split(
            "redopipeline/results/01_pubmedbert_m/", 1
        )[1]
    return text


def normalize_report_paths(row):
    out = dict(row)
    for key, value in list(out.items()):
        if key.endswith("_path") or key.endswith("_dir") or key in {"fit_dir", "npz_path"}:
            out[key] = report_path(value)
    return out


def read_json(path):
    with Path(path).open() as handle:
        return json.load(handle)


def read_tsv(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fieldnames=None):
    rows = list(rows)
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = []
        for row in rows:
            for key in row:
                if key not in fieldnames:
                    fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def f(row, key):
    value = row.get(key, "")
    return float(value) if value not in ("", None) else None


def quantile(values, q):
    values = sorted(v for v in values if v is not None)
    if not values:
        return ""
    pos = (len(values) - 1) * q
    lo = int(pos)
    hi = min(lo + 1, len(values) - 1)
    frac = pos - lo
    return values[lo] * (1 - frac) + values[hi] * frac


def mean(values):
    values = [v for v in values if v is not None]
    return st.mean(values) if values else ""


def median(values):
    values = [v for v in values if v is not None]
    return st.median(values) if values else ""


def read_time_v(path):
    path = Path(path)
    if not path.exists():
        return {}
    key_map = {
        "User time (seconds)": "time_user_seconds",
        "System time (seconds)": "time_system_seconds",
        "Percent of CPU this job got": "time_cpu_percent",
        "Maximum resident set size (kbytes)": "time_max_rss_kb",
        "Exit status": "time_exit_status",
    }
    out = {}
    for line in path.read_text(errors="replace").splitlines():
        line = line.strip()
        if line.startswith("Elapsed (wall clock) time"):
            value = line.split("):", 1)[1].strip() if "):" in line else line.rsplit(":", 1)[1].strip()
            out["time_wall_clock"] = value
            out["time_wall_seconds"] = wall_to_seconds(value)
            continue
        if ":" not in line:
            continue
        key, value = line.split(":", 1)
        key = key.strip()
        value = value.strip()
        if key not in key_map:
            continue
        out_key = key_map[key]
        if out_key == "time_cpu_percent":
            out[out_key] = value
        else:
            try:
                out[out_key] = float(value) if "." in value else int(value)
            except ValueError:
                out[out_key] = value
    if "time_max_rss_kb" in out:
        out["time_max_rss_gb"] = float(out["time_max_rss_kb"]) / 1024 / 1024
    return out


def wall_to_seconds(value):
    parts = value.split(":")
    try:
        if len(parts) == 2:
            minutes, seconds = parts
            return int(minutes) * 60 + float(seconds)
        if len(parts) == 3:
            hours, minutes, seconds = parts
            return int(hours) * 3600 + int(minutes) * 60 + float(seconds)
    except ValueError:
        return ""
    return ""


def parse_args():
    ap = argparse.ArgumentParser(description="Collect Step 04 RossPCA sweep outputs.")
    ap.add_argument("--outbase", default=os.environ.get("ROSS_OUTBASE", str(DEFAULT_OUTBASE)))
    ap.add_argument(
        "--source-outbase",
        default=None,
        help="Read manifest and per-fit metrics from this outbase but write summaries to --outbase.",
    )
    ap.add_argument("--allow-partial", action="store_true")
    return ap.parse_args()


def resolve_under(base, value):
    path = Path(value)
    return path if path.is_absolute() else Path(base) / path


def main():
    args = parse_args()
    outbase = Path(args.outbase)
    source_outbase = Path(args.source_outbase) if args.source_outbase else outbase
    summary_dir = outbase / "summary"
    summary_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = source_outbase / "manifest" / "rosspca_run_manifest.tsv"
    if not manifest_path.exists():
        raise FileNotFoundError(manifest_path)

    manifest = read_tsv(manifest_path)
    rows = []
    missing = []
    for run in manifest:
        metrics_path = resolve_under(source_outbase, run["expected_metrics"])
        outdir = resolve_under(source_outbase, run["outdir"])
        if not metrics_path.exists():
            missing.append(run)
            continue
        row = normalize_report_paths(read_json(metrics_path))
        row["run_index"] = int(run["run_index"])
        row["fit_tag"] = run["fit_tag"]
        row.update(read_time_v(outdir / "time_v.txt"))
        rows.append(row)

    if missing and not args.allow_partial:
        examples = ", ".join(r["fit_tag"] for r in missing[:10])
        raise SystemExit(f"Missing {len(missing)} RossPCA fit metrics. Examples: {examples}")

    rows.sort(key=lambda r: (float(r["lambda_score"]), str(r.get("init", "")), int(r.get("seed", 0))))
    write_tsv(summary_dir / "rosspca_sweep_metrics.tsv", rows)

    comp_rows = []
    for run in manifest:
        comp_path = resolve_under(source_outbase, run["outdir"]) / "component_summary.tsv"
        if comp_path.exists():
            for row in read_tsv(comp_path):
                row["run_index"] = run["run_index"]
                comp_rows.append(row)
    if comp_rows:
        write_tsv(summary_dir / "rosspca_sweep_component_metrics.tsv", comp_rows)

    grouped = defaultdict(list)
    for row in rows:
        grouped[(int(row["k"]), float(row["lambda_score"]), str(row.get("init", "")))].append(row)
    group_rows = []
    for (k, lambda_score, init), group in sorted(grouped.items()):
        core = [f(r, "iter_pr_count_median") for r in group]
        energy = [f(r, "iter_energy_retained_median") for r in group]
        one_pr = [f(r, "one_time_pr_count_median") for r in group]
        wall = [f(r, "time_wall_seconds") for r in group]
        rss = [f(r, "time_max_rss_gb") for r in group]
        group_rows.append(
            {
                "k": k,
                "lambda_score": lambda_score,
                "init": init,
                "n_runs": len(group),
                "median_core_size_median": median(core),
                "median_core_size_mean": mean(core),
                "median_core_size_q25": quantile(core, 0.25),
                "median_core_size_q75": quantile(core, 0.75),
                "median_energy_median": median(energy),
                "median_energy_mean": mean(energy),
                "median_energy_q25": quantile(energy, 0.25),
                "median_energy_q75": quantile(energy, 0.75),
                "one_time_pr_count_median": median(one_pr),
                "time_wall_seconds_mean": mean(wall),
                "time_max_rss_gb_mean": mean(rss),
                "time_max_rss_gb_max": max([v for v in rss if v is not None], default=""),
            }
        )
    write_tsv(summary_dir / "rosspca_sweep_group_summary.tsv", group_rows)

    pca_dir = source_outbase / "pca_baseline"
    pca_metrics_path = pca_dir / "lambda_sweep_metrics.json"
    pca_rows = []
    if pca_metrics_path.exists():
        pca_row = normalize_report_paths(read_json(pca_metrics_path))
        pca_row["fit_tag"] = "ordinary_pca"
        pca_row.update(read_time_v(pca_dir / "time_v.txt"))
        pca_rows.append(pca_row)
        write_tsv(summary_dir / "pca_baseline_metrics.tsv", pca_rows)
    elif not args.allow_partial:
        raise SystemExit(f"Missing PCA baseline metrics: {pca_metrics_path}")

    selection_rows = []
    for row in rows:
        selection_rows.append(
            {
                "fit_tag": row.get("fit_tag", Path(row.get("fit_dir", "")).name),
                "model_type": "rosspca",
                "k": row["k"],
                "lambda_score": row["lambda_score"],
                "lambda_ortho": row.get("lambda_ortho", ""),
                "init": row.get("init", ""),
                "seed": row.get("seed", ""),
                "median_core_size": row["iter_pr_count_median"],
                "median_energy_retained": row["iter_energy_retained_median"],
                "one_time_pr_count_median": row["one_time_pr_count_median"],
                "w_gram_fro_error_per_component": row["w_gram_fro_error_per_component"],
                "fit_dir": report_path(row["fit_dir"]),
            }
        )
    for row in pca_rows:
        selection_rows.append(
            {
                "fit_tag": "ordinary_pca",
                "model_type": "ordinary_pca",
                "k": row["k"],
                "lambda_score": "",
                "lambda_ortho": "",
                "init": "ordinary_pca",
                "seed": row.get("seed", ""),
                "median_core_size": row["iter_pr_count_median"],
                "median_energy_retained": row["iter_energy_retained_median"],
                "one_time_pr_count_median": row["one_time_pr_count_median"],
                "w_gram_fro_error_per_component": row["w_gram_fro_error_per_component"],
                "fit_dir": report_path(row["fit_dir"]),
            }
        )
    write_tsv(summary_dir / "combined_model_selection_points.tsv", selection_rows)

    metadata = {
        "manifest_path": report_path(outbase / "manifest" / "rosspca_run_manifest.tsv"),
        "source_manifest_path": report_path(manifest_path),
        "n_manifest_runs": len(manifest),
        "n_rosspca_metrics_found": len(rows),
        "n_rosspca_missing": len(missing),
        "n_pca_baseline_metrics_found": len(pca_rows),
        "summary_dir": report_path(summary_dir),
    }
    (summary_dir / "collect_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
