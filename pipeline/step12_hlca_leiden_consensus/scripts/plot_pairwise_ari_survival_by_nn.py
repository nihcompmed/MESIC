#!/usr/bin/env python3
"""Plot Step12d exact pairwise-ARI survival curves by graph size.

Inputs:
    Candidate setting tables, exact-pairwise chunk manifests, and generated ARI
    chunk NPZ files under the pairwise-ARI directory.

Outputs:
    ``pairwise_ari_survival_plot_summary.tsv`` plus optional PNG/PDF diagnostic
    plots under the ignored pairwise figure directory.

Role:
    Diagnostic collection/plotting script. It reads existing exact ARI chunks
    and does not run Leiden or compute missing chunks.
"""

from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path.cwd() / ".mplconfig"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


COLORS = {
    5: "#3B6FA8",
    6: "#D96C21",
    7: "#6A994E",
    8: "#7B2CBF",
}


def parse_setting_ids() -> list[str]:
    return [x.strip() for x in os.environ["EXACT_PAIRWISE_SETTING_IDS"].split(",") if x.strip()]


def survival_steps(values: np.ndarray, xmin: float = 0.80, xmax: float = 1.00) -> tuple[np.ndarray, np.ndarray]:
    values = np.sort(values[np.isfinite(values)])
    if values.size == 0:
        raise ValueError("No finite ARI values.")
    unique = np.unique(values[(values >= xmin) & (values <= xmax)])
    x = np.concatenate(([xmin], unique, [xmax]))
    left = np.searchsorted(values, x, side="left")
    y = (values.size - left) / values.size
    return x, y


def load_ari(setting_id: str, manifest: pd.DataFrame, chunk_root: Path) -> np.ndarray:
    chunks = manifest[manifest["setting_id"] == setting_id].sort_values("chunk_index")
    if chunks.empty:
        raise SystemExit(f"No exact pairwise chunks listed for {setting_id}")
    arrays = []
    missing = []
    for chunk in chunks.itertuples(index=False):
        path = chunk_root / setting_id / f"exact_pairwise_ari__{setting_id}__chunk{int(chunk.chunk_index):04d}.npz"
        if not path.exists() or path.stat().st_size == 0:
            missing.append(str(path))
            continue
        with np.load(path) as zf:
            arrays.append(np.asarray(zf["ari"], dtype=np.float64))
    if missing:
        raise SystemExit(f"Missing {len(missing)} chunk files for {setting_id}; first: {missing[0]}")
    return np.concatenate(arrays)


def main() -> None:
    outdir = Path(os.environ["OUTDIR"])
    summary_dir = Path(os.environ["SUMMARY_DIR"])
    fig_dir = Path(os.environ["FIGURE_DIR"])
    fig_dir.mkdir(parents=True, exist_ok=True)

    settings = pd.read_csv(os.environ["CANDIDATE_SETTINGS_TSV"], sep="\t")
    manifest = pd.read_csv(summary_dir / "exact_pairwise_swarm_manifest.tsv", sep="\t")
    chunk_root = outdir / "exact_pairwise_chunks"
    setting_ids = parse_setting_ids()
    settings = settings[settings["setting_id"].isin(setting_ids)].copy()
    if settings.empty:
        raise SystemExit("No candidate settings match EXACT_PAIRWISE_SETTING_IDS.")

    ari_by_setting = {setting_id: load_ari(setting_id, manifest, chunk_root) for setting_id in setting_ids}
    rows = []
    for setting in settings.itertuples(index=False):
        ari = ari_by_setting[setting.setting_id]
        rows.append(
            {
                "setting_id": setting.setting_id,
                "n_neighbors": int(setting.n_neighbors),
                "resolution": float(setting.resolution),
                "n_clusters_mode": int(setting.n_clusters_mode),
                "n_pairs": int(len(ari)),
                "frac_ari_ge_0p95": float((ari >= 0.95).mean()),
                "frac_ari_ge_0p90": float((ari >= 0.90).mean()),
                "median_ari": float(np.median(ari)),
                "p05_ari": float(np.quantile(ari, 0.05)),
            }
        )
    plot_summary = pd.DataFrame(rows).sort_values(["n_neighbors", "n_clusters_mode", "resolution"])
    plot_summary.to_csv(summary_dir / "pairwise_ari_survival_plot_summary.tsv", sep="\t", index=False)

    nns = sorted(settings["n_neighbors"].unique())
    fig, axes = plt.subplots(2, 3, figsize=(16.5, 8.3), dpi=220, sharex=True, sharey=True)
    axes_flat = axes.ravel()
    for ax, nn in zip(axes_flat, nns):
        sub = settings[settings["n_neighbors"] == nn].sort_values(["n_clusters_mode", "resolution"])
        for setting in sub.itertuples(index=False):
            k = int(setting.n_clusters_mode)
            ari = ari_by_setting[setting.setting_id]
            x, y = survival_steps(ari)
            frac95 = float((ari >= 0.95).mean())
            label = f"k={k}, r={float(setting.resolution):g}, >=0.95 {100 * frac95:.1f}%"
            ax.step(x, 100 * y, where="pre", color=COLORS.get(k, "#555555"), lw=1.3, label=label)
            ax.scatter([0.95], [100 * frac95], s=18, color=COLORS.get(k, "#555555"), edgecolor="white", linewidth=0.4)
        ax.axvline(0.95, color="#6B7280", lw=0.7, linestyle=(0, (3, 3)))
        ax.set_title(f"nn={int(nn)}", loc="left", fontsize=12, fontweight="bold", pad=6)
        ax.set_xlim(0.80, 1.005)
        ax.set_ylim(0, 102)
        ax.set_xticks([0.80, 0.85, 0.90, 0.95, 1.00])
        ax.set_yticks([0, 25, 50, 75, 100])
        ax.grid(axis="y", color="#E5E7EB", linewidth=0.6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("#9CA3AF")
        ax.spines["bottom"].set_color("#9CA3AF")
        ax.tick_params(color="#9CA3AF", labelcolor="#111827", width=0.8)
        ax.legend(frameon=False, fontsize=7.5, loc="lower left")

    for ax in axes[:, 0]:
        ax.set_ylabel("Seed pairs with ARI >= threshold (%)")
    for ax in axes[-1, :]:
        ax.set_xlabel("ARI threshold")
    for ax in axes_flat[len(nns) :]:
        ax.axis("off")
    fig.suptitle("Seed-to-seed assignment stability by graph n_neighbors", x=0.06, ha="left", fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(fig_dir / "pairwise_ari_survival_by_nn.png", bbox_inches="tight", pad_inches=0.08)
    fig.savefig(fig_dir / "pairwise_ari_survival_by_nn.pdf", bbox_inches="tight", pad_inches=0.08)
    print(fig_dir / "pairwise_ari_survival_by_nn.png")
    print(fig_dir / "pairwise_ari_survival_by_nn.pdf")


if __name__ == "__main__":
    main()
