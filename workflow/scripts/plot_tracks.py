#!/usr/bin/env python3
"""
plot_tracks.py — Summary visualisations using both custom and official plots.

Creates:
  - Per-interval signal heatmaps (seaborn)
  - Per-variant score bar charts + heatmaps
  - Interval score summary plots

Usage (Snakemake):
    Called by the plots rule.
"""

import sys
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from tqdm import tqdm

sys.path.insert(0, str(Path(__file__).resolve().parent))

from utils import setup_logging


# ---------------------------------------------------------------------------
# Interval signal plots
# ---------------------------------------------------------------------------

def plot_interval_signal(values_path: str, metadata_path: str, out_png: str):
    """Heatmap of tracks × genomic position for one interval + one modality."""
    vals = np.load(values_path)
    meta = pd.read_csv(metadata_path, sep="\t")

    n_pos, n_tracks = vals.shape
    bin_size = max(1, n_pos // 1000)
    binned = vals[: n_pos - n_pos % bin_size].reshape(-1, bin_size, n_tracks).mean(axis=1)

    fig, ax = plt.subplots(figsize=(14, max(3, n_tracks * 0.35)))
    sns.heatmap(
        binned.T,
        ax=ax,
        cmap="viridis",
        xticklabels=False,
        yticklabels=meta.iloc[:, 0].tolist() if len(meta) <= 40 else False,
    )
    ax.set_xlabel(f"Genomic position (binned ×{bin_size})")
    ax.set_ylabel("Track")
    ax.set_title(Path(values_path).stem.replace("_values", ""))
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Variant score plots
# ---------------------------------------------------------------------------

def plot_variant_scores(scores_path: str, out_dir: str):
    """Bar charts of variant scores (raw + quantile) grouped by output type."""
    df = pd.read_csv(scores_path, sep="\t")
    if df.empty:
        return

    Path(out_dir).mkdir(parents=True, exist_ok=True)

    if "raw_score" in df.columns:
        fig, ax = plt.subplots(figsize=(12, 6))
        order = (
            df.groupby("variant_id")["raw_score"]
            .apply(lambda s: s.abs().max())
            .sort_values(ascending=False).index
        )
        sns.boxplot(data=df, x="variant_id", y="raw_score", order=order, ax=ax)
        ax.set_title("Variant raw scores (all modalities)")
        ax.tick_params(axis="x", rotation=45)
        fig.tight_layout()
        fig.savefig(f"{out_dir}/variant_raw_scores.png", dpi=150)
        plt.close(fig)

    if "quantile_score" in df.columns:
        fig, ax = plt.subplots(figsize=(12, 6))
        sns.boxplot(data=df, x="variant_id", y="quantile_score", ax=ax)
        ax.set_title("Variant quantile scores (all modalities)")
        ax.tick_params(axis="x", rotation=45)
        fig.tight_layout()
        fig.savefig(f"{out_dir}/variant_quantile_scores.png", dpi=150)
        plt.close(fig)

    if "output_type" in df.columns and "raw_score" in df.columns:
        pivot = df.pivot_table(
            index="variant_id", columns="output_type", values="raw_score", aggfunc="mean"
        )
        if pivot.shape[0] > 1:
            fig, ax = plt.subplots(figsize=(10, max(3, len(pivot) * 0.4)))
            sns.heatmap(pivot, annot=True, fmt=".2f", cmap="RdBu_r", center=0, ax=ax)
            ax.set_title("Mean raw score: variant × output type")
            fig.tight_layout()
            fig.savefig(f"{out_dir}/variant_score_heatmap.png", dpi=150)
            plt.close(fig)


# ---------------------------------------------------------------------------
# Interval score plots
# ---------------------------------------------------------------------------

def plot_interval_scores(scores_path: str, out_dir: str):
    """Plot interval scores if available."""
    if not Path(scores_path).exists():
        return

    df = pd.read_csv(scores_path, sep="\t")
    if df.empty:
        return

    Path(out_dir).mkdir(parents=True, exist_ok=True)

    if "raw_score" in df.columns and "interval_name" in df.columns:
        fig, ax = plt.subplots(figsize=(12, 6))
        sns.boxplot(data=df, x="interval_name", y="raw_score", ax=ax)
        ax.set_title("Interval scores (all scorers)")
        ax.tick_params(axis="x", rotation=45)
        fig.tight_layout()
        fig.savefig(f"{out_dir}/interval_scores.png", dpi=150)
        plt.close(fig)


# ---------------------------------------------------------------------------
# Entry-point
# ---------------------------------------------------------------------------

def main(results_dir: str, out_dir: str, log_file: str | None = None):
    setup_logging(log_file)
    log = logging.getLogger("plot_tracks")

    Path(out_dir).mkdir(parents=True, exist_ok=True)

    # --- Interval signal plots ---
    intervals_dir = Path(results_dir) / "intervals"
    if intervals_dir.exists():
        npy_files = sorted(intervals_dir.glob("*_values.npy"))
        for vp in tqdm(npy_files, desc="Plotting intervals"):
            mp = str(vp).replace("_values.npy", "_metadata.tsv")
            if Path(mp).exists():
                png = Path(out_dir) / f"{vp.stem.replace('_values', '')}_heatmap.png"
                log.info(f"Plotting {vp.stem} → {png}")
                try:
                    plot_interval_signal(str(vp), mp, str(png))
                except Exception as e:
                    log.warning(f"  Failed to plot {vp.stem}: {e}")

    # --- Variant score plots ---
    scores_file = Path(results_dir) / "variants" / "all_scores.tsv"
    if scores_file.exists():
        log.info(f"Plotting variant scores from {scores_file}")
        plot_variant_scores(str(scores_file), str(Path(out_dir) / "variants"))

    # --- Interval score plots ---
    int_scores = Path(results_dir) / "interval_scores" / "all_interval_scores.tsv"
    if int_scores.exists():
        log.info(f"Plotting interval scores from {int_scores}")
        plot_interval_scores(str(int_scores), str(Path(out_dir) / "interval_scores"))

    log.info(f"✓ All plots saved to {out_dir}")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Generate summary plots")
    parser.add_argument("--results-dir", default="results")
    parser.add_argument("--out-dir", default="results/plots")
    args = parser.parse_args()

    main(args.results_dir, args.out_dir)
