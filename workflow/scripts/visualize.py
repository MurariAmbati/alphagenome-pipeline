#!/usr/bin/env python3
"""
visualize.py — Official AlphaGenome visualization wrapper.

Wraps alphagenome.visualization.plot functions:
  - plot_tracks()      — multi-track genomic signal plots
  - plot_contact_map() — Hi-C / contact map heatmaps
  - sashimi_plot()     — splice junction arcs
  - seqlogo()          — sequence logos from ISM scores

Also wraps alphagenome.visualization.plot_transcripts:
  - plot_transcripts() — gene model diagrams

Usage (standalone):
    python workflow/scripts/visualize.py --config config/config.yaml \
        --results-dir results --out-dir results/viz
"""

import sys
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from tqdm import tqdm

sys.path.insert(0, str(Path(__file__).resolve().parent))

from utils import setup_logging, load_config


def plot_interval_tracks(result_dir: str, interval_name: str, out_dir: str,
                         cfg: dict, log: logging.Logger):
    """
    Use official plot_tracks() to visualise predicted tracks for an interval.
    Reads saved .npy + .tsv files and builds the tracks dict.
    """
    from alphagenome.visualization import plot as ag_plot

    dpi = cfg.get("figure_dpi", 150)
    fig_width = cfg.get("figure_width", 20)
    track_height = cfg.get("track_height", 1.5)

    npy_files = sorted(Path(result_dir).glob(f"{interval_name}_*_values.npy"))
    if not npy_files:
        log.info(f"  No track files found for {interval_name}")
        return

    tracks = {}
    for vp in npy_files:
        # Extract modality name: {name}_{modality}_values.npy
        stem = vp.stem.replace("_values", "")
        modality = stem.replace(f"{interval_name}_", "")
        vals = np.load(str(vp))
        # For plot_tracks, values should be 1D or we take the mean across tracks
        if vals.ndim == 2:
            # Use mean signal across all tracks for overview
            tracks[f"{modality} (mean)"] = vals.mean(axis=1)
            # Also plot top-3 tracks individually
            meta_path = str(vp).replace("_values.npy", "_metadata.tsv")
            if Path(meta_path).exists():
                meta = pd.read_csv(meta_path, sep="\t")
                n_show = min(3, vals.shape[1])
                for i in range(n_show):
                    label = meta.iloc[i, 0] if len(meta) > i else f"track_{i}"
                    tracks[f"{modality}: {label}"] = vals[:, i]
        else:
            tracks[modality] = vals

    if not tracks:
        return

    log.info(f"  Plotting {len(tracks)} tracks for {interval_name}")
    fig = ag_plot.plot_tracks(
        tracks,
        title=interval_name,
        fig_width=fig_width,
        fig_track_height=track_height,
    )
    out_path = f"{out_dir}/{interval_name}_tracks.png"
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    log.info(f"  → {out_path}")


def plot_variant_diff(result_dir: str, variant_id: str, out_dir: str,
                      cfg: dict, log: logging.Logger):
    """
    Plot ref vs alt track differences for a predicted variant.
    """
    from alphagenome.visualization import plot as ag_plot

    dpi = cfg.get("figure_dpi", 150)

    ref_dir = Path(result_dir) / variant_id / "reference"
    alt_dir = Path(result_dir) / variant_id / "alternate"

    if not ref_dir.exists() or not alt_dir.exists():
        return

    ref_npys = sorted(ref_dir.glob("ref_*_values.npy"))
    tracks = {}
    for ref_npy in ref_npys:
        modality = ref_npy.stem.replace("ref_", "").replace("_values", "")
        alt_npy = alt_dir / ref_npy.name.replace("ref_", "alt_")
        if not alt_npy.exists():
            continue

        ref_vals = np.load(str(ref_npy))
        alt_vals = np.load(str(alt_npy))

        if ref_vals.ndim == 2:
            ref_mean = ref_vals.mean(axis=1)
            alt_mean = alt_vals.mean(axis=1)
        else:
            ref_mean = ref_vals
            alt_mean = alt_vals

        tracks[f"{modality} REF"] = ref_mean
        tracks[f"{modality} ALT"] = alt_mean
        tracks[f"{modality} DIFF (ALT-REF)"] = alt_mean - ref_mean

    if not tracks:
        return

    log.info(f"  Plotting ref/alt diff for {variant_id}")
    fig = ag_plot.plot_tracks(
        tracks,
        title=f"{variant_id} — Ref vs Alt",
        fig_width=cfg.get("figure_width", 20),
    )
    out_path = f"{out_dir}/{variant_id}_diff.png"
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    log.info(f"  → {out_path}")


def plot_contact_maps(result_dir: str, out_dir: str, cfg: dict, log: logging.Logger):
    """Plot any saved contact maps using official plot_contact_map()."""
    from alphagenome.visualization import plot as ag_plot

    dpi = cfg.get("figure_dpi", 150)

    cm_files = sorted(Path(result_dir).rglob("*_contact_maps.tsv"))
    for cm_file in cm_files:
        name = cm_file.stem.replace("_contact_maps", "")
        log.info(f"  Plotting contact map: {name}")
        cm_df = pd.read_csv(str(cm_file), sep="\t", index_col=0)
        fig, ax = plt.subplots(figsize=(8, 8))
        ag_plot.plot_contact_map(cm_df, ax=ax)
        ax.set_title(name)
        out_path = f"{out_dir}/{name}_contact_map.png"
        Path(out_path).parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
        plt.close(fig)
        log.info(f"  → {out_path}")


def plot_ism_logos(ism_dir: str, out_dir: str, cfg: dict, log: logging.Logger):
    """Generate sequence logos from ISM results using seqlogo()."""
    from alphagenome.visualization import plot as ag_plot

    dpi = cfg.get("figure_dpi", 150)

    # Look for ISM matrix .npy files
    matrix_files = sorted(Path(ism_dir).glob("*_ism_matrix.npy"))
    for mf in matrix_files:
        name = mf.stem.replace("_ism_matrix", "")
        log.info(f"  Plotting ISM seqlogo: {name}")
        matrix = np.load(str(mf))
        fig, ax = plt.subplots(figsize=(max(8, matrix.shape[0] * 0.15), 3))
        ag_plot.seqlogo(matrix, ax=ax)
        ax.set_title(f"ISM: {name}")
        out_path = f"{out_dir}/{name}_seqlogo.png"
        Path(out_path).parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
        plt.close(fig)
        log.info(f"  → {out_path}")


def main(results_dir: str, out_dir: str, cfg: dict, log_file: str = None):
    setup_logging(log_file)
    log = logging.getLogger("visualize")

    Path(out_dir).mkdir(parents=True, exist_ok=True)

    # --- 1. Interval track plots ---
    intervals_dir = Path(results_dir) / "intervals"
    if intervals_dir.exists():
        done_files = sorted(intervals_dir.glob("*.done"))
        for df in tqdm(done_files, desc="Plotting intervals"):
            interval_name = df.stem
            plot_interval_tracks(
                str(intervals_dir), interval_name,
                f"{out_dir}/intervals", cfg, log
            )

    # --- 2. Variant diff plots ---
    vpred_dir = Path(results_dir) / "variant_predictions"
    if vpred_dir.exists():
        done_files = sorted(vpred_dir.glob("*.done"))
        for df in tqdm(done_files, desc="Plotting variant diffs"):
            variant_id = df.stem
            plot_variant_diff(
                str(vpred_dir), variant_id,
                f"{out_dir}/variants", cfg, log
            )

    # --- 3. Contact maps ---
    plot_contact_maps(results_dir, f"{out_dir}/contact_maps", cfg, log)

    # --- 4. ISM sequence logos ---
    ism_dir = Path(results_dir) / "ism"
    if ism_dir.exists():
        plot_ism_logos(str(ism_dir), f"{out_dir}/ism", cfg, log)

    log.info(f"✓ All visualizations saved to {out_dir}")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Official AlphaGenome visualizations")
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--results-dir", default="results")
    parser.add_argument("--out-dir", default="results/viz")
    args = parser.parse_args()

    cfg = load_config(args.config)
    main(args.results_dir, args.out_dir, cfg)
