#!/usr/bin/env python3
"""
fold_intervals.py — Retrieve train/valid/test fold intervals for benchmarking.

Uses alphagenome.data.fold_intervals to get the official data splits used
during AlphaGenome training. Useful for:
  - Evaluating model performance on held-out test regions
  - Comparing with published benchmarks
  - Ensuring predictions are on unseen regions

Usage (standalone):
    python workflow/scripts/fold_intervals.py --config config/config.yaml \
        --subset test --out-dir results/fold_intervals
"""

import sys
import logging
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from utils import setup_logging, load_config, resolve_organism


def main(cfg: dict, out_dir: str, log_file: str = None):
    setup_logging(log_file)
    log = logging.getLogger("fold_intervals")

    from alphagenome.data import fold_intervals as fi

    subset_str = cfg.get("fold_subset", "").lower()
    if not subset_str:
        log.info("fold_subset not set — skipping fold interval retrieval")
        return

    subset_map = {
        "train": fi.Subset.TRAIN,
        "valid": fi.Subset.VALID,
        "test": fi.Subset.TEST,
    }
    if subset_str not in subset_map:
        raise ValueError(f"Invalid fold_subset '{subset_str}'. Use: train, valid, test")

    subset = subset_map[subset_str]

    # Get model version
    model_version = cfg.get("model_version")
    if model_version is None:
        # Need to get the default model version from the client
        from alphagenome.models import dna_client
        log.info("Getting default model version …")
        # Use get_all_folds to check available folds
        all_folds = fi.get_all_folds()
        log.info(f"Available folds: {all_folds}")

    organism = resolve_organism(cfg)

    log.info(f"Retrieving {subset_str} fold intervals for {organism.name} …")

    try:
        fold_names = fi.get_fold_names(model_version=model_version, subset=subset)
        log.info(f"  Fold names: {fold_names}")

        fold_df = fi.get_fold_intervals(
            model_version=model_version,
            organism=organism,
            subset=subset,
        )
        log.info(f"  Retrieved {len(fold_df)} fold intervals")

        Path(out_dir).mkdir(parents=True, exist_ok=True)
        out_path = f"{out_dir}/{subset_str}_fold_intervals.tsv"
        fold_df.to_csv(out_path, sep="\t", index=False)
        log.info(f"✓ Saved → {out_path}")

    except Exception as e:
        log.warning(f"Could not retrieve fold intervals: {e}")
        log.info("This may require a specific model_version in config.")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Retrieve fold intervals")
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--out-dir", default="results/fold_intervals")
    args = parser.parse_args()

    cfg = load_config(args.config)
    main(cfg, args.out_dir)
