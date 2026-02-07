#!/usr/bin/env python3
"""
score_interval.py — Score genomic intervals using interval scorers.

Unlike predict_interval.py which returns raw tracks, score_interval uses
the score_interval / score_intervals API to compute summary statistics
(e.g. GeneMaskScorer for RNA-seq expression levels).

Returns AnnData objects which are tidied into TSV tables.

Supports:
  1. Single mode (--interval-name): score one interval from BED.
  2. Batch mode (--batch): score all intervals using score_intervals()
     with parallel workers.

Usage (standalone):
    python workflow/scripts/score_interval.py --config config/config.yaml \
        --interval-name SORT1_locus --output results/interval_scores/SORT1_locus.tsv

    python workflow/scripts/score_interval.py --config config/config.yaml \
        --batch --output results/interval_scores/all_interval_scores.tsv
"""

import sys
import logging
from pathlib import Path

import pandas as pd
from tqdm import tqdm

sys.path.insert(0, str(Path(__file__).resolve().parent))

from utils import (
    setup_logging,
    load_config,
    get_client,
    resolve_sequence_length,
    resolve_organism,
    load_intervals_bed,
    save_scores,
    select_interval_scorers,
    make_interval_from_bed_row,
)


def _anndata_to_df(adata_list, label: str = "") -> pd.DataFrame:
    """Convert list of AnnData from interval scoring into a tidy DataFrame."""
    from alphagenome.models import variant_scorers

    # tidy_scores works for interval scorer AnnData too
    tidy = variant_scorers.tidy_scores(adata_list)
    if tidy is not None and len(tidy):
        if label:
            tidy["interval_name"] = label
        return tidy
    return pd.DataFrame()


def score_single(cfg, interval_name, out_path, log):
    """Score a single interval."""
    bed_df = load_intervals_bed(cfg["intervals_bed"])
    row = bed_df[bed_df["name"] == interval_name]
    if row.empty:
        raise ValueError(f"Interval '{interval_name}' not found")
    row = row.iloc[0]

    seq_len = resolve_sequence_length(cfg)
    interval = make_interval_from_bed_row(row, seq_len)
    organism = resolve_organism(cfg)
    scorers = select_interval_scorers(cfg)

    log.info(f"Scoring interval {interval_name} with {len(scorers)} scorers")

    dna_model = get_client(cfg)
    # score_interval returns list[AnnData]
    results = dna_model.score_interval(
        interval=interval,
        interval_scorers=scorers,
        organism=organism,
    )

    df = _anndata_to_df(results, label=interval_name)
    save_scores(df, out_path)
    log.info(f"✓ Saved {len(df)} score rows → {out_path}")


def score_batch(cfg, out_path, log):
    """Score ALL intervals using score_intervals() with max_workers."""
    bed_df = load_intervals_bed(cfg["intervals_bed"])
    seq_len = resolve_sequence_length(cfg)
    organism = resolve_organism(cfg)
    scorers = select_interval_scorers(cfg)
    max_workers = int(cfg.get("max_workers", 5))

    intervals = []
    names = []
    for _, row in bed_df.iterrows():
        intervals.append(make_interval_from_bed_row(row, seq_len))
        names.append(row["name"])

    log.info(
        f"Batch scoring {len(intervals)} intervals with {len(scorers)} scorers "
        f"(max_workers={max_workers})"
    )

    dna_model = get_client(cfg)
    # score_intervals returns list[list[AnnData]]
    all_results = dna_model.score_intervals(
        intervals=intervals,
        interval_scorers=scorers,
        organism=organism,
        max_workers=max_workers,
        progress_bar=True,
    )

    all_dfs = []
    for name, adata_list in zip(names, all_results):
        df = _anndata_to_df(adata_list, label=name)
        if len(df):
            all_dfs.append(df)
            log.info(f"  {name}: {len(df)} rows")

    result_df = pd.concat(all_dfs, ignore_index=True) if all_dfs else pd.DataFrame()
    save_scores(result_df, out_path)
    log.info(f"✓ Batch scored {len(result_df)} total rows → {out_path}")


def main():
    import argparse

    parser = argparse.ArgumentParser(description="Score intervals with AlphaGenome")
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--interval-name", help="Single interval name from BED")
    parser.add_argument("--batch", action="store_true", help="Score all intervals in batch")
    parser.add_argument("--output", required=True)
    parser.add_argument("--log-file", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    setup_logging(args.log_file)
    log = logging.getLogger("score_interval")

    if args.batch:
        score_batch(cfg, args.output, log)
    elif args.interval_name:
        score_single(cfg, args.interval_name, args.output, log)
    else:
        raise ValueError("Provide --interval-name or --batch")


if __name__ == "__main__":
    main()
