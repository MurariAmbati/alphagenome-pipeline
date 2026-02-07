#!/usr/bin/env python3
"""
score_variant.py — Score variants using the AlphaGenome variant scoring API.

Supports two modes:
  1. Chunk mode (--chunk-id): score a subset of variants from TSV (for
     Snakemake parallelisation).  Uses score_variant() per variant.
  2. Batch mode (--batch): score ALL variants using score_variants() with
     max_workers for parallel API calls.

Usage (Snakemake):
    Called by score_variants rules with --chunk-id {wildcards.chunk_id}

Usage (standalone):
    python workflow/scripts/score_variant.py --config config/config.yaml \
        --chunk-id 0 --output results/variants/chunk_0_scores.tsv

    python workflow/scripts/score_variant.py --config config/config.yaml \
        --batch --output results/variants/all_scores.tsv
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
    load_variants_tsv,
    save_scores,
    select_variant_scorers,
    make_variant,
    variant_to_interval,
)


def score_chunk(cfg, chunk_id, out_path, log):
    """Score a single chunk of variants (one at a time)."""
    from alphagenome.models import variant_scorers

    var_df = load_variants_tsv(cfg["variants_tsv"])
    chunk_size = int(cfg.get("batch_chunk_size", 50))
    start_idx = chunk_id * chunk_size
    end_idx = min(start_idx + chunk_size, len(var_df))
    chunk = var_df.iloc[start_idx:end_idx]

    if chunk.empty:
        log.warning(f"Chunk {chunk_id} is empty. Writing empty file.")
        save_scores(pd.DataFrame(), out_path)
        return

    log.info(f"Chunk {chunk_id}: variants {start_idx}–{end_idx-1} ({len(chunk)} total)")

    dna_model = get_client(cfg)
    seq_len = resolve_sequence_length(cfg)
    scorers = select_variant_scorers(cfg)
    organism = resolve_organism(cfg)

    log.info(f"Using {len(scorers)} variant scorers, organism={organism.name}")

    all_scores = []
    for _, row in tqdm(chunk.iterrows(), total=len(chunk), desc="Scoring variants"):
        vid = row["variant_id"]
        log.info(f"  Scoring {vid}: {row['CHROM']}:{row['POS']} {row['REF']}>{row['ALT']}")

        variant = make_variant(row)
        interval = variant_to_interval(variant, seq_len)

        scores = dna_model.score_variant(
            interval=interval,
            variant=variant,
            variant_scorers=scorers,
            organism=organism,
        )

        tidy = variant_scorers.tidy_scores(scores)
        if tidy is not None and len(tidy):
            tidy["variant_id"] = vid
            all_scores.append(tidy)

    result_df = pd.concat(all_scores, ignore_index=True) if all_scores else pd.DataFrame()
    save_scores(result_df, out_path)
    log.info(f"✓ Saved {len(result_df)} score rows → {out_path}")


def score_batch(cfg, out_path, log):
    """Score ALL variants in batch using score_variants() with max_workers."""
    from alphagenome.models import variant_scorers

    var_df = load_variants_tsv(cfg["variants_tsv"])
    if var_df.empty:
        log.warning("No variants to score.")
        save_scores(pd.DataFrame(), out_path)
        return

    dna_model = get_client(cfg)
    seq_len = resolve_sequence_length(cfg)
    scorers = select_variant_scorers(cfg)
    organism = resolve_organism(cfg)
    max_workers = int(cfg.get("max_workers", 5))

    variants = []
    intervals = []
    variant_ids = []
    for _, row in var_df.iterrows():
        v = make_variant(row)
        variants.append(v)
        intervals.append(variant_to_interval(v, seq_len))
        variant_ids.append(row["variant_id"])

    log.info(
        f"Batch scoring {len(variants)} variants with {len(scorers)} scorers "
        f"(max_workers={max_workers})"
    )

    # score_variants returns list[list[AnnData]]
    all_results = dna_model.score_variants(
        intervals=intervals,
        variants=variants,
        variant_scorers=scorers,
        organism=organism,
        max_workers=max_workers,
        progress_bar=True,
    )

    all_scores = []
    for vid, scores_per_variant in tqdm(zip(variant_ids, all_results), total=len(variant_ids), desc="Tidying scores"):
        tidy = variant_scorers.tidy_scores(scores_per_variant)
        if tidy is not None and len(tidy):
            tidy["variant_id"] = vid
            all_scores.append(tidy)

    result_df = pd.concat(all_scores, ignore_index=True) if all_scores else pd.DataFrame()
    save_scores(result_df, out_path)
    log.info(f"✓ Batch scored {len(result_df)} total rows → {out_path}")


def main():
    import argparse

    parser = argparse.ArgumentParser(description="Score variants with AlphaGenome")
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--chunk-id", type=int, help="Chunk index for parallel scoring")
    parser.add_argument("--batch", action="store_true", help="Score all variants in batch")
    parser.add_argument("--output", required=True)
    parser.add_argument("--log-file", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    setup_logging(args.log_file)
    log = logging.getLogger("score_variant")

    if args.batch:
        score_batch(cfg, args.output, log)
    elif args.chunk_id is not None:
        score_chunk(cfg, args.chunk_id, args.output, log)
    else:
        raise ValueError("Provide --chunk-id or --batch")


if __name__ == "__main__":
    main()
