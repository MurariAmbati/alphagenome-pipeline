#!/usr/bin/env python3
"""
predict_interval.py — Predict on genomic intervals (single or batch).

Supports two modes:
  1. Single interval (--interval-name):  predict on one row from BED file.
  2. Batch (--batch):  predict on ALL intervals using predict_intervals()
     with parallel workers for faster throughput.

Usage (Snakemake):
    Called by predict_intervals rules with either mode.

Usage (standalone):
    python workflow/scripts/predict_interval.py --config config/config.yaml \
        --interval-name SORT1_locus --out-dir results/intervals

    python workflow/scripts/predict_interval.py --config config/config.yaml \
        --batch --out-dir results/intervals
"""

import sys
import logging
from pathlib import Path

from tqdm import tqdm

sys.path.insert(0, str(Path(__file__).resolve().parent))

from utils import (
    setup_logging,
    load_config,
    get_client,
    resolve_sequence_length,
    resolve_output_types,
    resolve_organism,
    load_intervals_bed,
    save_output,
    make_interval_from_bed_row,
)


def predict_single(cfg, interval_name, out_dir, log):
    """Predict on a single named interval from the BED file."""
    from alphagenome.data import genome

    bed_df = load_intervals_bed(cfg["intervals_bed"])
    row = bed_df[bed_df["name"] == interval_name]
    if row.empty:
        raise ValueError(f"Interval '{interval_name}' not found in {cfg['intervals_bed']}")
    row = row.iloc[0]

    seq_len = resolve_sequence_length(cfg)
    interval = make_interval_from_bed_row(row, seq_len)
    log.info(f"Interval: {row['chrom']}:{row['start']}-{row['end']} → {interval}")

    dna_model = get_client(cfg)
    output_types = resolve_output_types(cfg)
    ontology_terms = cfg.get("ontology_terms", []) or None

    log.info(f"Requesting {[o.name for o in output_types]} with terms {ontology_terms}")
    result = dna_model.predict_interval(
        interval=interval,
        requested_outputs=output_types,
        ontology_terms=ontology_terms,
        organism=resolve_organism(cfg),
    )

    saved = save_output(result, out_dir, interval_name, output_types)
    for s in saved:
        log.info(f"  {s}")

    # Write done flag for Snakemake
    done = Path(out_dir) / f"{interval_name}.done"
    done.write_text("ok\n")
    log.info(f"✓ Done: {done}")


def predict_batch(cfg, out_dir, log):
    """Predict on ALL intervals using batch predict_intervals() with max_workers."""
    from alphagenome.data import genome

    bed_df = load_intervals_bed(cfg["intervals_bed"])
    seq_len = resolve_sequence_length(cfg)
    max_workers = int(cfg.get("max_workers", 5))

    intervals = []
    names = []
    for _, row in bed_df.iterrows():
        interval = make_interval_from_bed_row(row, seq_len)
        intervals.append(interval)
        names.append(row["name"])

    log.info(f"Batch predicting {len(intervals)} intervals (max_workers={max_workers})")

    dna_model = get_client(cfg)
    output_types = resolve_output_types(cfg)
    ontology_terms = cfg.get("ontology_terms", []) or None
    organism = resolve_organism(cfg)

    results = dna_model.predict_intervals(
        intervals=intervals,
        requested_outputs=output_types,
        ontology_terms=ontology_terms,
        organism=organism,
        max_workers=max_workers,
        progress_bar=True,
    )

    Path(out_dir).mkdir(parents=True, exist_ok=True)
    for name, result in tqdm(zip(names, results), total=len(names), desc="Saving intervals"):
        saved = save_output(result, out_dir, name, output_types)
        log.info(f"  {name}: {saved}")
        done = Path(out_dir) / f"{name}.done"
        done.write_text("ok\n")

    log.info(f"✓ Batch prediction complete: {len(results)} intervals")


def main():
    import argparse

    parser = argparse.ArgumentParser(description="Predict on genomic intervals")
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--interval-name", help="Single interval name from BED")
    parser.add_argument("--batch", action="store_true", help="Predict all intervals in batch")
    parser.add_argument("--out-dir", default="results/intervals")
    parser.add_argument("--log-file", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    setup_logging(args.log_file)
    log = logging.getLogger("predict_interval")

    if args.batch:
        predict_batch(cfg, args.out_dir, log)
    elif args.interval_name:
        predict_single(cfg, args.interval_name, args.out_dir, log)
    else:
        raise ValueError("Provide --interval-name or --batch")


if __name__ == "__main__":
    main()
