#!/usr/bin/env python3
"""
predict_variant.py — Get raw ref vs alt predictions for variants.

Unlike score_variant.py which returns scalar scores, predict_variant returns
the full VariantOutput with reference and alternate Output objects, allowing
track-level comparison (e.g. diff plots, allele-specific analysis).

Supports:
  1. Single mode (--variant-id): predict one variant.
  2. Batch mode (--batch): predict all variants using predict_variants()
     with parallel workers.

Usage (standalone):
    python workflow/scripts/predict_variant.py --config config/config.yaml \
        --variant-id rs12740374_SORT1 --out-dir results/variant_predictions

    python workflow/scripts/predict_variant.py --config config/config.yaml \
        --batch --out-dir results/variant_predictions
"""

import sys
import logging
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from utils import (
    setup_logging,
    load_config,
    get_client,
    resolve_sequence_length,
    resolve_output_types,
    resolve_organism,
    load_variants_tsv,
    save_output,
    make_variant,
    variant_to_interval,
)


def predict_single_variant(cfg, variant_id, out_dir, log):
    """Predict reference and alternate tracks for a single variant."""
    var_df = load_variants_tsv(cfg["variants_tsv"])
    row = var_df[var_df["variant_id"] == variant_id]
    if row.empty:
        raise ValueError(f"Variant '{variant_id}' not found in {cfg['variants_tsv']}")
    row = row.iloc[0]

    seq_len = resolve_sequence_length(cfg)
    variant = make_variant(row)
    interval = variant_to_interval(variant, seq_len)
    output_types = resolve_output_types(cfg)
    ontology_terms = cfg.get("ontology_terms", []) or None
    organism = resolve_organism(cfg)

    log.info(f"Predicting variant {variant_id}: {row['CHROM']}:{row['POS']} {row['REF']}>{row['ALT']}")

    dna_model = get_client(cfg)
    result = dna_model.predict_variant(
        interval=interval,
        variant=variant,
        requested_outputs=output_types,
        ontology_terms=ontology_terms,
        organism=organism,
    )

    # Save reference and alternate outputs separately
    ref_dir = f"{out_dir}/{variant_id}/reference"
    alt_dir = f"{out_dir}/{variant_id}/alternate"

    ref_saved = save_output(result.reference, ref_dir, "ref", output_types)
    alt_saved = save_output(result.alternate, alt_dir, "alt", output_types)

    log.info(f"  Reference: {ref_saved}")
    log.info(f"  Alternate: {alt_saved}")

    # Write done flag
    done = Path(out_dir) / f"{variant_id}.done"
    done.write_text("ok\n")
    log.info(f"✓ Done: {variant_id}")


def predict_batch_variants(cfg, out_dir, log):
    """Predict reference and alternate for ALL variants using predict_variants()."""
    var_df = load_variants_tsv(cfg["variants_tsv"])
    if var_df.empty:
        log.warning("No variants to predict.")
        return

    seq_len = resolve_sequence_length(cfg)
    output_types = resolve_output_types(cfg)
    ontology_terms = cfg.get("ontology_terms", []) or None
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

    log.info(f"Batch predicting {len(variants)} variants (max_workers={max_workers})")

    dna_model = get_client(cfg)
    results = dna_model.predict_variants(
        intervals=intervals,
        variants=variants,
        requested_outputs=output_types,
        ontology_terms=ontology_terms,
        organism=organism,
        max_workers=max_workers,
        progress_bar=True,
    )

    Path(out_dir).mkdir(parents=True, exist_ok=True)
    for vid, result in tqdm(zip(variant_ids, results), total=len(variant_ids), desc="Saving variants"):
        ref_dir = f"{out_dir}/{vid}/reference"
        alt_dir = f"{out_dir}/{vid}/alternate"
        save_output(result.reference, ref_dir, "ref", output_types)
        save_output(result.alternate, alt_dir, "alt", output_types)
        done = Path(out_dir) / f"{vid}.done"
        done.write_text("ok\n")
        log.info(f"  {vid}: saved ref + alt")

    log.info(f"✓ Batch variant prediction complete: {len(results)} variants")


def main():
    import argparse

    parser = argparse.ArgumentParser(description="Predict ref/alt tracks for variants")
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--variant-id", help="Single variant ID from TSV")
    parser.add_argument("--batch", action="store_true", help="Predict all variants in batch")
    parser.add_argument("--out-dir", default="results/variant_predictions")
    parser.add_argument("--log-file", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    setup_logging(args.log_file)
    log = logging.getLogger("predict_variant")

    if args.batch:
        predict_batch_variants(cfg, args.out_dir, log)
    elif args.variant_id:
        predict_single_variant(cfg, args.variant_id, args.out_dir, log)
    else:
        raise ValueError("Provide --variant-id or --batch")


if __name__ == "__main__":
    main()
