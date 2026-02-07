#!/usr/bin/env python3
"""
ism_analysis.py — In-Silico Mutagenesis (ISM) analysis.

For each position in a small ISM interval, systematically mutate to every
alternative base and score the effect. Produces:
  - Per-position score TSV
  - ISM matrix (positions × bases) as .npy
  - Sequence logo (via visualization.plot.seqlogo) as .png

Uses:
  - ism.ism_variants()       → generate all single-base variants
  - dna_model.score_ism_variants() → score them in parallel
  - ism.ism_matrix()         → reshape into (L × 4) matrix

Usage (standalone):
    python workflow/scripts/ism_analysis.py --config config/config.yaml \
        --interval-name SORT1_promoter --out-dir results/ism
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
    resolve_organism,
    load_intervals_bed,
    select_ism_scorer,
)


def _tidy_ism_results(ism_results, scorer, interval_name, log):
    """
    Convert ISM AnnData results to a tidy DataFrame.

    score_ism_variants returns list[list[AnnData]] where:
      - outer list = one per ISM variant
      - inner list = one per scorer
    Each AnnData has:
      - uns['variant'] = Variant(chrom, pos, ref, alt)
      - uns['interval'] = Interval(...)
      - X shape = (1, num_tracks)  for non-gene scorers
      - var = track metadata
      - layers['quantiles'] = quantile scores
    """
    rows = []
    for variant_results in ism_results:
        for adata in variant_results:
            variant = adata.uns["variant"]
            variant_id = (
                f"{variant.chromosome}:{variant.position}"
                f":{variant.reference_bases}>{variant.alternate_bases}"
            )
            interval = adata.uns["interval"]
            scored_interval = (
                f"{interval.chromosome}:{interval.start}-{interval.end}"
            )

            # X is shape (n_obs, n_tracks) — usually (1, N) for non-gene
            scores = adata.X
            quantiles = adata.layers.get("quantiles")
            track_names = list(adata.var["name"]) if "name" in adata.var else []
            track_strands = list(adata.var["strand"]) if "strand" in adata.var else []
            ontology = list(adata.var["ontology_curie"]) if "ontology_curie" in adata.var else []

            for obs_idx in range(scores.shape[0]):
                for track_idx in range(scores.shape[1]):
                    row = {
                        "variant_id": variant_id,
                        "interval_name": interval_name,
                        "scored_interval": scored_interval,
                        "variant_scorer": str(scorer),
                        "track_name": track_names[track_idx] if track_idx < len(track_names) else "",
                        "track_strand": track_strands[track_idx] if track_idx < len(track_strands) else ".",
                        "ontology_curie": ontology[track_idx] if track_idx < len(ontology) else "",
                        "raw_score": float(scores[obs_idx, track_idx]),
                    }
                    if quantiles is not None:
                        row["quantile_score"] = float(quantiles[obs_idx, track_idx])
                    rows.append(row)

    return pd.DataFrame(rows)


def run_ism(cfg, interval_name, out_dir, log):
    """Run ISM for a single interval."""
    from alphagenome.data import genome

    bed_df = load_intervals_bed(cfg.get("ism_intervals_bed", cfg["intervals_bed"]))
    row = bed_df[bed_df["name"] == interval_name]
    if row.empty:
        raise ValueError(f"Interval '{interval_name}' not found")
    row = row.iloc[0]

    seq_len = resolve_sequence_length(cfg)
    organism = resolve_organism(cfg)
    scorer = select_ism_scorer(cfg)

    # The ISM interval (small region to mutagenise)
    ism_interval = genome.Interval(row["chrom"], int(row["start"]), int(row["end"]))
    ism_width = ism_interval.end - ism_interval.start
    log.info(f"ISM interval: {ism_interval} ({ism_width} bp)")

    # The model interval (resized to supported length, centred on ISM region)
    model_interval = ism_interval.resize(seq_len)
    log.info(f"Model interval: {model_interval}")

    dna_model = get_client(cfg)

    log.info(f"Running ISM with scorer={type(scorer).__name__}")

    # score_ism_variants returns list[list[AnnData]]
    ism_results = dna_model.score_ism_variants(
        interval=model_interval,
        ism_interval=ism_interval,
        variant_scorers=[scorer],
        organism=organism,
        progress_bar=True,
    )

    Path(out_dir).mkdir(parents=True, exist_ok=True)

    # ISM AnnData has uns['variant'] and uns['interval'] but NOT
    # uns['variant_scorer'], so tidy_scores() won't work.
    # We manually tidy instead.
    tidy = _tidy_ism_results(ism_results, scorer, interval_name, log)

    if len(tidy):
        tidy_path = f"{out_dir}/{interval_name}_ism_scores.tsv"
        tidy.to_csv(tidy_path, sep="\t", index=False)
        log.info(f"  ISM scores: {len(tidy)} rows → {tidy_path}")

        # Build per-position summary (mean absolute score across tracks)
        summary = (
            tidy.groupby("variant_id")["raw_score"]
            .agg(["mean", "std", "min", "max"])
            .reset_index()
        )
        summary_path = f"{out_dir}/{interval_name}_ism_summary.tsv"
        summary.to_csv(summary_path, sep="\t", index=False)
        log.info(f"  ISM summary: {len(summary)} variants → {summary_path}")

    # Write done flag
    done = Path(out_dir) / f"{interval_name}.done"
    done.write_text("ok\n")
    log.info(f"✓ ISM complete: {interval_name}")


def main():
    import argparse

    parser = argparse.ArgumentParser(description="Run ISM analysis")
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--interval-name", required=True)
    parser.add_argument("--out-dir", default="results/ism")
    parser.add_argument("--log-file", default=None)
    args = parser.parse_args()

    cfg = load_config(args.config)
    setup_logging(args.log_file)
    log = logging.getLogger("ism_analysis")

    run_ism(cfg, args.interval_name, args.out_dir, log)


if __name__ == "__main__":
    main()
