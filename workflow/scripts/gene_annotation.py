#!/usr/bin/env python3
"""
gene_annotation.py — Gene-level annotation and interval extraction.

Uses alphagenome.data.gene_annotation to:
  - Parse GENCODE GTF files
  - Extract TSS positions
  - Filter to protein-coding / MANE select transcripts
  - Get gene intervals for prediction

Produces:
  - Gene intervals BED file (for feeding into predict_intervals)
  - TSS positions BED file
  - Filtered transcript table

Usage (standalone):
    python workflow/scripts/gene_annotation.py --config config/config.yaml \
        --out-dir results/gene_annotation
"""

import sys
import logging
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from utils import setup_logging, load_config


def main(cfg: dict, out_dir: str, log_file: str = None):
    setup_logging(log_file)
    log = logging.getLogger("gene_annotation")

    from alphagenome.data import gene_annotation as ga

    gtf_path = cfg.get("gtf_path", "")
    if not gtf_path:
        log.error("gtf_path not set in config. Cannot run gene annotation.")
        return

    gene_symbols = cfg.get("gene_symbols", [])

    log.info(f"Loading GTF from {gtf_path} …")

    # Use pyranges to read GTF
    try:
        import pyranges as pr
        gtf_df = pr.read_gtf(gtf_path).df
        log.info(f"  Loaded {len(gtf_df)} GTF entries")
    except ImportError:
        log.error("pyranges is required for GTF parsing. Install with: pip install pyranges")
        return

    Path(out_dir).mkdir(parents=True, exist_ok=True)

    # --- 1. Filter to protein-coding genes ---
    log.info("Filtering to protein-coding transcripts …")
    pc = ga.filter_protein_coding(gtf_df)
    log.info(f"  Protein-coding entries: {len(pc)}")

    # --- 2. Filter to MANE Select transcripts ---
    try:
        mane = ga.filter_to_mane_select_transcript(pc)
        log.info(f"  MANE Select transcripts: {len(mane)}")
        mane.to_csv(f"{out_dir}/mane_select_transcripts.tsv", sep="\t", index=False)
    except Exception as e:
        log.warning(f"  MANE filter failed (may not be in GTF): {e}")
        mane = pc

    # --- 3. Filter to longest transcript per gene ---
    try:
        longest = ga.filter_to_longest_transcript(pc)
        log.info(f"  Longest transcripts: {len(longest)}")
        longest.to_csv(f"{out_dir}/longest_transcripts.tsv", sep="\t", index=False)
    except Exception as e:
        log.warning(f"  Longest-transcript filter failed: {e}")

    # --- 4. Extract TSS positions ---
    log.info("Extracting TSS positions …")
    tss = ga.extract_tss(pc)
    log.info(f"  TSS entries: {len(tss)}")
    tss.to_csv(f"{out_dir}/tss_positions.tsv", sep="\t", index=False)

    # --- 5. Get gene intervals for specific genes ---
    if gene_symbols:
        log.info(f"Extracting intervals for {len(gene_symbols)} genes …")
        intervals = ga.get_gene_intervals(gtf_df, gene_symbols=gene_symbols)
        rows = []
        for sym, interval in zip(gene_symbols, intervals):
            rows.append({
                "chrom": interval.chromosome,
                "start": interval.start,
                "end": interval.end,
                "name": sym,
            })
        gene_bed = pd.DataFrame(rows)
        gene_bed.to_csv(f"{out_dir}/gene_intervals.bed", sep="\t", index=False)
        log.info(f"  Gene intervals BED: {len(gene_bed)} genes → {out_dir}/gene_intervals.bed")
    else:
        log.info("No gene_symbols specified — skipping gene interval extraction")

    # Write done flag
    done = Path(out_dir) / "gene_annotation.done"
    done.write_text("ok\n")
    log.info(f"✓ Gene annotation complete → {out_dir}")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Gene annotation analysis")
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--out-dir", default="results/gene_annotation")
    args = parser.parse_args()

    cfg = load_config(args.config)
    main(cfg, args.out_dir)
