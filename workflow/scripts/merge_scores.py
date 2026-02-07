#!/usr/bin/env python3
"""
merge_scores.py — Concatenate chunked variant score TSVs into one file.

Usage (Snakemake):
    Called by the merge_scores rule.
"""

import sys
import logging
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from utils import setup_logging, save_scores


def main(input_files: list[str], out_path: str, log_file: str | None = None):
    setup_logging(log_file)
    log = logging.getLogger("merge_scores")

    frames = []
    for f in input_files:
        df = pd.read_csv(f, sep="\t")
        if len(df):
            frames.append(df)
            log.info(f"  {f}: {len(df)} rows")

    if frames:
        merged = pd.concat(frames, ignore_index=True)
    else:
        merged = pd.DataFrame()

    save_scores(merged, out_path)
    log.info(f"✓ Merged {len(merged)} total score rows → {out_path}")


if __name__ == "__main__":
    import argparse
    import glob

    parser = argparse.ArgumentParser(description="Merge variant score chunks")
    parser.add_argument("--input-dir", required=True, help="Dir with chunk_*_scores.tsv")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    input_files = sorted(glob.glob(f"{args.input_dir}/chunk_*_scores.tsv"))
    main(input_files, args.output)
