#!/usr/bin/env python3
"""
smoke_test.py — Validate API key, connectivity, and basic prediction.

Usage (standalone):
    python workflow/scripts/smoke_test.py

Usage (Snakemake):
    Called automatically by the smoke_test rule.
"""

import sys
import json
import logging
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from utils import setup_logging, load_config, get_client, resolve_sequence_length, resolve_organism


def main(cfg: dict, out_path: str, log_file: str | None = None):
    setup_logging(log_file)
    log = logging.getLogger("smoke_test")

    log.info("=== AlphaGenome Smoke Test ===")

    # ---- 1. Create client ----
    log.info("Creating API client …")
    dna_model = get_client(cfg)
    log.info("  ✓ Client created.")

    # ---- 2. Build a small interval ----
    from alphagenome.models import dna_client
    from alphagenome.data import genome

    seq_len = resolve_sequence_length(cfg)
    organism = resolve_organism(cfg)
    interval = genome.Interval("chr1", 0, 1).resize(seq_len)
    log.info(f"  Interval: {interval}")

    # ---- 3. Predict DNase on lung ----
    log.info("Requesting DNASE prediction (lung) …")
    out = dna_model.predict_interval(
        interval=interval,
        requested_outputs=[dna_client.OutputType.DNASE],
        ontology_terms=["UBERON:0002048"],  # lung
        organism=organism,
    )
    shape = out.dnase.values.shape
    log.info(f"  ✓ Response received.  DNase shape = {shape}")
    log.info(f"  Metadata columns: {list(out.dnase.metadata.columns)}")
    log.info(f"  First track:\n{out.dnase.metadata.head(1).to_string()}")

    # ---- 4. Write result summary ----
    result = {
        "status": "PASS",
        "organism": organism.name,
        "sequence_length": int(seq_len),
        "dnase_shape": list(shape),
        "metadata_columns": list(out.dnase.metadata.columns),
        "num_tracks": int(shape[1]) if len(shape) > 1 else 1,
    }
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as fh:
        json.dump(result, fh, indent=2)

    log.info(f"  ✓ Result written to {out_path}")
    log.info("=== Smoke test PASSED ===")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="AlphaGenome smoke test")
    parser.add_argument("--config", default="config/config.yaml", help="Path to config YAML")
    parser.add_argument("--output", default="results/smoke_test/result.json", help="Output JSON path")
    args = parser.parse_args()

    cfg = load_config(args.config)
    main(cfg, args.output)
