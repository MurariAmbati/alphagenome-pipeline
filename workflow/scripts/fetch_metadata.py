#!/usr/bin/env python3
"""
fetch_metadata.py — Pull per-modality track metadata from AlphaGenome.

Saves one TSV per output type so the group can browse available tissues,
cell types, and ontology terms before running expensive predictions.

Usage (standalone):
    python workflow/scripts/fetch_metadata.py

Usage (Snakemake):
    Called by the fetch_metadata rule.
"""

import sys
import logging
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from utils import setup_logging, load_config, get_client


def main(cfg: dict, out_dir: str, log_file: str | None = None):
    setup_logging(log_file)
    log = logging.getLogger("fetch_metadata")

    from alphagenome.models import dna_client

    organism_str = cfg.get("organism", "human").lower()
    organism = (
        dna_client.Organism.HOMO_SAPIENS
        if organism_str == "human"
        else dna_client.Organism.MUS_MUSCULUS
    )
    log.info(f"Fetching output metadata for {organism_str} …")

    dna_model = get_client(cfg)
    meta = dna_model.output_metadata(organism=organism)

    Path(out_dir).mkdir(parents=True, exist_ok=True)

    # Iterate over every output type that has metadata
    # Field names match OutputType.name.lower() on the OutputMetadata dataclass
    output_types = [
        "dnase", "atac", "rna_seq", "cage", "chip_histone", "chip_tf",
        "splice_sites", "splice_site_usage", "splice_junctions",
        "contact_maps", "procap",
    ]
    saved = []
    for ot in output_types:
        df = getattr(meta, ot, None)
        if df is not None and len(df) > 0:
            path = Path(out_dir) / f"{ot}_metadata.tsv"
            df.to_csv(path, sep="\t", index=False)
            log.info(f"  {ot}: {len(df)} tracks → {path}")
            saved.append(str(path))
        else:
            log.info(f"  {ot}: no metadata returned (may not be available)")

    # Write a manifest of what was saved
    manifest = Path(out_dir) / "manifest.txt"
    manifest.write_text("\n".join(saved) + "\n")
    log.info(f"✓ Manifest written to {manifest}")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Fetch AlphaGenome track metadata")
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--out-dir", default="results/metadata")
    args = parser.parse_args()

    cfg = load_config(args.config)
    main(cfg, args.out_dir)
