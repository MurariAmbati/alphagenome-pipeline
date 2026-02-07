#!/usr/bin/env python3
"""
predict_sequence.py — Predict on an arbitrary DNA sequence (not from reference).

Reads a FASTA or plain-text sequence, pads to supported length, and runs
predictions.  Supports both single and batch modes.

Usage (standalone):
    python workflow/scripts/predict_sequence.py --seq GATTACA --out results/seq/test
    python workflow/scripts/predict_sequence.py --fasta my.fa --out results/seq/test
"""

import sys
import argparse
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
    save_output,
)


def read_fasta_first(path: str) -> str:
    """Read the first sequence from a FASTA file."""
    seqs = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if seqs:
                    break
                continue
            seqs.append(line.strip())
    return "".join(seqs)


def read_fasta_all(path: str) -> list[tuple[str, str]]:
    """Read all sequences from a FASTA file. Returns list of (name, seq)."""
    records = []
    current_name = ""
    current_seq = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if current_seq:
                    records.append((current_name, "".join(current_seq)))
                current_name = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)
    if current_seq:
        records.append((current_name, "".join(current_seq)))
    return records


def main():
    parser = argparse.ArgumentParser(description="Predict on arbitrary DNA sequence")
    parser.add_argument("--seq", help="Inline DNA sequence")
    parser.add_argument("--fasta", help="Path to FASTA file")
    parser.add_argument("--batch", action="store_true", help="Predict all sequences in FASTA")
    parser.add_argument("--out", required=True, help="Output prefix (single) or directory (batch)")
    parser.add_argument("--config", default="config/config.yaml")
    args = parser.parse_args()

    cfg = load_config(args.config)
    setup_logging()
    log = logging.getLogger("predict_sequence")

    seq_len = resolve_sequence_length(cfg)
    target_len = int(seq_len)
    output_types = resolve_output_types(cfg)
    ontology_terms = cfg.get("ontology_terms", []) or None
    organism = resolve_organism(cfg)

    dna_model = get_client(cfg)

    if args.batch and args.fasta:
        # Batch mode: predict all sequences in FASTA
        records = read_fasta_all(args.fasta)
        sequences = []
        names = []
        for name, raw_seq in records:
            raw_seq = raw_seq.upper()
            if len(raw_seq) >= target_len:
                seq = raw_seq[:target_len]
            else:
                seq = raw_seq.center(target_len, "N")
            sequences.append(seq)
            names.append(name)

        log.info(f"Batch predicting {len(sequences)} sequences …")
        max_workers = int(cfg.get("max_workers", 5))
        results = dna_model.predict_sequences(
            sequences=sequences,
            requested_outputs=output_types,
            ontology_terms=ontology_terms,
            organism=organism,
            max_workers=max_workers,
            progress_bar=True,
        )

        Path(args.out).mkdir(parents=True, exist_ok=True)
        for name, result in tqdm(zip(names, results), total=len(names), desc="Saving sequences"):
            saved = save_output(result, args.out, name, output_types)
            log.info(f"  {name}: {saved}")

        log.info(f"✓ Batch done: {len(results)} sequences → {args.out}")

    else:
        # Single sequence mode
        if args.seq:
            raw_seq = args.seq.upper()
        elif args.fasta:
            raw_seq = read_fasta_first(args.fasta).upper()
        else:
            raise ValueError("Provide --seq or --fasta")

        if len(raw_seq) >= target_len:
            sequence = raw_seq[:target_len]
            log.warning(f"Sequence truncated from {len(raw_seq)} to {target_len}")
        else:
            sequence = raw_seq.center(target_len, "N")
            log.info(f"Sequence padded from {len(raw_seq)} to {target_len} with N's")

        log.info(f"Predicting on {len(sequence)} bp sequence …")
        result = dna_model.predict_sequence(
            sequence=sequence,
            requested_outputs=output_types,
            ontology_terms=ontology_terms,
            organism=organism,
        )

        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        saved = save_output(result, str(Path(args.out).parent), Path(args.out).name, output_types)
        for s in saved:
            log.info(f"  {s}")

        log.info("✓ Done")


if __name__ == "__main__":
    main()
