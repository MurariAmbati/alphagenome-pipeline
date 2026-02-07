"""
workflow/scripts/utils.py
=========================
Shared helpers used by every pipeline script.

Import with:
    from utils import get_client, load_config, resolve_organism, ...

Covers the full AlphaGenome SDK surface:
  • Client creation + authentication
  • Sequence-length / organism / output-type resolution
  • Variant-scorer and interval-scorer selection
  • Data I/O (variants TSV, intervals BED, tracks, scores, AnnData)
  • Gene-annotation GTF loading
  • Output filtering (ontology terms, output type, strand)
"""

import os
import sys
import json
import logging
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
import yaml


# ═══════════════════════════════════════════════════════════════════════════════
# Logging
# ═══════════════════════════════════════════════════════════════════════════════

def setup_logging(log_file: Optional[str] = None, level: int = logging.INFO):
    """Configure root logger to write to file + stderr."""
    handlers: list[logging.Handler] = [logging.StreamHandler(sys.stderr)]
    if log_file:
        Path(log_file).parent.mkdir(parents=True, exist_ok=True)
        handlers.append(logging.FileHandler(log_file))
    logging.basicConfig(
        level=level,
        format="%(asctime)s  %(levelname)-8s  %(message)s",
        handlers=handlers,
    )


# ═══════════════════════════════════════════════════════════════════════════════
# Configuration
# ═══════════════════════════════════════════════════════════════════════════════

def load_config(path: str = "config/config.yaml") -> dict:
    """Load the project YAML config."""
    with open(path) as fh:
        return yaml.safe_load(fh)


def resolve_api_key(cfg: dict) -> str:
    """Return the API key from config or environment, with a clear error."""
    key = cfg.get("api_key") or os.environ.get("ALPHAGENOME_API_KEY", "")
    if not key:
        raise RuntimeError(
            "No API key found.  Set ALPHAGENOME_API_KEY in your environment "
            "or fill in api_key in config/config.yaml."
        )
    return key


# ═══════════════════════════════════════════════════════════════════════════════
# AlphaGenome client
# ═══════════════════════════════════════════════════════════════════════════════

def get_client(cfg: dict):
    """Create and return an authenticated AlphaGenome DnaClient."""
    from alphagenome.models import dna_client

    api_key = resolve_api_key(cfg)
    timeout = cfg.get("api_timeout", 120)
    model_version = cfg.get("model_version")  # None → latest

    return dna_client.create(
        api_key,
        model_version=model_version,
        timeout=timeout,
    )


# ═══════════════════════════════════════════════════════════════════════════════
# Resolvers — map config strings to SDK enums / constants
# ═══════════════════════════════════════════════════════════════════════════════

def resolve_sequence_length(cfg: dict):
    """Map the config sequence_length integer to the matching SDK constant."""
    from alphagenome.models import dna_client

    length = int(cfg.get("sequence_length", 1_048_576))
    mapping = {
        16_384:    dna_client.SEQUENCE_LENGTH_16KB,
        131_072:   dna_client.SEQUENCE_LENGTH_100KB,
        524_288:   dna_client.SEQUENCE_LENGTH_500KB,
        1_048_576: dna_client.SEQUENCE_LENGTH_1MB,
    }
    if length not in mapping:
        raise ValueError(
            f"Unsupported sequence_length {length}. "
            f"Choose from {sorted(mapping.keys())}."
        )
    return mapping[length]


def resolve_organism(cfg: dict):
    """Convert config organism string to the SDK Organism enum."""
    from alphagenome.models import dna_client

    org = cfg.get("organism", "human").lower()
    if org in ("human", "homo_sapiens", "hg38"):
        return dna_client.Organism.HOMO_SAPIENS
    elif org in ("mouse", "mus_musculus", "mm10"):
        return dna_client.Organism.MUS_MUSCULUS
    else:
        raise ValueError(
            f"Unknown organism '{org}'. Use 'human' or 'mouse'."
        )


def resolve_output_types(cfg: dict):
    """Convert string output names to OutputType enums."""
    from alphagenome.models import dna_client

    names = cfg.get("requested_outputs", ["DNASE"])
    out = []
    for name in names:
        upper = name.upper()
        try:
            out.append(getattr(dna_client.OutputType, upper))
        except AttributeError:
            valid = [e.name for e in dna_client.OutputType]
            raise ValueError(
                f"Unknown output type '{name}'. Valid: {valid}"
            )
    return out


# ═══════════════════════════════════════════════════════════════════════════════
# Scorer helpers
# ═══════════════════════════════════════════════════════════════════════════════

def select_variant_scorers(cfg: dict):
    """
    Pick recommended variant scorers that match the user's requested_outputs.

    For each scorer in RECOMMENDED_VARIANT_SCORERS, keep it if its
    requested_output overlaps the user's chosen outputs (or if the scorer
    has no requested_output attribute, e.g. ContactMapScorer).
    """
    from alphagenome.models import dna_client, variant_scorers as vs

    requested = {
        getattr(dna_client.OutputType, name.upper())
        for name in cfg.get("requested_outputs", [])
    }
    selected = []
    for _key, scorer in vs.RECOMMENDED_VARIANT_SCORERS.items():
        scorer_output = getattr(scorer, "requested_output", None)
        if scorer_output is None or scorer_output in requested:
            selected.append(scorer)

    # Fall back to all recommended scorers if nothing matched
    return selected if selected else list(vs.RECOMMENDED_VARIANT_SCORERS.values())


def select_interval_scorers(cfg: dict):
    """
    Pick recommended interval scorers that match the user's requested_outputs.

    Currently the SDK has only RNA_SEQ → GeneMaskScorer.
    Returns empty list if no match (score_interval still works with defaults).
    """
    from alphagenome.models import dna_client, interval_scorers as isc

    requested = {
        getattr(dna_client.OutputType, name.upper())
        for name in cfg.get("requested_outputs", [])
    }
    selected = []
    for _key, scorer in isc.RECOMMENDED_INTERVAL_SCORERS.items():
        scorer_output = getattr(scorer, "requested_output", None)
        if scorer_output is None or scorer_output in requested:
            selected.append(scorer)
    return selected


def select_ism_scorer(cfg: dict):
    """Return a single scorer for ISM based on config ism_scorer_key."""
    from alphagenome.models import variant_scorers as vs

    key = cfg.get("ism_scorer_key", "DNASE").upper()
    scorer = vs.RECOMMENDED_VARIANT_SCORERS.get(key)
    if scorer is None:
        valid = list(vs.RECOMMENDED_VARIANT_SCORERS.keys())
        raise ValueError(
            f"ISM scorer key '{key}' not found. Valid keys: {valid}"
        )
    return scorer


# ═══════════════════════════════════════════════════════════════════════════════
# Data I/O — input files
# ═══════════════════════════════════════════════════════════════════════════════

def load_variants_tsv(path: str) -> pd.DataFrame:
    """
    Load a variants TSV.  Required columns: variant_id, CHROM, POS, REF, ALT.
    Validates basic formatting rules.
    """
    df = pd.read_csv(path, sep="\t", comment="#")
    required = {"variant_id", "CHROM", "POS", "REF", "ALT"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Variants TSV missing columns: {missing}")

    # Validate CHROM starts with "chr"
    bad = df[~df["CHROM"].str.startswith("chr")]
    if len(bad):
        raise ValueError(
            f"{len(bad)} variants have CHROM not starting with 'chr'.  "
            f"First offender: {bad.iloc[0].to_dict()}"
        )

    # POS must be positive integers (1-based)
    if (df["POS"] < 1).any():
        raise ValueError("POS must be ≥ 1 (1-based coordinates).")

    return df


def load_intervals_bed(path: str) -> pd.DataFrame:
    """
    Load intervals BED.  Required columns: chrom, start, end, name.
    Coordinates are 0-based, end-exclusive.
    """
    df = pd.read_csv(path, sep="\t", comment="#")
    required = {"chrom", "start", "end", "name"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Intervals BED missing columns: {missing}")

    if (df["start"] < 0).any():
        raise ValueError("BED start must be ≥ 0 (0-based coordinates).")
    if (df["end"] <= df["start"]).any():
        raise ValueError("BED end must be > start.")

    return df


def load_gtf(path: str) -> pd.DataFrame:
    """
    Load a GENCODE GTF file using pyranges or a simple pandas parser.
    Returns a DataFrame compatible with alphagenome.data.gene_annotation.
    """
    if not path:
        raise ValueError("gtf_path is empty. Set it in config.yaml.")

    import pyranges as pr
    gtf = pr.read_gtf(path)
    return gtf.df


def load_gtf_simple(path: str) -> pd.DataFrame:
    """Fallback GTF loader (no pyranges dependency)."""
    if not path:
        raise ValueError("gtf_path is empty. Set it in config.yaml.")

    # The AlphaGenome gene_annotation functions expect a specific DataFrame format.
    # For now, read as simple TSV with comment skipping.
    rows = []
    import gzip
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue
            rows.append({
                "Chromosome": parts[0],
                "Feature": parts[2],
                "Start": int(parts[3]),
                "End": int(parts[4]),
                "Strand": parts[6],
                "Frame": parts[7],
                "attribute": parts[8],
            })
    return pd.DataFrame(rows)


# ═══════════════════════════════════════════════════════════════════════════════
# Data I/O — output files
# ═══════════════════════════════════════════════════════════════════════════════

def save_track_data(track_data, out_prefix: str):
    """
    Persist TrackData (.values array + .metadata DataFrame) to disk.
    Saves:
        {out_prefix}_values.npy
        {out_prefix}_metadata.tsv
    """
    Path(out_prefix).parent.mkdir(parents=True, exist_ok=True)
    np.save(f"{out_prefix}_values.npy", track_data.values)
    track_data.metadata.to_csv(f"{out_prefix}_metadata.tsv", sep="\t", index=False)


def save_junction_data(junction_data, out_prefix: str):
    """
    Persist JunctionData to disk.
    Saves:
        {out_prefix}_junctions.npy      — junction coordinates
        {out_prefix}_junction_values.npy — junction values
        {out_prefix}_junction_metadata.tsv
    """
    Path(out_prefix).parent.mkdir(parents=True, exist_ok=True)
    np.save(f"{out_prefix}_junctions.npy", junction_data.junctions)
    np.save(f"{out_prefix}_junction_values.npy", junction_data.values)
    junction_data.metadata.to_csv(
        f"{out_prefix}_junction_metadata.tsv", sep="\t", index=False
    )


def save_scores(scores_df: pd.DataFrame, out_path: str):
    """Save a tidy scores DataFrame to TSV."""
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    scores_df.to_csv(out_path, sep="\t", index=False)


def save_anndata_list(adata_list, out_prefix: str):
    """
    Save a list of AnnData objects (from score_interval / score_variant).
    Each AnnData → {out_prefix}_scorer_{i}.h5ad
    """
    Path(out_prefix).parent.mkdir(parents=True, exist_ok=True)
    for i, adata in enumerate(adata_list):
        path = f"{out_prefix}_scorer_{i}.h5ad"
        adata.write_h5ad(path)


def save_output(output, out_dir: str, prefix: str, output_types: list):
    """
    Save all modalities from an Output object.
    Handles TrackData and JunctionData differently.
    """
    from alphagenome.models import dna_client
    from alphagenome.data import junction_data as jd

    Path(out_dir).mkdir(parents=True, exist_ok=True)
    saved = []

    for ot in output_types:
        attr = ot.name.lower()
        data = getattr(output, attr, None)
        if data is None:
            continue

        out_prefix = f"{out_dir}/{prefix}_{attr}"
        if isinstance(data, jd.JunctionData):
            save_junction_data(data, out_prefix)
            saved.append(f"{attr} (junctions)")
        else:
            # TrackData
            save_track_data(data, out_prefix)
            saved.append(f"{attr}: shape={data.values.shape}")

    return saved


# ═══════════════════════════════════════════════════════════════════════════════
# Genome helpers
# ═══════════════════════════════════════════════════════════════════════════════

def make_variant(row: pd.Series):
    """Create a genome.Variant from a TSV row."""
    from alphagenome.data import genome
    return genome.Variant(
        chromosome=row["CHROM"],
        position=int(row["POS"]),       # 1-based
        reference_bases=row["REF"],
        alternate_bases=row["ALT"],
    )


def make_interval_from_bed_row(row: pd.Series, seq_len=None):
    """Create a genome.Interval from a BED row, optionally resized."""
    from alphagenome.data import genome
    interval = genome.Interval(row["chrom"], int(row["start"]), int(row["end"]))
    if seq_len is not None:
        interval = interval.resize(seq_len)
    return interval


def variant_to_interval(variant, seq_len):
    """Build an interval centred on a variant, resized to seq_len."""
    return variant.reference_interval.resize(seq_len)


# ═══════════════════════════════════════════════════════════════════════════════
# Output filtering helpers
# ═══════════════════════════════════════════════════════════════════════════════

def filter_output(output, cfg: dict):
    """
    Apply Output.filter_ontology_terms() if the user specified
    ontology_terms in config.

    Returns a (possibly filtered) Output.
    """
    from alphagenome.data import ontology

    terms = cfg.get("ontology_terms", [])
    if terms:
        ont_terms = ontology.from_curies(terms)
        output = output.filter_ontology_terms(ont_terms)

    return output
