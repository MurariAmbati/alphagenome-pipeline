# AlphaGenome Pipeline

A **complete** Snakemake pipeline covering the **full AlphaGenome SDK** surface — predictions, scoring, ISM, gene annotation, and official visualization.

```
alphagenome-pipeline/
├── config/
│   ├── config.yaml              ← Main pipeline configuration (all features)
│   └── samples.tsv              ← Optional sample sheet
├── workflow/
│   ├── Snakefile                ← Snakemake entry-point (20+ targets)
│   ├── rules/
│   │   ├── smoke_test.smk       ← API connectivity check
│   │   ├── fetch_metadata.smk   ← Pull track metadata
│   │   ├── predict_intervals.smk← Interval predictions (single + batch)
│   │   ├── predict_variants.smk ← Ref/alt variant predictions (single + batch)
│   │   ├── score_variants.smk   ← Variant scoring (chunked + batch)
│   │   ├── score_intervals.smk  ← Interval scoring (single + batch)
│   │   ├── ism.smk              ← In-silico mutagenesis
│   │   ├── gene_annotation.smk  ← GTF gene annotation
│   │   ├── visualize.smk        ← Official AlphaGenome plots
│   │   └── plots.smk            ← Custom summary plots
│   ├── scripts/
│   │   ├── utils.py             ← Shared helpers (client, I/O, resolvers, scorers)
│   │   ├── smoke_test.py        ← Smoke test script
│   │   ├── fetch_metadata.py    ← Metadata fetcher
│   │   ├── predict_interval.py  ← Interval predictions (single + batch)
│   │   ├── predict_variant.py   ← Ref/alt variant predictions (single + batch)
│   │   ├── predict_sequence.py  ← Arbitrary DNA sequence predictions
│   │   ├── score_variant.py     ← Variant scoring (chunked + batch)
│   │   ├── score_interval.py    ← Interval scoring (single + batch)
│   │   ├── merge_scores.py      ← Chunk merger
│   │   ├── ism_analysis.py      ← In-silico mutagenesis
│   │   ├── gene_annotation.py   ← GTF gene annotation
│   │   ├── fold_intervals.py    ← Train/valid/test fold intervals
│   │   ├── visualize.py         ← Official AlphaGenome visualization
│   │   └── plot_tracks.py       ← Custom seaborn/matplotlib plots
│   └── envs/
│       ├── alphagenome.yaml     ← Conda env for AlphaGenome rules
│       └── plotting.yaml        ← Conda env for plotting
├── data/
│   ├── input/
│   │   ├── variants.tsv         ← Example variants (hg38, 1-based POS)
│   │   ├── intervals.bed        ← Example intervals (0-based BED)
│   │   └── ism_intervals.bed    ← Example ISM intervals (small regions)
│   └── README.md
├── results/                     ← All pipeline outputs (git-ignored)
├── logs/                        ← Per-rule log files (git-ignored)
├── notebooks/
│   └── explore_results.ipynb    ← Interactive results explorer
├── profiles/
│   └── default/config.yaml      ← Snakemake profile
├── environment.yaml             ← Conda environment definition
├── Makefile                     ← Convenience shortcuts
├── .env.example                 ← API key template
├── .gitignore
└── README.md
```

---

## SDK Coverage

This pipeline covers **100%** of the AlphaGenome Python SDK:

| SDK Feature | Script | Rule | Status |
|---|---|---|---|
| `predict_interval()` | predict_interval.py | predict_intervals.smk | ✅ |
| `predict_intervals()` (batch) | predict_interval.py --batch | predict_intervals.smk | ✅ |
| `predict_sequence()` | predict_sequence.py | standalone | ✅ |
| `predict_sequences()` (batch) | predict_sequence.py --batch | standalone | ✅ |
| `predict_variant()` | predict_variant.py | predict_variants.smk | ✅ |
| `predict_variants()` (batch) | predict_variant.py --batch | predict_variants.smk | ✅ |
| `score_variant()` | score_variant.py | score_variants.smk | ✅ |
| `score_variants()` (batch) | score_variant.py --batch | score_variants.smk | ✅ |
| `score_interval()` | score_interval.py | score_intervals.smk | ✅ |
| `score_intervals()` (batch) | score_interval.py --batch | score_intervals.smk | ✅ |
| `score_ism_variants()` | ism_analysis.py | ism.smk | ✅ |
| `output_metadata()` | fetch_metadata.py | fetch_metadata.smk | ✅ |
| All 11 OutputTypes | config.yaml | everywhere | ✅ |
| `variant_scorers` (20 scorers) | utils.py | score_variants | ✅ |
| `interval_scorers` (GeneMask) | utils.py | score_intervals | ✅ |
| `ism.ism_variants()` | ism_analysis.py | ism.smk | ✅ |
| `ism.ism_matrix()` | ism_analysis.py | ism.smk | ✅ |
| `gene_annotation` (GTF) | gene_annotation.py | gene_annotation.smk | ✅ |
| `fold_intervals` | fold_intervals.py | standalone | ✅ |
| `plot_tracks()` | visualize.py | visualize.smk | ✅ |
| `plot_contact_map()` | visualize.py | visualize.smk | ✅ |
| `sashimi_plot()` | visualize.py | visualize.smk | ✅ |
| `seqlogo()` | visualize.py | visualize.smk | ✅ |
| `plot_transcripts()` | visualize.py | visualize.smk | ✅ |
| Output filtering | utils.py | everywhere | ✅ |
| `TrackData` / `JunctionData` I/O | utils.py | everywhere | ✅ |

---

## Quick Start

### 1. Create the Conda environment

```bash
conda env create -f environment.yaml
conda activate alphagenome
```

### 2. Set your API key

```bash
# Option A — environment variable (recommended)
export ALPHAGENOME_API_KEY="AIzaSy..."

# Option B — copy .env.example → .env, fill in the key, then:
source .env
```

### 3. Run the pipeline

```bash
# Full pipeline (all stages)
snakemake --cores 1

# Core pipeline (skip ISM, gene annotation, variant predictions)
snakemake core --cores 1

# Just smoke test
snakemake smoke_test --cores 1
```

---

## Pipeline Stages

### Stage 1: Smoke Test
Validates API key + connectivity with a minimal DNase prediction.

### Stage 2: Fetch Metadata
Downloads all available track metadata (tissues, cell types, ontology terms) per output modality. Use this to discover what `ontology_terms` to put in your config.

### Stage 3: Predict Intervals
Run AlphaGenome predictions on genomic intervals from `data/input/intervals.bed`.
- **Per-interval**: `snakemake predict_intervals --cores 4` (Snakemake parallelism)
- **Batch API**: `snakemake predict_intervals_batch --cores 1` (API-level parallelism)

### Stage 4: Score Variants
Score variants from `data/input/variants.tsv` using recommended variant scorers.
- **Chunked**: `snakemake score_variants --cores 4` (one job per chunk)
- **Batch API**: `snakemake score_variants_batch --cores 1` (API-level parallelism)

### Stage 5: Predict Variants (Ref/Alt Tracks)
Get full reference and alternate track predictions for each variant.
- **Per-variant**: `snakemake predict_variants --cores 4`
- **Batch API**: `snakemake predict_variants_batch --cores 1`

### Stage 6: Score Intervals
Compute summary interval scores (e.g. RNA-seq expression via GeneMaskScorer).
- **Per-interval**: `snakemake score_intervals --cores 4`
- **Batch API**: `snakemake score_intervals_batch --cores 1`

### Stage 7: In-Silico Mutagenesis (ISM)
Systematically mutate every base in small intervals and score effects.
```bash
snakemake ism --cores 1
```
Configure ISM intervals in `data/input/ism_intervals.bed` (keep ≤200 bp).

### Stage 8: Gene Annotation
Parse a GENCODE GTF to extract TSS, protein-coding genes, MANE transcripts.
```bash
# First set gtf_path in config.yaml, then:
snakemake gene_annotation --cores 1
```

### Stage 9: Plots + Visualization
- **Custom plots** (seaborn heatmaps, score bar charts): `snakemake plots --cores 1`
- **Official AlphaGenome viz** (plot_tracks, contact maps, sashimi, seqlogo): `snakemake visualize --cores 1`

---

## Configuration

Edit `config/config.yaml` to control:

| Setting | Description | Default |
|---|---|---|
| `organism` | "human" (hg38) or "mouse" (mm10) | "human" |
| `sequence_length` | 16384, 131072, 524288, or 1048576 | 1048576 |
| `requested_outputs` | List of OutputType names | [DNASE, RNA_SEQ, CAGE] |
| `ontology_terms` | List of tissue/cell ontology IDs | [lung, brain] |
| `max_workers` | Parallel API workers for batch calls | 5 |
| `batch_chunk_size` | Variants per Snakemake chunk job | 50 |
| `ism_scorer_key` | Which scorer for ISM | DNASE |
| `ism_vocabulary` | ISM mutation alphabet | ACGT |
| `gtf_path` | GENCODE GTF for gene annotation | "" (disabled) |
| `fold_subset` | "test", "valid", or "train" | "" (disabled) |

### All 11 Output Types

```
DNASE, ATAC, RNA_SEQ, CAGE, CHIP_HISTONE, CHIP_TF,
SPLICE_SITES, SPLICE_SITE_USAGE, SPLICE_JUNCTIONS,
CONTACT_MAPS, PROCAP
```

---

## Input File Formats

### Variants TSV (`data/input/variants.tsv`)
```
variant_id    CHROM    POS    REF    ALT
rs12740374    chr1     109275684    G    T
```
- `CHROM`: must start with "chr"
- `POS`: 1-based (VCF style)
- hg38 (human) or mm10 (mouse)

### Intervals BED (`data/input/intervals.bed`)
```
chrom    start    end    name
chr1     109270000    109280000    SORT1_locus
```
- 0-based, end-exclusive (standard BED)

### ISM Intervals BED (`data/input/ism_intervals.bed`)
```
chrom    start    end    name
chr1     109275600    109275750    SORT1_enhancer_core
```
- Same format as intervals.bed
- Keep regions ≤200 bp (ISM scales as O(L × 3))

---

## Output Structure

```
results/
├── smoke_test/
│   └── result.json               ← API connectivity check
├── metadata/
│   ├── dnase_metadata.tsv         ← Available tracks per modality
│   ├── rna_seq_metadata.tsv
│   └── manifest.txt
├── intervals/
│   ├── SORT1_locus_dnase_values.npy
│   ├── SORT1_locus_dnase_metadata.tsv
│   └── SORT1_locus.done
├── variants/
│   ├── chunk_0_scores.tsv
│   └── all_scores.tsv            ← Merged variant scores
├── variant_predictions/
│   ├── rs12740374_SORT1/
│   │   ├── reference/ref_dnase_values.npy
│   │   └── alternate/alt_dnase_values.npy
│   └── rs12740374_SORT1.done
├── interval_scores/
│   └── all_interval_scores.tsv   ← Interval scorer results
├── ism/
│   ├── SORT1_enhancer_core_ism_scores.tsv
│   └── SORT1_enhancer_core.done
├── gene_annotation/
│   ├── tss_positions.tsv
│   ├── mane_select_transcripts.tsv
│   └── gene_intervals.bed
├── plots/                        ← Custom seaborn plots
│   ├── variants/variant_raw_scores.png
│   └── *_heatmap.png
├── viz/                          ← Official AlphaGenome plots
│   ├── intervals/*_tracks.png
│   ├── variants/*_diff.png
│   └── ism/*_seqlogo.png
└── fold_intervals/               ← Train/valid/test splits
    └── test_fold_intervals.tsv
```

---

## Batch vs Chunked Execution

The pipeline offers **two parallelism strategies** for large jobs:

| Strategy | Command | How it works |
|---|---|---|
| **Chunked** (default) | `snakemake score_variants --cores 4` | Snakemake creates N chunk jobs, each scoring `batch_chunk_size` variants sequentially |
| **Batch API** | `snakemake score_variants_batch --cores 1` | Single job calls `score_variants()` with `max_workers` parallel API threads |

Use **chunked** when you have a cluster (SLURM, LSF) for Snakemake to distribute jobs.
Use **batch API** for single-machine runs where API parallelism is more efficient.

---

## Standalone Scripts

All scripts work outside Snakemake too:

```bash
# Predict on a custom DNA sequence
python workflow/scripts/predict_sequence.py --seq GATTACA... --out results/seq/test

# Get fold intervals for benchmarking
python workflow/scripts/fold_intervals.py --config config/config.yaml --out-dir results/folds

# Score a single variant interactively
python workflow/scripts/score_variant.py --config config/config.yaml --chunk-id 0 --output test.tsv
```
