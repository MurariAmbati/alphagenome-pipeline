# data/README.md
# Data Directory

## Input files

| File | Format | Description |
|------|--------|-------------|
| `input/variants.tsv` | Tab-separated | Variants to score. Columns: `variant_id`, `CHROM`, `POS`, `REF`, `ALT`. `POS` is **1-based** (hg38 or mm10). |
| `input/intervals.bed` | Tab-separated (BED-like) | Genomic intervals for prediction. Columns: `chrom`, `start`, `end`, `name`. Coordinates are **0-based, end-exclusive**. |

## Adding your own data

1. Copy the example file and edit:
   ```bash
   cp data/input/variants.tsv data/input/my_variants.tsv
   ```
2. Update `config/config.yaml` to point to your file:
   ```yaml
   variants_tsv: "data/input/my_variants.tsv"
   ```
3. Re-run the pipeline:
   ```bash
   snakemake --cores 1
   ```

## Coordinate reminders

- **Variants**: `POS` is 1-based (matches VCF convention).
- **Intervals**: `start` is 0-based, `end` is exclusive (matches BED convention).
- **CHROM**: Must start with `chr` (e.g., `chr1`, `chrX`).
- **Assembly**: hg38 for human, mm10 for mouse.
