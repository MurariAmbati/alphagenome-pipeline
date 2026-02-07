#!/usr/bin/env bash
# Run the full AlphaGenome pipeline using the conda env directly.
set -euo pipefail
cd "$(dirname "$0")"

# Load API key
source .env

# Use the conda env's Python/Snakemake directly
export PATH="/opt/anaconda3/envs/alphagenome/bin:$PATH"

echo "🧬 Starting AlphaGenome full pipeline (all 11 output types)..."
echo "   $(date)"
echo ""

snakemake --cores 1 --rerun-incomplete 2>&1 | tee pipeline.log

echo ""
echo "🏁 Pipeline finished at $(date)"
echo "   Output files: $(find results -type f | wc -l)"
