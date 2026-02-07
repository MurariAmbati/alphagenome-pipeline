# Makefile — Convenience wrappers around Snakemake
# Usage:
#   make setup        # Create conda env + set API key
#   make run          # Run the full pipeline
#   make test         # Just the smoke test
#   make dry-run      # See what would happen
#   make clean        # Remove all results
#   make help         # Show all targets

SHELL := /bin/bash
SNAKEMAKE := snakemake -s workflow/Snakefile --configfile config/config.yaml

.PHONY: help setup run test dry-run metadata intervals variants plots clean

help:  ## Show this help
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | \
		awk 'BEGIN {FS = ":.*?## "}; {printf "  \033[36m%-15s\033[0m %s\n", $$1, $$2}'

setup:  ## Create conda env and source .env
	conda env create -f environment.yaml || conda env update -f environment.yaml
	@echo ""
	@echo "==> Run:  conda activate alphagenome"
	@echo "==> Then: source .env   (or set ALPHAGENOME_API_KEY in your shell)"

run:  ## Run the full pipeline
	$(SNAKEMAKE) --cores 1

test:  ## Run only the smoke test
	$(SNAKEMAKE) smoke_test --cores 1

dry-run:  ## Dry-run: show what would execute
	$(SNAKEMAKE) -n

metadata:  ## Fetch track metadata only
	$(SNAKEMAKE) fetch_metadata --cores 1

intervals:  ## Predict on intervals only
	$(SNAKEMAKE) predict_intervals --cores 1

variants:  ## Score variants only
	$(SNAKEMAKE) score_variants --cores 1

plots:  ## Generate plots only
	$(SNAKEMAKE) plots --cores 1

clean:  ## Remove all results, logs, and Snakemake cache
	rm -rf results/ logs/ .snakemake/
	mkdir -p results logs

unlock:  ## Unlock Snakemake (if it crashed mid-run)
	$(SNAKEMAKE) --unlock
