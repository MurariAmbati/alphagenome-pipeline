# rules/score_variants.smk — Score variants from TSV
#
# Two strategies:
#   1. Chunked (Snakemake parallelism) — chunk_id wildcard
#   2. Batch (API parallelism) — single rule with score_variants() + max_workers

rule run_score_variant_chunk:
    """Score a chunk of variants."""
    input:
        smoke = f"{RESULTS}/smoke_test/result.json",
        tsv   = config.get("variants_tsv", "data/input/variants.tsv"),
    output:
        f"{RESULTS}/variants/chunk_{{chunk_id}}_scores.tsv",
    log:
        f"{LOGS}/score_variant_chunk_{{chunk_id}}.log",
    shell:
        """
        python workflow/scripts/score_variant.py \
            --config config/config.yaml \
            --chunk-id {wildcards.chunk_id} \
            --output {output} \
            2>&1 | tee {log}
        """


rule run_merge_scores:
    """Merge all variant score chunks into a single TSV."""
    input:
        expand(
            f"{RESULTS}/variants/chunk_{{cid}}_scores.tsv",
            cid=range(NUM_CHUNKS),
        ),
    output:
        f"{RESULTS}/variants/all_scores.tsv",
    log:
        f"{LOGS}/merge_scores.log",
    params:
        input_dir = f"{RESULTS}/variants",
    shell:
        """
        python workflow/scripts/merge_scores.py \
            --input-dir {params.input_dir} \
            --output {output} \
            2>&1 | tee {log}
        """


rule run_score_variants_batch:
    """Score ALL variants in batch using score_variants() with max_workers."""
    input:
        smoke = f"{RESULTS}/smoke_test/result.json",
        tsv   = config.get("variants_tsv", "data/input/variants.tsv"),
    output:
        f"{RESULTS}/variants/all_scores_batch.tsv",
    log:
        f"{LOGS}/score_variants_batch.log",
    shell:
        """
        python workflow/scripts/score_variant.py \
            --config config/config.yaml \
            --batch \
            --output {output} \
            2>&1 | tee {log}
        """
