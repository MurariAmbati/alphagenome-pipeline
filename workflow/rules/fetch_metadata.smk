# rules/fetch_metadata.smk — Download track metadata per modality

rule run_fetch_metadata:
    """Pull per-modality track metadata (tissues, cell types, ontology terms)."""
    input:
        f"{RESULTS}/smoke_test/result.json",
    output:
        f"{RESULTS}/metadata/manifest.txt",
    log:
        f"{LOGS}/fetch_metadata.log",
    params:
        out_dir = f"{RESULTS}/metadata",
    shell:
        """
        python workflow/scripts/fetch_metadata.py \
            --config config/config.yaml \
            --out-dir {params.out_dir} \
            2>&1 | tee {log}
        """
