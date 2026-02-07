# rules/smoke_test.smk — Validate API connectivity

rule run_smoke_test:
    """Run the AlphaGenome smoke test to verify auth + basic prediction."""
    output:
        f"{RESULTS}/smoke_test/result.json",
    log:
        f"{LOGS}/smoke_test.log",
    shell:
        """
        python workflow/scripts/smoke_test.py \
            --config config/config.yaml \
            --output {output} \
            2>&1 | tee {log}
        """
