# rules/gene_annotation.smk — Gene annotation from GTF
#
# Requires gtf_path to be set in config.yaml.
# Skipped automatically if gtf_path is empty.

rule run_gene_annotation:
    """Parse GTF and extract gene-level annotations."""
    input:
        smoke = f"{RESULTS}/smoke_test/result.json",
    output:
        f"{RESULTS}/gene_annotation/gene_annotation.done",
    log:
        f"{LOGS}/gene_annotation.log",
    params:
        out_dir = f"{RESULTS}/gene_annotation",
    shell:
        """
        python workflow/scripts/gene_annotation.py \
            --config config/config.yaml \
            --out-dir {params.out_dir} \
            2>&1 | tee {log}
        """
