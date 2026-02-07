# rules/ism.smk — In-Silico Mutagenesis (ISM)
#
# Runs ISM on small genomic intervals to systematically test the effect
# of every possible single-base substitution.

rule run_ism:
    """Run ISM analysis on a single interval from the ISM BED file."""
    input:
        smoke = f"{RESULTS}/smoke_test/result.json",
        bed   = config.get("ism_intervals_bed", "data/input/ism_intervals.bed"),
    output:
        f"{RESULTS}/ism/{{ism_interval_name}}.done",
    log:
        f"{LOGS}/ism_{{ism_interval_name}}.log",
    params:
        out_dir = f"{RESULTS}/ism",
    shell:
        """
        python workflow/scripts/ism_analysis.py \
            --config config/config.yaml \
            --interval-name {wildcards.ism_interval_name} \
            --out-dir {params.out_dir} \
            2>&1 | tee {log}
        """
