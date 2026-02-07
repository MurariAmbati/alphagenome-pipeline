# rules/predict_intervals.smk — Predict on genomic intervals from BED file
#
# Two strategies:
#   1. Per-interval (Snakemake parallelism) — one rule per interval
#   2. Batch (API parallelism) — single rule, predict_intervals() with max_workers

rule run_predict_interval:
    """Predict AlphaGenome outputs for one genomic interval."""
    input:
        smoke = f"{RESULTS}/smoke_test/result.json",
        bed   = config.get("intervals_bed", "data/input/intervals.bed"),
    output:
        f"{RESULTS}/intervals/{{interval_name}}.done",
    log:
        f"{LOGS}/predict_interval_{{interval_name}}.log",
    params:
        out_dir = f"{RESULTS}/intervals",
    shell:
        """
        python workflow/scripts/predict_interval.py \
            --config config/config.yaml \
            --interval-name {wildcards.interval_name} \
            --out-dir {params.out_dir} \
            2>&1 | tee {log}
        """


rule run_predict_intervals_batch:
    """Predict ALL intervals in batch using predict_intervals() with max_workers."""
    input:
        smoke = f"{RESULTS}/smoke_test/result.json",
        bed   = config.get("intervals_bed", "data/input/intervals.bed"),
    output:
        touch(f"{RESULTS}/intervals/batch.done"),
    log:
        f"{LOGS}/predict_intervals_batch.log",
    params:
        out_dir = f"{RESULTS}/intervals",
    shell:
        """
        python workflow/scripts/predict_interval.py \
            --config config/config.yaml \
            --batch \
            --out-dir {params.out_dir} \
            2>&1 | tee {log}
        """
