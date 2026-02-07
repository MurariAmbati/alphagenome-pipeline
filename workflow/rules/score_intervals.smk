# rules/score_intervals.smk — Score intervals using interval scorers
#
# Uses score_interval / score_intervals to compute summary statistics
# (e.g. RNA-seq expression via GeneMaskScorer).

rule run_score_interval:
    """Score a single interval."""
    input:
        smoke = f"{RESULTS}/smoke_test/result.json",
        bed   = config.get("intervals_bed", "data/input/intervals.bed"),
    output:
        f"{RESULTS}/interval_scores/{{interval_name}}_scores.tsv",
    log:
        f"{LOGS}/score_interval_{{interval_name}}.log",
    shell:
        """
        python workflow/scripts/score_interval.py \
            --config config/config.yaml \
            --interval-name {wildcards.interval_name} \
            --output {output} \
            2>&1 | tee {log}
        """


rule run_merge_interval_scores:
    """Merge all per-interval scores into one file."""
    input:
        expand(
            f"{RESULTS}/interval_scores/{{name}}_scores.tsv",
            name=INTERVAL_NAMES,
        ),
    output:
        f"{RESULTS}/interval_scores/all_interval_scores.tsv",
    log:
        f"{LOGS}/merge_interval_scores.log",
    run:
        import pandas as pd
        frames = []
        for f in input:
            df = pd.read_csv(f, sep="\t")
            if len(df):
                frames.append(df)
        merged = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
        merged.to_csv(output[0], sep="\t", index=False)


rule run_score_intervals_batch:
    """Score ALL intervals in batch using score_intervals() with max_workers."""
    input:
        smoke = f"{RESULTS}/smoke_test/result.json",
        bed   = config.get("intervals_bed", "data/input/intervals.bed"),
    output:
        f"{RESULTS}/interval_scores/all_interval_scores_batch.tsv",
    log:
        f"{LOGS}/score_intervals_batch.log",
    shell:
        """
        python workflow/scripts/score_interval.py \
            --config config/config.yaml \
            --batch \
            --output {output} \
            2>&1 | tee {log}
        """
