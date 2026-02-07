# rules/plots.smk — Summary statistics plots (seaborn/matplotlib)
#
# Custom visualisations: heatmaps, box plots, score matrices.
# For official AlphaGenome viz, see visualize.smk.

rule run_plots:
    """Generate heatmaps and score plots from pipeline results."""
    input:
        # Depend on interval + variant + interval score outputs
        expand(
            f"{RESULTS}/intervals/{{name}}.done",
            name=INTERVAL_NAMES,
        ) if INTERVAL_NAMES else [],
        f"{RESULTS}/variants/all_scores.tsv" if NUM_CHUNKS > 0 else [],
        (f"{RESULTS}/interval_scores/all_interval_scores.tsv"
         if INTERVAL_NAMES else []),
    output:
        touch(f"{RESULTS}/plots/.done"),
    log:
        f"{LOGS}/plots.log",
    params:
        results_dir = RESULTS,
        out_dir     = f"{RESULTS}/plots",
    shell:
        """
        python workflow/scripts/plot_tracks.py \
            --results-dir {params.results_dir} \
            --out-dir {params.out_dir} \
            2>&1 | tee {log}
        """
