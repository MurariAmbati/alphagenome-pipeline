# rules/visualize.smk — Official AlphaGenome visualisations
#
# Uses alphagenome.visualization.plot for publication-quality figures:
#   - plot_tracks()      — genomic signal browser
#   - plot_contact_map() — Hi-C contact maps
#   - sashimi_plot()     — splice junction diagrams
#   - seqlogo()          — ISM sequence logos

rule run_visualize:
    """Generate official AlphaGenome visualisations from all results."""
    input:
        # Depend on interval + variant + ISM outputs
        expand(
            f"{RESULTS}/intervals/{{name}}.done",
            name=INTERVAL_NAMES,
        ) if INTERVAL_NAMES else [],
        f"{RESULTS}/variants/all_scores.tsv" if NUM_CHUNKS > 0 else [],
        expand(
            f"{RESULTS}/variant_predictions/{{vid}}.done",
            vid=VARIANT_IDS,
        ) if VARIANT_IDS else [],
        expand(
            f"{RESULTS}/ism/{{name}}.done",
            name=ISM_INTERVAL_NAMES,
        ) if ISM_INTERVAL_NAMES else [],
    output:
        touch(f"{RESULTS}/viz/.done"),
    log:
        f"{LOGS}/visualize.log",
    params:
        results_dir = RESULTS,
        out_dir     = f"{RESULTS}/viz",
    shell:
        """
        python workflow/scripts/visualize.py \
            --config config/config.yaml \
            --results-dir {params.results_dir} \
            --out-dir {params.out_dir} \
            2>&1 | tee {log}
        """
