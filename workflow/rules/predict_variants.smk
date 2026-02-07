# rules/predict_variants.smk — Raw ref/alt predictions for variants
#
# Unlike score_variants which returns scalar scores, this returns the full
# VariantOutput (reference + alternate tracks) for detailed comparison.

rule run_predict_variant:
    """Predict ref/alt tracks for a single variant."""
    input:
        smoke = f"{RESULTS}/smoke_test/result.json",
        tsv   = config.get("variants_tsv", "data/input/variants.tsv"),
    output:
        f"{RESULTS}/variant_predictions/{{variant_id}}.done",
    log:
        f"{LOGS}/predict_variant_{{variant_id}}.log",
    params:
        out_dir = f"{RESULTS}/variant_predictions",
    shell:
        """
        python workflow/scripts/predict_variant.py \
            --config config/config.yaml \
            --variant-id {wildcards.variant_id} \
            --out-dir {params.out_dir} \
            2>&1 | tee {log}
        """


rule run_predict_variants_batch:
    """Predict ref/alt tracks for ALL variants in batch."""
    input:
        smoke = f"{RESULTS}/smoke_test/result.json",
        tsv   = config.get("variants_tsv", "data/input/variants.tsv"),
    output:
        touch(f"{RESULTS}/variant_predictions/batch.done"),
    log:
        f"{LOGS}/predict_variants_batch.log",
    params:
        out_dir = f"{RESULTS}/variant_predictions",
    shell:
        """
        python workflow/scripts/predict_variant.py \
            --config config/config.yaml \
            --batch \
            --out-dir {params.out_dir} \
            2>&1 | tee {log}
        """
