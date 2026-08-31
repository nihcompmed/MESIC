# Step13: HLCA Multiclass Elastic-Net Interpretation

This step fits multinomial elastic-net logistic regression models that predict
the final Step12 Banovich/Kropski HLCA consensus cluster labels from the
standardized 49-component GeneSPAR cell embedding.

The final run uses:

- input Z matrix: `results/step09_expression_projection/hlca_banovich_kropski/banovich_newP_corefiltered_for_leiden_precompute.npz`
- label table: `results/step12_hlca_leiden_consensus/consensus/final_labels/final_consensus_labels_threshold_0p95.tsv`
- label column: `leiden_final_label`
- excluded label: `uncertain`
- classes: `C1` through `C6`, reported as `L1` through `L6`
- predictors: 49 retained components after dropping C25 in the HLCA projection
- model family: scikit-learn multinomial logistic regression with `solver=saga`,
  `penalty=elasticnet`, and balanced class weights
- train/held-out split: stratified 80/20, `random_state=20260824`
- CV grid: 18 `C` values crossed with `l1_ratio={0.9, 1.0}`

Run:

```bash
bash pipeline/step13_hlca_multiclass_enet/run_step13_hlca_multiclass_enet.sh
```

Plot the manuscript support panel:

```bash
bash pipeline/step13_hlca_multiclass_enet/plot_step13_hlca_multiclass_enet_panel.sh
```

The full rerun requires local regenerated outputs from earlier steps. The
Step09 HLCA Z NPZ and Step12 per-cell final-label table are intentionally not
tracked by Git, but their expected paths are stable.
