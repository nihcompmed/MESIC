# Step04 Results

In the GitHub-tracked state, this folder contains the Step04 run manifest,
summary tables, model-selection figure, and `expected_outputs.json`.

Tracked summary-level outputs:

```text
manifest/rosspca_run_manifest.tsv
summary/collect_metadata.json
summary/rosspca_sweep_metrics.tsv
summary/rosspca_sweep_group_summary.tsv
summary/rosspca_sweep_component_metrics.tsv
summary/pca_baseline_metrics.tsv
summary/combined_model_selection_points.tsv
figures/fig_k50_lambda_sweep_energy_size.png
```

In a local post-run working copy, this folder may also contain:

```text
fits/
pca_baseline/
step04_environment_audit.json
```

Those generated fit directories contain NPZ arrays and per-fit metadata. They
are ignored by Git because the historical full Step04 result folder was about
`2.6G`.

Current selected fit from the tracked Step04 summaries:

```text
selected_fit_tag = k50_ls1_seed021_random_normalized
lambda_score = 1.0
lambda_ortho = 0.1
seed = 21
median_core_size = 18.0
median_energy_retained = 0.05057649003181808
```

Step05 is responsible for copying the selected fit into the canonical selected
basis location.
