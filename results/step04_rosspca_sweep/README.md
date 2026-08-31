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

Those generated fit directories contain NPZ arrays and per-fit metadata and are
ignored by Git. Step05 reads the selected fit directory and exports the selected
basis.
