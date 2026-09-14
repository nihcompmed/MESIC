# Step04 Results

This is a local output directory. It may be empty in the GitHub repository
before Step04 is run. In a post-run working copy, this folder contains the
generated Step04 run manifest, summary tables, model-selection figure, fit
directories, and PCA baseline output.

Naming note: `ross`, `RossPCA`, `rosspca`, and the vendored module name
`ross_proj`/`ROSS-Proj` are repository aliases for the same Step04
sparse-projection PCA method; they are not separate algorithms in this
pipeline. The manuscript describes this estimator generically as a sparse
PCA-like method because the standalone ROSS-PCA method manuscript was under
review at the time of submission.

Step04 uses the uncentered Step02 PubMedBERT matrix and the Step03 Horn
decision `k=50`. The RossPCA estimator centers the matrix internally; the
ordinary PCA baseline centers the matrix before randomized SVD.

The generated run manifest defines a Slurm array sweep with 404 RossPCA fits:

```text
lambda_score = 0.01, 0.1, 0.5, 1.0
random_normalized seeds = 1..100 for each lambda_score
PCA-initialized seed = 2023 for each lambda_score
lambda_ortho = 0.1
total_steps = 5000
subsample_fraction = 0.05
```

Applying the documented Step04 model-selection rule to the historical sweep
selected:

```text
fit_tag = k50_ls1_seed021_random_normalized
lambda_score = 1.0
init = random_normalized
seed = 21
```

Generated summary-level outputs:

```text
manifest/rosspca_run_manifest.tsv
summary/collect_metadata.json
summary/rosspca_sweep_metrics.tsv
summary/rosspca_sweep_group_summary.tsv
summary/rosspca_sweep_component_metrics.tsv
summary/pca_baseline_metrics.tsv
summary/combined_model_selection_points.tsv
figures/Figure_S1.png
figures/Figure_S1.jpg
figures/Figure_S1.tif
figures/Figure_S1.pdf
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

The durable reviewer-facing contract for this step is documented in
`pipeline/step04_rosspca_sweep/README.md`; do not treat pre-existing files
under `results/` as required shipped inputs.

The per-fit RossPCA NPZ schema generated under `fits/<fit_tag>/` is:

```text
genes
P
Z
W
mean
```

For this Step04 configuration, `P` and `Z` are 21,788 x 50 gene-component
coordinate matrices, `W` is 50 x 768, and `mean` is a 768-vector.
