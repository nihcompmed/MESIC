# Step10 cardiomyocyte outlier analysis

Step10 analyzes the cardiomyocyte MESIC projection produced by Step09. It asks
whether a small set of cardiomyocytes are global outliers in MESIC component
space, summarizes which metadata labels are enriched among those cells, and
fits a sparse elastic-net logistic model that predicts the top-outlier flag from
MESIC component scores.

This step is a local Python analysis. There is no Slurm, sbatch, or swarm
submission for Step10.

## Inputs

Run Step10 after Steps08 and 09 have been reproduced.

Required generated upstream inputs:

- `results/step09_expression_projection/cardiomyocyte/z_cell_k50_ls1_seed021.npz`
  - Produced by Step09 cardiomyocyte projection.
  - Contains 15,846 cells and 50 MESIC components.
  - Step10 reads the standardized `X_leiden` array, not the unstandardized
    `Z_cell` array.
- `results/step09_expression_projection/cardiomyocyte/cardiomyocyte_seed021_component_core_overlap.tsv`
  - Produced by the Step09 cardiomyocyte audit.
  - Identifies MESIC components whose core genes have no overlap with the
    matched cardiomyocyte expression genes.
- `results/step08_annotation_enrichment/component_card_display_table.tsv`
  - Produced by Step08.
  - Used only to attach reviewer-readable component names to Step10 coefficient
    and row-interpretation tables.

Required public source-download input:

- `external_artifacts/cardiomyocyte/sample_heart_data.h5ad`
  - This is the processed cardiomyocyte H5AD prepared from the public SCP1303
    download in Step09.
  - Step10 reads only `obs` metadata and `obsm/X_umap` from this file.
  - Step10 does not read its expression matrix and does not perform expression
    normalization.

These paths are the default paths used by the scripts. If a reviewer writes the
same files to a different location, pass the alternative paths with the command
line flags documented below.

## Analysis

The Step09 cardiomyocyte projection has 50 MESIC components. Component C25 has
zero core-gene overlap with the matched cardiomyocyte expression genes according
to the Step09 overlap audit. Step10 drops C25 before computing global outliers
and before fitting the elastic-net model. C25 is a Step10 downstream-analysis
decision, not a Step09 projection decision: Step09 still writes all 50
components.

Global outliers are defined from the remaining 49 standardized MESIC component
scores. The script fits a Ledoit-Wolf covariance estimator to all 15,846
cardiomyocytes, computes squared Mahalanobis distance for each cell, ranks cells
from largest to smallest distance, and labels the top 1% as global outliers.
For 15,846 cells, this gives `ceil(0.01 * 15846) = 159` top-outlier cells.

Label enrichments are computed after the outlier labels are fixed. The tested
metadata columns are:

- `SubCluster`
- `cell_type_leiden0.6`
- `disease`
- `biosample_id`

For each label level, Step10 uses a one-sided Fisher exact test for enrichment
among the top 1% outlier cells.

The elastic-net analysis uses the same 49 standardized component scores and the
same top-1% outlier indicator (`global_top_0p01`) as the binary response. It
uses scikit-learn logistic regression with:

- solver: `saga`
- penalty: `elasticnet`
- class weight: `None`
- maximum iterations: `200000`
- tolerance: `0.0001`
- random state: `21`
- 5-fold stratified cross-validation with shuffled folds and random state `21`
- `C` grid:
  `0.001, 0.002, 0.003, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.5, 1.0`
- `l1_ratio` grid:
  `0.1, 0.3, 0.5, 0.7, 0.9, 1.0`

This is 96 elastic-net hyperparameter settings and 480 cross-validation model
fits, followed by one final refit for the selected setting.

The selected setting is chosen only from the cross-validation outputs. A setting
must converge in all folds and lie within these tolerances of the best observed
metrics:

- AUROC within `0.01`
- average precision within `0.03`
- F1 at the observed prevalence within `0.03`
- accuracy at the observed prevalence within `0.005`

Among eligible settings, Step10 minimizes the coefficient-energy effective
number and then breaks ties by larger top-five coefficient-energy fraction,
larger AUROC, and larger F1.

In the historical run used for the manuscript, the selected model used
`C = 0.075` and `l1_ratio = 0.9`. The mean cross-validation AUROC was
`0.9467160874953432`, the mean average precision was `0.4453957647903918`,
and the final refit had 30 nonzero coefficients at absolute value greater than
`1e-8`.

## Run

Run the complete Step10 analysis:

```bash
bash pipeline/step10_cardiomyocyte_outliers/run_step10_cardiomyocyte_outliers.sh
```

Run only the Mahalanobis outlier and enrichment analysis:

```bash
bash pipeline/step10_cardiomyocyte_outliers/run_step10_mahalanobis.sh
```

Run only the elastic-net sweep after the Mahalanobis ranked table exists:

```bash
bash pipeline/step10_cardiomyocyte_outliers/run_step10_outlier_elasticnet.sh
```

Optional path overrides for the Mahalanobis script:

```bash
python pipeline/step10_cardiomyocyte_outliers/scripts/compute_cardiomyocyte_mahalanobis.py \
  --z-npz results/step09_expression_projection/cardiomyocyte/z_cell_k50_ls1_seed021.npz \
  --cardiomyocyte-h5ad external_artifacts/cardiomyocyte/sample_heart_data.h5ad \
  --component-core-overlap-tsv results/step09_expression_projection/cardiomyocyte/cardiomyocyte_seed021_component_core_overlap.tsv \
  --component-labels-tsv results/step08_annotation_enrichment/component_card_display_table.tsv \
  --outdir results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core
```

Optional path overrides for the elastic-net script:

```bash
python pipeline/step10_cardiomyocyte_outliers/scripts/sweep_outlier_elasticnet.py \
  --z-npz results/step09_expression_projection/cardiomyocyte/z_cell_k50_ls1_seed021.npz \
  --ranked-tsv results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_mahalanobis_ranked.tsv \
  --component-core-overlap-tsv results/step09_expression_projection/cardiomyocyte/cardiomyocyte_seed021_component_core_overlap.tsv \
  --component-labels-tsv results/step08_annotation_enrichment/component_card_display_table.tsv \
  --outdir results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core
```

## Outputs

Step10 writes generated files under
`results/step10_cardiomyocyte_outliers/`. These files are generated outputs,
not required source files for a fresh GitHub checkout.

Mahalanobis and enrichment outputs:

- `results/step10_cardiomyocyte_outliers/component_core_gene_heart_overlap.tsv`
- `results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_mahalanobis_ranked.tsv`
- `results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_top1pct_cells.tsv`
- `results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_top1pct_label_enrichment.tsv`
- `results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_mahalanobis_summary.tsv`
- `results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/run_metadata.json`
- `results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_top1pct_row_iterpr_zprime/seed021_drop_zero_core_global_top1pct_row_iterpr_cells.tsv`
- `results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_top1pct_row_iterpr_zprime/seed021_drop_zero_core_global_top1pct_row_iterpr_components_long.tsv`
- `results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_top1pct_row_iterpr_zprime/seed021_drop_zero_core_global_top1pct_all_row_iterpr_component_frequency.tsv`
- `results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_top1pct_row_iterpr_zprime/seed021_drop_zero_core_global_top1pct_hcm_only_row_iterpr_component_frequency.tsv`
- `results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_top1pct_row_iterpr_zprime/run_metadata.json`

Elastic-net outputs:

- `results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_cv_fold_metrics.tsv`
- `results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_cv_coefficients_long.tsv`
- `results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_cv_sweep_summary.tsv`
- `results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_cv_selection_candidates.tsv`
- `results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_selected_model_summary.tsv`
- `results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_selected_final_coefficients.tsv`
- `results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_selected_top25_coefficients.tsv`
- `results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/enet_saga_selected_cv_coefficient_summary.tsv`
- `results/step10_cardiomyocyte_outliers/outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/run_metadata.json`

The all-cell ranked table
`results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_mahalanobis_ranked.tsv`
is used inside Step10 by the elastic-net script. It should be regenerated by
running Step10, not distributed as a required input.

Optional display figures are made by:

```bash
bash pipeline/step10_cardiomyocyte_outliers/plot_step10_cardiomyocyte_outliers.sh
```

This writes:

- `results/step10_cardiomyocyte_outliers/figures/cardiomyocyte_seed021_outlier_enet_summary.png`
- `results/step10_cardiomyocyte_outliers/figures/cardiomyocyte_seed021_outlier_enet_summary.pdf`
- `results/step10_cardiomyocyte_outliers/figures/cardiomyocyte_seed021_outlier_enet_summary_figure_audit.tsv`

## Validation

Check that the Step10 source tree is documented consistently, without requiring
generated result files:

```bash
python pipeline/step10_cardiomyocyte_outliers/scripts/check_step10_cardiomyocyte_outliers.py --source-tree-only
```

After running Step10, validate the generated tables and historical invariants:

```bash
python pipeline/step10_cardiomyocyte_outliers/scripts/check_step10_cardiomyocyte_outliers.py
```

The checker verifies the source-tree contract and the generated-output
invariants directly. It does not read
`results/step10_cardiomyocyte_outliers/expected_outputs.json`; that file is a
legacy run manifest from an earlier tracking policy and is not the
reviewer-facing reproducibility contract.
