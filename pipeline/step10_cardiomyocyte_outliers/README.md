# Step10: Cardiomyocyte Outlier Analysis

Step10 analyzes the cardiomyocyte Step09 Z matrix from the final seed021
GeneSPAR basis. It defines global cell-level outliers, tests label enrichment
among those outliers, and fits an elastic-net logistic-regression summary of the
components associated with top-outlier membership.

This step does not remake the selected P basis, does not redownload the
cardiomyocyte expression data, and does not use historical alternative-basis
artifacts.

## Inputs

Generated Step09 cardiomyocyte Z matrix:

```text
results/step09_expression_projection/cardiomyocyte/z_cell_k50_ls1_seed021.npz
```

This file is intentionally ignored by Git. It is recreated by Step09 after the
cardiomyocyte H5AD is placed under `external_artifacts/` or supplied through
`CARDIOMYOCYTE_H5AD`.

Tracked Step09 component-overlap audit:

```text
results/step09_expression_projection/cardiomyocyte/cardiomyocyte_seed021_component_core_overlap.tsv
```

Cardiomyocyte metadata source:

```text
external_artifacts/cardiomyocyte/sample_heart_data.h5ad
```

Step10 reads only `obs` metadata and `obsm/X_umap` from this H5AD. The public
source website for the original cardiomyocyte data is documented in
`external_artifacts/README.md` and `external_artifacts/step09_expression_projection.json`.

Tracked Step08 component labels:

```text
results/step08_annotation_enrichment/component_card_display_table.tsv
```

## Step10a: Confirm Cardiomyocyte Z

Step10 starts from the Step09 cardiomyocyte Z NPZ. The current audited matrix
has:

```text
n_cells = 15846
source_n_components = 50
matched_genes = 18558
zero-core-overlap component = C25
```

## Step10b: Drop C25 And Compute Global Distances

C25 is dropped because it has zero Step06 fixed-point core genes among the
matched cardiomyocyte expression genes. The remaining 49 standardized component
scores are used to fit a Ledoit-Wolf covariance estimate and compute squared
Mahalanobis distances:

```text
D2_i = (z_i - mu)' Sigma^{-1} (z_i - mu)
```

Run:

```bash
bash pipeline/step10_cardiomyocyte_outliers/run_step10_mahalanobis.sh
```

The main output folder is:

```text
results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/
```

## Step10c: Call Top 1 Percent Outliers

Cells are ranked by decreasing squared Mahalanobis distance. The top 1 percent
is defined by rank:

```text
ceil(0.01 * 15846) = 159 cells
```

The complete ranked ledger is generated locally as:

```text
results/step10_cardiomyocyte_outliers/global_ledoitwolf_mahalanobis_drop_zero_core/global_mahalanobis_ranked.tsv
```

It is ignored by Git because it is a several-MB row-level regeneration artifact.
The tracked GitHub bundle keeps the top-1-percent cells, summary statistics, and
label-enrichment table.

## Step10d: Test Label Enrichment

The enrichment table uses one-sided Fisher exact tests for:

```text
SubCluster
cell_type_leiden0.6
disease
biosample_id
```

The current key enrichment checks are:

```text
SubCluster CM-X1: 117 of 159 top outliers
disease HCM: 104 of 159 top outliers
```

The HCM enrichment test is descriptive of the outlier set. HCM status is not
used as the elastic-net response.

## Step10e: Fit Outlier-Vs-Rest Elastic Net

The elastic-net model predicts top-1-percent global outlier membership versus
all remaining cardiomyocytes from the same 49 signed standardized component
scores.

Run:

```bash
bash pipeline/step10_cardiomyocyte_outliers/run_step10_outlier_elasticnet.sh
```

Model settings:

```text
sklearn LogisticRegression
solver = saga
penalty = elasticnet
class_weight = None
max_iter = 200000
tol = 0.0001
random_state = 21
folds = 5 stratified folds
C = 0.001,0.002,0.003,0.005,0.0075,0.01,0.015,0.02,0.03,0.05,0.075,0.1,0.15,0.2,0.5,1.0
l1_ratio = 0.1,0.3,0.5,0.7,0.9,1.0
```

Selection rule:

```text
1. keep only settings converged in every CV fold
2. require AUROC, average precision, prevalence-matched F1, and
   prevalence-matched accuracy to be within declared tolerances of their best
   converged values
3. among eligible settings, minimize coefficient-energy effective number
4. use higher top-five coefficient-energy fraction as the first tie-breaker
```

Current selected model:

```text
C = 0.075
l1_ratio = 0.9
mean validation AUROC = 0.9467160874953432
mean validation average precision = 0.4453957647903918
final nonzero coefficients at abs > 1e-8 = 30
```

## Step10f: Plot Optional Outlier Summary Figure

Run after the Mahalanobis and elastic-net outputs exist:

```bash
bash pipeline/step10_cardiomyocyte_outliers/plot_step10_cardiomyocyte_outliers.sh
```

This produces a compact disease-composition and component-weight figure under:

```text
results/step10_cardiomyocyte_outliers/figures/
```

The figure folder is ignored until we decide which manuscript figure version to
ship.

## Step10g: Historical Artifact Exclusion

Historical cardiomyocyte outputs using an alternative basis or dropping a
different component are not part of the final Step10 path. The current Step10
component filter is driven only by the seed021 Step09 core-overlap table, which
drops C25.

## Validation

Validate the tracked Step10 bundle:

```bash
python pipeline/step10_cardiomyocyte_outliers/scripts/check_step10_cardiomyocyte_outliers.py
```

Also validate local generated outputs, including the ignored all-cell ranked
ledger:

```bash
python pipeline/step10_cardiomyocyte_outliers/scripts/check_step10_cardiomyocyte_outliers.py --check-generated
```
