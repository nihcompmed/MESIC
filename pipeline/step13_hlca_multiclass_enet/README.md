# Step13: HLCA Multiclass Elastic-Net Interpretation

Step13 fits multinomial elastic-net logistic regression models that predict the
final Step12 Banovich/Kropski HLCA Leiden consensus clusters from the
standardized 49-component MESIC cell embedding.

Step13 starts from two generated upstream analysis outputs:

1. Step09 Banovich/Kropski HLCA projection NPZ:
   `results/step09_expression_projection/hlca_banovich_kropski/banovich_newP_corefiltered_for_leiden_precompute.npz`
2. Step12 0.95 final Leiden consensus-label table:
   `results/step12_hlca_leiden_consensus/consensus/final_labels/final_consensus_labels_threshold_0p95.tsv`

The historical `banovich_newP_corefiltered...` filename is retained because it
is part of the existing generated-output contract. It does not change the
public method name; the current method name is MESIC.

## Input Contract

Required generated upstream files:

```text
results/step09_expression_projection/hlca_banovich_kropski/banovich_newP_corefiltered_for_leiden_precompute.npz
  arrays: X_leiden float32 [121894, 49], cell_ids [121894]

results/step12_hlca_leiden_consensus/consensus/final_labels/final_consensus_labels_threshold_0p95.tsv
  required columns: either cell_id plus leiden_final_label, or cell_index plus leiden_final_label
  expected labels: C1, C2, C3, C4, C5, C6, uncertain
```

Required compact metadata from earlier steps:

```text
results/step09_expression_projection/hlca_banovich_kropski/hlca_banovich_kropski_seed021_corefiltered_component_core_overlap.tsv
results/step08_annotation_enrichment/component_go_reactome_rnacentral_theme_coverage_summary.tsv
```

Step09 drops the zero-core-overlap HLCA component C25 before writing this
projection NPZ, leaving 49 predictors. Step13 uses the `X_leiden` array, not
`Z_cell`, and excludes Step12 cells labeled `uncertain` from model fitting and
testing. With the historical Step12 0.95 final labels, this leaves 117,928
confident cells.

If the Step12 final-label TSV contains `cell_id`, Step13 requires those IDs to
match the Step09 NPZ order exactly. If the TSV contains only `cell_index`,
Step13 requires `cell_index` to be exactly `0..n-1` and then aligns by row
order to the Step09 NPZ `cell_ids`.

Step13 does not read Step15 manuscript-support files for the model fit,
hyperparameter selection, coefficient tables, or held-out metrics.

## Run

From the repository root:

```bash
bash pipeline/step13_hlca_multiclass_enet/run_step13_hlca_multiclass_enet.sh
```

The wrapper sets:

```text
OMP_NUM_THREADS=1
MKL_NUM_THREADS=1
OPENBLAS_NUM_THREADS=1
```

unless those variables are already defined. The scikit-learn model itself uses
`n_jobs=1`. Historical package versions and local/Biowulf runtime context are
recorded in the root README.

Useful options and matching environment variables:

```text
--z-npz / Z49_NPZ
--obs-tsv / OBS_TSV
--component-metadata-tsv / COMPONENT_METADATA_TSV
--annotation-tsv / ANNOTATION_TSV
--outdir / OUTDIR
--feature-key / FEATURE_KEY
--label-col / LABEL_COL
--exclude-labels / EXCLUDE_LABELS
--reuse-cv-grid
```

`--reuse-cv-grid` reuses an existing
`results/step13_hlca_multiclass_enet/multiclass_enet_cv_grid.tsv` only for the
cross-validation table. It still refits the selected train/held-out and
all-confident-cell models before writing coefficients and metrics. For a clean
reviewer rerun, do not use `--reuse-cv-grid`.

## Model Specification

The response variable is Step12 `leiden_final_label` after excluding
`uncertain`. Classes are `C1` through `C6`, reported in plots and summaries as
`L1` through `L6`.

The predictor matrix is the 49-column Step09 `X_leiden` matrix. The held-out
test set is a stratified 20% split with `random_state=20260824`; the remaining
80% is used for cross-validation.

The model is multinomial logistic regression with `solver=saga`,
`penalty=elasticnet`, and balanced class weights.

Model family:

```text
sklearn.linear_model.LogisticRegression
multi-class multinomial fit through solver=saga
penalty=elasticnet
class_weight=balanced
max_iter=4000
tol=0.001
n_jobs=1
```

Cross-validation grid:

```text
C = 0.0001, 0.0002, 0.0003, 0.0005, 0.0007, 0.001,
    0.0015, 0.002, 0.003, 0.005, 0.007, 0.01,
    0.015, 0.02, 0.03, 0.05, 0.07, 0.1
l1_ratio = 0.9, 1.0
cv folds = 4 stratified folds, shuffle=True, random_state=20260824
```

This is 36 grid settings and 144 CV fits. Fold model seeds are
`20260824 + fold_number`.

Selection rules:

```text
max_balanced_accuracy:
  highest mean CV balanced accuracy

one_se_sparse:
  among models within 1 SE of the best mean CV balanced accuracy, choose the
  fewest mean nonzero coefficients; ties by higher balanced accuracy, smaller
  C, then higher l1_ratio

within_0p5pp_sparse:
  among models within 0.005 absolute balanced accuracy of the best mean CV
  balanced accuracy, choose the fewest mean nonzero coefficients with the same
  tie-breaks

within_1pp_sparse:
  same rule within 0.01 absolute balanced accuracy
```

The primary interpretation branch is `within_0p5pp_sparse`, historically
selected at `C=0.007`, `l1_ratio=1.0`.

## Outputs

Generated compact tables:

```text
results/step13_hlca_multiclass_enet/multiclass_enet_cv_grid.tsv
results/step13_hlca_multiclass_enet/multiclass_enet_selected_models.tsv
results/step13_hlca_multiclass_enet/multiclass_enet_heldout_test_metrics.tsv
results/step13_hlca_multiclass_enet/multiclass_enet_component_coefficients_long.tsv
results/step13_hlca_multiclass_enet/multiclass_enet_top10_components.tsv
results/step13_hlca_multiclass_enet/multiclass_enet_interpretation_summary.md
results/step13_hlca_multiclass_enet/multiclass_enet_citation_supported_interpretation.md
```

Per-selection generated compact tables:

```text
results/step13_hlca_multiclass_enet/multiclass_enet_<selection>_component_coefficients_long.tsv
results/step13_hlca_multiclass_enet/multiclass_enet_<selection>_centered_coefficients_wide.tsv
results/step13_hlca_multiclass_enet/multiclass_enet_<selection>_heldout_classification_report.tsv
results/step13_hlca_multiclass_enet/multiclass_enet_<selection>_heldout_confusion_matrix.tsv
```

where `<selection>` is one of `max_balanced_accuracy`, `one_se_sparse`,
`within_0p5pp_sparse`, or `within_1pp_sparse`.

Generated local files ignored by Git:

```text
results/step13_hlca_multiclass_enet/multiclass_enet_<selection>_heldout_predictions.tsv
results/step13_hlca_multiclass_enet/figures/
```

The combined coefficient table has one row per selection, class, and retained
component: 4 selections x 6 classes x 49 components = 1,176 rows. Key columns
are:

```text
selection, cluster_C, cluster_L, feature_col_index, component_1based,
component_code, suggested_component_label, raw_coefficient,
positive_margin_vs_nearest_competitor, negative_margin_vs_nearest_competitor,
centered_coefficient, class_mean_component_score,
global_mean_component_score, class_minus_global_mean_component_score,
typical_support_vs_global, support_direction,
strict_typical_support_vs_nearest_competitor, strict_support_direction
```

Coefficient interpretation is descriptive. It is a discriminative six-class
model, not a mechanism test. Coefficients are class-relative in a multinomial
softmax model; Step13 therefore reports raw coefficients, class-centered
coefficients, nearest-competitor margins, and model/data support scores.

## Reviewer Validation

After running Step13, validate the generated contract:

```bash
bash pipeline/step13_hlca_multiclass_enet/run_step13_check.sh
```

On a fresh checkout before generated outputs exist, check only the documented
source-tree contract:

```bash
bash pipeline/step13_hlca_multiclass_enet/run_step13_check.sh --source-tree-only
```

To also require ignored held-out prediction TSVs from a full local run:

```bash
bash pipeline/step13_hlca_multiclass_enet/run_step13_check.sh --check-generated
```

The historical compact-result manifest can be checked with
`--check-exact-manifest` when those compact historical outputs are present.
That manifest is a checksum aid, not the durable contract.

Expected historical primary-branch facts:

```text
confident cells = 117928
train-for-CV cells = 94342
held-out test cells = 23586
primary selection = within_0p5pp_sparse
primary C = 0.007
primary l1_ratio = 1.0
primary held-out balanced accuracy = 0.9850758358513524
primary held-out macro F1 = 0.971248333484642
primary final all-cell nonzero coefficients = 114
```

## Figure 6 Handoff

Step13 provides the coefficient table used for the current Figure 6 component
weight panel. Export the prepared Figure 6 plotting table with:

```bash
python pipeline/step13_hlca_multiclass_enet/scripts/export_figure6_hlca_enet_weights.py
```

That bridge reads the Step13 primary coefficient table and writes the notebook
input:

```text
figure_plotting/data/figure6_hlca_enet_top_component_weights.tsv
```

Figure 6 is derived from Step13 as follows:

```text
1. read rows from the Step13 within_0p5pp_sparse coefficient table
2. for each L1-L6 cluster, compute coefficient_energy = raw_coefficient^2
3. within that cluster, compute
   relative_weight_percent = 100 * coefficient_energy / sum(coefficient_energy)
4. sort components within each cluster by relative_weight_percent descending
5. keep the top five components per cluster
6. write plot_label and relative_weight_percent for the 3x2 Figure 6 notebook
```

The Figure 6 weight definition is:

```text
100 * raw_coefficient^2 / sum(raw_coefficient^2) within each L1-L6 cluster
```

The display short labels in the Figure 6 bridge are publication-size
abbreviations only; they do not affect model selection, coefficients, ranks, or
percent weights.

If the notebook input table already exists, the bridge checks whether the old
contents match the Step13-derived table before writing the refreshed table. Use
`--strict-existing` to fail instead of overwriting a mismatched existing table.

`figure_plotting/scripts/figure6_hlca_enet_weights_from_step13.py` is a
compatibility wrapper for the Step13-owned bridge.

The legacy wrapper
`pipeline/step13_hlca_multiclass_enet/plot_step13_hlca_multiclass_enet_panel.sh`
is a Step15-facing display helper. It reads Step13 coefficients plus Step15
figure-support count and short-label files and renders PNG/PDF panels. It is
not part of the Step13 model reproducibility contract.
