# Step07: GENCODE v50 Gene-Class Prediction

Step07 benchmarks the dense PubMedBERT gene-summary embedding matrix `M`
against the selected 50-component MESIC gene embedding `P` for predicting
GENCODE v50 / Ensembl 116 gene classes. It is a supervised evaluation step; it
does not refit PubMedBERT or RossPCA, and it does not use Step06 core-gene
tables.

Some upstream generated filenames still contain `genespar`. Those strings are
legacy artifact labels retained for compatibility with earlier generated
outputs; the public method name is MESIC.

## Inputs

Step07 reads two generated upstream files and one versioned external GENCODE
file. The full GENCODE GTF is not uploaded in Supplemental Data because it is
about 119 MiB compressed and the manuscript Supplemental Data limit is 30 MB.
The wrapper first derives a local GENCODE label table from the downloaded raw
GTF and the Step05 gene order if that derived table is not already present
under `results/`.

Generated Step02 PubMedBERT matrix:

```text
results/step02_pubmedbert_embedding/
  genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz
```

Required arrays:

```text
genes           shape (21788,)
raw_embeddings  shape (21788, 768)
```

The code accepts `embeddings` if `raw_embeddings` is absent, but the existing
reported results used `raw_embeddings`.

Generated Step05 selected MESIC basis:

```text
results/step05_selected_basis/
  genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz
```

Required arrays:

```text
genes  shape (21788,)
P      shape (21788, 50)
```

The code accepts `Z` if `P` is absent, but the existing reported results used
`P`.

Raw GENCODE v50 / Ensembl 116 annotation GTF:

```text
external_artifacts/gencode/
  gencode.v50.annotation.gtf.gz
```

This is a versioned public GENCODE release file, not a MESIC-derived table.
The path above is the default local path used by the Step07 wrappers. A
different local path can be supplied with `GENCODE_GTF=/path/to/gencode.v50.annotation.gtf.gz`.

## Label Provenance

The Step07 benchmark label table is not a raw GENCODE file. It is generated
locally from the public raw GENCODE GTF and the generated Step05 selected basis
gene order.

Raw external source:

```text
gencode.v50.annotation.gtf.gz
```

Download URL:

```text
https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz
```

The GTF header records GENCODE release 50, Ensembl 116, GRCh38, and date
2026-04-08.

Expected SHA256 checksum:

```text
83fba3e9b03f0b8c958f3595c6c350adc55f468abf8b0e47b6d5284cfe13a453
```

To generate the local Step07 label-input files from the raw GTF:

```bash
python pipeline/step07_gene_class_prediction/scripts/build_gencode_v50_gene_type_labels.py \
  --basis-npz results/step05_selected_basis/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz \
  --gencode-gtf external_artifacts/gencode/gencode.v50.annotation.gtf.gz \
  --outdir results/step07_gene_class_prediction/label_input
```

Derivation rule:

```text
Use only GTF records where feature == gene.
Match each MESIC gene symbol exactly to the GENCODE gene_name attribute.
Use gene_type, or gene_biotype if gene_type is absent.
If multiple gene records match one symbol, assign the most frequent gene_type.
Resolve frequency ties lexicographically.
If no record matches, assign MISSING_GENCODE_LABEL.
```

Generated label-input files:

```text
results/step07_gene_class_prediction/label_input/
  mesic_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv
  gencode_v50_ensembl116_gene_type_counts_for_mesic_n21788.tsv
  gencode_v50_gene_type_label_provenance.json
```

The generated label-table columns are:

```text
gene
gencode_v50_gene_type
all_gencode_gene_type_counts
n_gencode_gene_records
```

The generated label table has 21,788 data rows. The generated unfiltered
label-count table summarizes all assigned labels across these 21,788 genes,
including missing labels and classes with fewer than 20 genes.

External GENCODE source provenance is documented in:

```text
external_artifacts/README.md
```

The generated derivation metadata is written to:

```text
results/step07_gene_class_prediction/label_input/gencode_v50_gene_type_label_provenance.json
```

## Benchmark Label Filtering

Before classifier fitting, Step07:

1. keeps rows whose `gene` is present in the PubMedBERT matrix;
2. removes labels beginning with `MISSING_`;
3. keeps all GENCODE classes with at least 20 genes;
4. removes genes with multiple retained labels after filtering.

For the existing reported results this leaves 21,674 genes across 13 classes.
No genes are removed by the multiple-retained-label rule.

Retained class counts:

```text
protein_coding                           18482
miRNA                                     1838
snoRNA                                     396
lncRNA                                     278
unprocessed_pseudogene                     254
transcribed_unprocessed_pseudogene          99
IG_V_gene                                   72
TR_J_gene                                   66
TR_V_gene                                   60
snRNA                                       49
processed_pseudogene                        40
rRNA                                        20
unitary_pseudogene                          20
```

The filtered benchmark label table is sorted by `gene_type` and then `gene`
before repeated stratified folds are generated.

## Full Benchmark

From the repository root:

```bash
bash pipeline/step07_gene_class_prediction/run_gene_class_prediction.sh
```

If
`results/step07_gene_class_prediction/label_input/mesic_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv`
is absent, this wrapper first runs
`build_gencode_v50_gene_type_labels.py` using the local GENCODE GTF at
`external_artifacts/gencode/gencode.v50.annotation.gtf.gz`, unless
`GENCODE_GTF` points elsewhere. Before deriving labels, the wrapper checks that
the local GTF exists and matches the expected SHA256 checksum above.

Default design:

```text
features = M,P
classifiers = LR,RF,XGB
n_splits = 5
n_repeats = 5
seed = 20260717
min_class_count = 20
top_n_classes = 0
save_predictions = 1
save_probabilities = 0
```

Splits are generated by `RepeatedStratifiedKFold` with `random_state=20260717`.
For each split and classifier, the classifier seed is
`seed + split_i * 100 + classifier_index`, where `split_i` is one-based and
`classifier_index` is zero-based within `LR,RF,XGB`.

Classifier settings:

```text
LR:
  StandardScaler()
  LogisticRegression(max_iter=5000, solver=lbfgs)

RF:
  RandomForestClassifier(n_estimators=500, max_features=sqrt)

XGB:
  XGBClassifier(objective=multi:softprob, n_estimators=500,
                max_depth=4, learning_rate=0.05,
                subsample=0.9, colsample_bytree=0.9,
                eval_metric=mlogloss, tree_method=hist)
```

The script writes deterministic gzip outputs by setting gzip `mtime=0`.

## Optional Per-Fold Swarm

The primary reviewer-facing command is the full benchmark wrapper above. The
repository also contains optional helpers for distributing the same repeated-CV
work over one job per repeat/fold:

```bash
python pipeline/step07_gene_class_prediction/scripts/make_gene_class_swarm.py
```

This writes:

```text
pipeline/step07_gene_class_prediction/
  pubmedbert_m_vs_p_gencode_v50_gene_class_5repeat_5folds.swarm
```

The swarm file contains 25 rows under the default 5-repeat, 5-fold design. Each
row runs:

```text
pipeline/step07_gene_class_prediction/scripts/run_one_gene_class_fold.py
```

After all fold jobs finish, collect them with:

```bash
python pipeline/step07_gene_class_prediction/scripts/collect_gene_class_cv.py
python pipeline/step07_gene_class_prediction/scripts/check_gene_class_results.py
```

No current Step07 submit wrapper records a fixed Biowulf resource request, so a
methods description should not invent a specific submitted swarm command unless
that command is separately documented.

## Smoke Test

The smoke wrapper runs LR only, on `M` and `P`, with two folds:

```bash
bash pipeline/step07_gene_class_prediction/run_gene_class_smoke.sh
```

This is an environment/path check, not the reported benchmark.

## Outputs

The full benchmark writes generated local files under:

```text
results/step07_gene_class_prediction/
```

Canonical output files:

```text
clean_gencode_v50_pubmedbert_gene_labels.tsv
label_counts.tsv
fold_metrics.tsv
per_class_metrics.tsv
paired_m_vs_p_by_fold.tsv
paired_m_vs_p_summary.tsv
repeat_pooled_metrics.tsv
summary_by_condition_fold_mean.tsv
summary_by_condition_repeat_pooled.tsv
fold_assignments.tsv.gz
predictions.tsv.gz
metadata.json
```

`clean_gencode_v50_pubmedbert_gene_labels.tsv` has 21,674 rows and columns
`gene` and `gene_type`.

`fold_metrics.tsv` has one row per feature, classifier, repeat, and fold. For
the full benchmark it has 150 data rows.

Columns:

```text
feature
classifier
repeat
fold
split
n_test
accuracy
balanced_accuracy
macro_f1
weighted_f1
fit_predict_seconds
mlogloss
```

`per_class_metrics.tsv` has one row per feature, classifier, repeat, fold, and
class. For the full benchmark it has 1,950 data rows.

`paired_m_vs_p_by_fold.tsv` compares `P` minus `M` metrics within each
classifier, repeat, and fold. For the full benchmark it has 75 data rows.

`repeat_pooled_metrics.tsv` pools held-out predictions within each repeat,
feature, and classifier. For the full benchmark it has 30 data rows.

`fold_assignments.tsv.gz` records train/test membership for each retained gene
and split. For the full benchmark it has 541,850 data rows.

`predictions.tsv.gz` records held-out predictions. For the full benchmark it has
650,220 data rows and columns:

```text
feature
classifier
repeat
fold
gene
true_label
pred_label
correct
```

`metadata.json` records input paths, selected feature keys, classifier settings,
class counts, split design, and label-construction summary.

## Manuscript Table Bridge

The main-text gene-type prediction table is rendered from the generated Step07
fold-mean summary, rather than maintained as a manually copied manuscript table:

```bash
python pipeline/step07_gene_class_prediction/scripts/export_table1_gencode_gene_type_prediction_latex.py
```

Default input:

```text
results/step07_gene_class_prediction/summary_by_condition_fold_mean.tsv
```

Default output:

```text
results/step07_gene_class_prediction/table1_gencode_gene_type_prediction.tex
```

The bridge validates that the summary contains the default reported M/P by
LR/RF/XGB rows, orders them as in Table 1, rounds metrics to four decimals, and
writes the full LaTeX `table` environment. This is a deterministic manuscript
rendering layer, not a new analysis result. The full Step07 wrapper runs this
bridge after the generated-output checker when the default reported Table 1
design is used.

## Figure 2 Bridge

The Figure 2 confusion-matrix notebook reads a small row-normalized plotting
table, but that table is generated from the Step07 held-out predictions:

```bash
python pipeline/step07_gene_class_prediction/scripts/export_figure2_gene_type_confusion_matrices.py
```

Default inputs:

```text
results/step07_gene_class_prediction/predictions.tsv.gz
results/step07_gene_class_prediction/metadata.json
results/step07_gene_class_prediction/label_counts.tsv
```

Default outputs:

```text
figure_plotting/data/figure2_gene_type_confusion_matrices_row_percent.tsv
figure_plotting/data/figure2_gene_type_confusion_matrices_metadata.json
figure_plotting/data/figure2_gene_type_confusion_matrices_step07_link_audit.json
```

The bridge filters the held-out predictions to the reported XGBoost classifier
and the two displayed feature sets, `M` and `P`, pools predictions over the
five repeats and five folds, completes the full 13-by-13 true/predicted label
grid for each feature, and computes row percentages within each true gene
class. `row_prediction_total` is the total number of held-out predictions for
that feature and true class, including zero-count predicted classes.

The Figure 2 notebook itself only plots this prepared table:

```text
figure_plotting/notebooks/figure2_gene_type_confusion_matrices.ipynb
```

## Validation

After the full benchmark:

```bash
python pipeline/step07_gene_class_prediction/scripts/check_gene_class_results.py
```

The checker validates the generated result-file schema, row counts, retained
class counts, gzip headers, and generated label-table order against the Step05
selected basis. It does not read
`results/step07_gene_class_prediction/expected_outputs.json`.
