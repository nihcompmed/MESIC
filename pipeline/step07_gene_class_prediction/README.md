# Step07: GENCODE v50 Gene-Class Prediction

Step07 benchmarks cleaned PubMedBERT `M` features against the selected seed021
RossPCA `P` features for predicting GENCODE v50 / Ensembl 116 gene classes.

This is Step07 in the paper-ordered repository. The local provenance folder was
named as a later step in the old execution order; the final repo uses the paper
order.

## Inputs

Generated Step02 PubMedBERT matrix:

```text
results/step02_pubmedbert_embedding/genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz
```

Tracked Step05 selected basis:

```text
results/step05_selected_basis/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz
```

Tracked GENCODE v50 / Ensembl 116 exact-symbol labels:

```text
pipeline/step07_gene_class_prediction/input_data/
  genespar_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv
```

The label table contains all 21,788 Step05 genes in the same order. The
benchmark removes missing labels and keeps all gene classes with at least 20
genes, leaving 21,674 genes across 13 classes.

## Label Construction

The tracked label table is used for deterministic reruns. To rebuild it from a
GENCODE GTF, provide `gencode.v50.annotation.gtf.gz`:

```bash
python pipeline/step07_gene_class_prediction/scripts/build_gencode_v50_gene_type_labels.py \
  --gencode-gtf /path/to/gencode.v50.annotation.gtf.gz
```

Assignment rule: exact GeneSPAR symbol to `gene_name` on GENCODE `gene`
records. If multiple gene records match one symbol, assign the most frequent
`gene_type`; ties are resolved lexicographically.

## Full Benchmark

From the repository root, after Step02 has produced the local ignored `M` NPZ:

```bash
bash pipeline/step07_gene_class_prediction/run_gene_class_prediction.sh
```

Default design:

```text
features = M,P
classifiers = LR,RF,XGB
n_splits = 5
n_repeats = 5
seed = 20260717
min_class_count = 20
```

Classifier settings:

```text
LR: StandardScaler + LogisticRegression(max_iter=5000, solver=lbfgs)
RF: RandomForestClassifier(n_estimators=500, max_features=sqrt)
XGB: XGBClassifier(n_estimators=500, max_depth=4, learning_rate=0.05,
     subsample=0.9, colsample_bytree=0.9, tree_method=hist)
```

The script writes deterministic gzip outputs by setting gzip `mtime=0`.

## Smoke Test

```bash
bash pipeline/step07_gene_class_prediction/run_gene_class_smoke.sh
```

The smoke test runs LR only on `M` and `P` with two folds. It is meant to check
the local ML environment and path configuration, not to reproduce the final
reported metrics.

## Validation

```bash
python pipeline/step07_gene_class_prediction/scripts/check_gene_class_results.py
```

The checker validates tracked output checksums, uncompressed gzip payload
checksums, expected row counts, label counts, and the label gene order against
the Step05 selected basis.
