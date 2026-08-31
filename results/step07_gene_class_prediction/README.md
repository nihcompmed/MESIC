# Step07 Results

This folder contains the current cleaned PubMedBERT `M` versus selected seed021
RossPCA `P` GENCODE v50 / Ensembl 116 gene-class benchmark.

Tracked outputs:

```text
clean_gencode_v50_pubmedbert_gene_labels.tsv
fold_assignments.tsv.gz
fold_metrics.tsv
label_counts.tsv
metadata.json
paired_m_vs_p_by_fold.tsv
paired_m_vs_p_summary.tsv
per_class_metrics.tsv
predictions.tsv.gz
repeat_pooled_metrics.tsv
summary_by_condition_fold_mean.tsv
summary_by_condition_repeat_pooled.tsv
expected_outputs.json
```

Canonical design:

```text
features = M,P
classifiers = LR,RF,XGB
n_splits = 5
n_repeats = 5
seed = 20260717
n_clean_labeled_genes = 21674
n_classes = 13
```

The headline paired table is:

```text
paired_m_vs_p_summary.tsv
```

The classifier-specific mean `P - M` macro-F1 differences are:

```text
LR  = -0.03919547902220971
RF  = -0.003270155748659587
XGB =  0.002995066460701956
```

So this benchmark should not be summarized as a universal `P` improvement over
`M`. The result is classifier-dependent.
