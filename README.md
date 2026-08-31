# GeneSPAR

This repository is the submission-oriented GeneSPAR code and reproducibility
bundle. It is being rebuilt from the local working tree into a paper-ordered,
auditable structure rather than copied wholesale from historical scratch
folders.

Current repository status: Steps 00 through 15 have been migrated. Remaining
work before upload should be limited to final manuscript cross-checks and any
explicit source-data deposition decisions.

## Final Pipeline Order

The public repository uses one-to-one `pipeline/` and `results/` folders. A
`results/stepXX_*` folder may contain large ignored outputs locally after the
step is rerun; the GitHub-tracked version should contain only the files needed
to recreate and audit those outputs.

```text
pipeline/step00_gene_universe/
results/step00_gene_universe/

pipeline/step01_ncbi_summary_texts/
results/step01_ncbi_summary_texts/

pipeline/step02_pubmedbert_embedding/
results/step02_pubmedbert_embedding/

pipeline/step03_horn_parallel_analysis/
results/step03_horn_parallel_analysis/

pipeline/step04_rosspca_sweep/
results/step04_rosspca_sweep/

pipeline/step05_selected_basis/
results/step05_selected_basis/

pipeline/step06_component_core_genes/
results/step06_component_core_genes/

pipeline/step07_gene_class_prediction/
results/step07_gene_class_prediction/

pipeline/step08_annotation_enrichment/
results/step08_annotation_enrichment/

pipeline/step09_expression_projection/
results/step09_expression_projection/

pipeline/step10_cardiomyocyte_outliers/
results/step10_cardiomyocyte_outliers/

pipeline/step11_hlca_reference_projection/
results/step11_hlca_reference_projection/

pipeline/step12_hlca_leiden_consensus/
results/step12_hlca_leiden_consensus/

pipeline/step13_hlca_multiclass_enet/
results/step13_hlca_multiclass_enet/

pipeline/step14_hlca_unknown_transfer/
results/step14_hlca_unknown_transfer/

pipeline/step15_manuscript_figures/
results/step15_manuscript_figures/
```

## Fixed Version Choices

- Final `P` basis: `k50_ls1_seed021_random_normalized`.
- Final selected RossPCA setting: `lambda_score=1.0`, `lambda_ortho=0.1`,
  `seed=21`.
- The GenePT-released `NCBI_summary_of_genes.json` is included so Step00 can be
  rerun from repo-contained files.
- The 43 NCBI Datasets download-package contamination strings were removed or
  repaired before the final PubMedBERT embedding and RossPCA selection.
- Gene-class prediction uses the current GENCODE v50 / Ensembl 116 benchmark.

## Reproducibility Policy

The guaranteed text-input reproduction path starts from a compressed frozen
33,703-row GenePT-vs-GeneSPAR-2026 comparison table under
`data/frozen_inputs/`, not from live NCBI pages. Step01 materializes the large
TSVs under `results/step01_ncbi_summary_texts/` locally, but those materialized
TSVs are ignored by Git. NCBI redownload scripts are provenance utilities; NCBI
pages can drift and should not be treated as the exact reproduction source.

Large upstream datasets, model caches, full RossPCA sweep fits, and exploratory
Biowulf task folders are intentionally excluded from the clean GitHub release.

Step02 PubMedBERT matrix outputs may exist locally under
`results/step02_pubmedbert_embedding/`, but they are ignored by Git. The upload
tracks the code and expected-output manifest, not the generated matrices.

Step03 Horn parallel-analysis chunks and the collected NPZ may exist locally
under `results/step03_horn_parallel_analysis/`, but they are ignored by Git. The
upload tracks the small JSON/TSV decision summary documenting `k=50`.

Step04 RossPCA sweep fit directories may exist locally under
`results/step04_rosspca_sweep/fits/` and `pca_baseline/`, but they are ignored
by Git. The upload tracks the sweep manifest, summary tables, and
model-selection figure documenting the seed021 selected fit.

Step05 tracks the canonical selected seed021 basis NPZ because downstream steps
depend on it directly. The duplicate exact-tag NPZ and local timing file are
ignored.

Step06 tracks the selected component-core gene tables, GMT, modeled background,
and metadata because the full bundle is about 1 MB and is the direct input to
annotation enrichment. The fit-specific simple TSV/GMT aliases are generated
locally but ignored because they duplicate the canonical selected files.

Step07 is the paper-ordered GENCODE v50 / Ensembl 116 gene-class prediction
benchmark. The upload tracks the label inputs and full compact benchmark result
bundle. Local smoke-test folders and per-fold swarm outputs are ignored.

Step08 is the paper-ordered GO/Reactome/RNAcentral annotation-enrichment layer
over the Step06 selected component cores. The upload tracks the compact tabular
result bundle and the external GMT snapshots so the enrichment does not depend
on live database drift. Optional card figures are generated later only if they
are selected for manuscript figures.

Step09 projects cardiomyocyte and Banovich/Kropski HLCA expression matrices into
the selected seed021 Z space. The upload tracks projection code, external-input
manifests, matched-gene tables, component-core overlap audits, and projection
summaries. The large expression inputs and generated Z NPZ matrices remain
local/ignored and are validated through `expected_outputs.json`.

Step10 analyzes cardiomyocyte Step09 Z scores after dropping C25, the component
with zero matched fixed-point core genes in the cardiomyocyte expression data.
The upload tracks the Mahalanobis summary, top-one-percent outlier table,
label-enrichment table, row-IterPR summaries, and the unweighted SAGA
elastic-net model-selection bundle. The full all-cell ranked ledger and figure
renders are regenerated locally and ignored by Git.

Step11 validates the Banovich/Kropski HLCA core-filtered Step09 reference
matrix and precomputes reusable KNN/Leiden graph caches for the later consensus
clustering step. The upload tracks the compact reference audit and graph
specification; the Step09 reference NPZ and Step11 precompute directory remain
local/ignored generated artifacts.

Step12 runs the Banovich/Kropski HLCA Leiden sweep over six neighbor counts,
20 resolutions, and 1,000 seeds, then selects the final `nn40`,
`resolution=0.275`, exact-six-cluster branch by seed-count and exact pairwise
ARI diagnostics. The upload tracks compact seed-outcome, pairwise-ARI, and
consensus summaries. The raw 120,000 partitions, pairwise chunks, row-level
labels, confidence table, and optional figures remain local/ignored generated
artifacts.

Step13 fits multinomial elastic-net models to predict the final Step12
high-confidence six-cluster labels from the Step09 49D HLCA GeneSPAR Z matrix.
The upload tracks compact CV, held-out-test, coefficient, and interpretation
tables. Per-cell held-out predictions and rendered figures remain local/ignored
generated artifacts.

Step14 transfers full-HLCA `ann_level_2 == Unknown` cells into the semantic
Step12 reference and compares that placement with a scANVI `ann_level_2`
50-nearest-neighbor transfer. The upload tracks compact summaries and label
count tables. Query caches, reference scANVI caches, per-cell assignments,
joined comparison ledgers, and rendered figures remain local/ignored generated
artifacts.

Step15 owns manuscript-facing figure scripts and small figure-support inputs.
The 2.8 MB joined UMAP/Leiden/spectral/HLCA annotation table is tracked because
it is a final figure-support file, not a GB-level upstream matrix. Rendered
manuscript figures are regenerated locally and ignored by Git.
