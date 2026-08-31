# GeneSPAR Pipeline Internal README Draft

Draft date: 2026-08-30

This file is the first-pass, internal, readme-like pipeline map for preparing a
correct GitHub repository submission. It is not yet a public README. It is meant
to keep the full project story explicit enough that we can audit one numbered
step at a time before deciding what belongs in the final repository.

## Current Working Rule

Do not treat every folder in the working directory as part of the repository to
upload. The working directory contains historical attempts, local figures,
Biowulf mirrors, manuscript drafts, generated outputs, and side branches. The
current reproducible spine appears to be:

- `redopipeline/` for the cleaned PubMedBERT gene-summary M -> RossPCA P steps.
- selected later `GeneSPARbiowulf/biowulf20260822_*` and
  `GeneSPARbiowulf/biowulf20260824_*` task mirrors for the newer seed021
  cell-level analyses.
- `overleaf_genespar_manuscript/scripts/` for several final figure generators.
- `overleaf_genespar_manuscript/figures/` for manuscript-facing figure outputs.

Resolved repository rule as of 2026-08-30:

- Use the most recent cleaned PubMedBERT -> RossPCA P generated after removing
  the 43 NCBI Datasets download-package contamination strings from the summary
  text input.
- The final basis is `k50_ls1_seed021_random_normalized`.
- Do not use the old `seed077` basis for the current paper or GitHub release.
- The final GitHub repository should use the paper order for folders:
  `step07_gene_class_prediction/` and `step08_annotation_enrichment/`.
- The current local `redopipeline/` folders preserve the older execution order;
  they are provenance sources, not the final folder names.

## Repository Form Being Built

The upload repository is being built inside `gitrepo260830/`. It uses
paper-ordered `pipeline/stepXX_*` folders and exactly corresponding
`results/stepXX_*` folders. Step folders own runnable scripts and job wrappers;
result folders contain only the outputs from the corresponding step.

Current migrated status:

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

Steps13 through 15 have now been created and audited at the folder-structure
level. Do not copy full local scratch folders into the public repo; continue to
copy only selected scripts, compact summaries, manifests, and figure-support
files with explicit upload rationale.

Fresh-copy reproducibility check on 2026-08-30:

- The GenePT-released `NCBI_summary_of_genes.json` is now included at
  `data/external_reference_inputs/NCBI_summary_of_genes.json`.
- A clean temp copy of `gitrepo260830/` can rerun Step00 and reproduce the
  committed Step00 symbol list, metadata, and checksums byte-for-byte.
- A clean temp copy of `gitrepo260830/` can rerun Step01 from the compressed
  frozen comparison input in `data/frozen_inputs/` and materialize the large
  Step01 TSVs, metadata, cleaning report, and checksums locally.
- The local `gitrepo260830/results/step01_ncbi_summary_texts/` folder is allowed
  to contain those generated TSVs after rerun; `.gitignore` keeps them out of
  the GitHub upload.
- Therefore Steps00-01 are repo-contained and deterministic, except that the
  optional reference-redownload scripts are intentionally live-date dependent
  and not part of the guaranteed reproduction path.
- Step06 was regenerated inside `gitrepo260830/` from the tracked canonical
  Step05 selected basis and the generated Step01 TSV. Its canonical simple
  TSV/GMT and modeled background are byte-identical to the historical selected
  Step06 files; richer audit tables were regenerated with repo-relative
  metadata and tiny last-decimal float-string differences.
- Step07 was migrated in paper order from the current cleaned gene-class
  rerun. The older July Biowulf gene-class result is excluded because it used a
  nonfinal selected basis; only its identical GENCODE v50 label table survives
  as a tracked Step07 input after revalidation against seed021.
- Step08 was migrated in paper order from the old local annotation-enrichment
  execution folder. It now has Step08 paths, repo-relative metadata, tracked
  GO/Reactome/RNAcentral GMT snapshots, tracked tabular outputs, and a checksum
  manifest. Stale resolved/unresolved split tables copied from the old result
  folder were excluded because the current public scripts do not generate them.
- Step09 was migrated as a shared expression-projection step instead of a copy
  of downstream task scripts. It tracks code plus compact matched-gene,
  component-core-overlap, projection-summary, and external-artifact manifests.
  The cardiomyocyte H5AD, prepared HLCA CSR input, and regenerated Z NPZ files
  are kept local and ignored by Git.
- Step10 was migrated as the final cardiomyocyte outlier branch from the
  seed021 Step09 Z matrix. It drops C25, computes 49D Ledoit-Wolf Mahalanobis
  outliers, tests label enrichment, and fits the unweighted SAGA elastic-net
  outlier-vs-rest summary. The full all-cell ranked ledger and figures are
  regenerated locally and ignored by Git.
- Step11 was migrated as the Banovich/Kropski HLCA reference-matrix and graph
  precompute handoff. It consumes the Step09 core-filtered HLCA NPZ, validates
  the `121894 x 49` standardized `X_leiden` matrix, and defines the exact KNN
  and Leiden edge-cache outputs needed by Step12. The graph caches are local or
  Biowulf-generated and ignored by Git.
- Step12 was migrated as the final Banovich/Kropski HLCA Leiden consensus
  branch. It uses the Step11 graph caches, sweeps 120,000 Leiden partitions,
  carries forward compact seed-outcome and exact pairwise-ARI summaries, and
  records the final `nn40/r0.275/exact6` consensus with medoid seed `493`. Raw
  partitions, pairwise chunks, per-cell confidence, final row-level labels, and
  figures are local or Biowulf-generated and ignored by Git.
- Step13 was migrated as the final Banovich/Kropski HLCA multinomial
  elastic-net interpretation step. It uses the Step09 core-filtered 49D Z
  matrix and Step12 0.95 final consensus labels, excludes `uncertain`, fits
  C1-C6/L1-L6 models, and tracks compact CV, held-out-test, coefficient, and
  interpretation tables. Per-cell held-out predictions and figures are ignored.
- Step14 was migrated as the final full-HLCA `ann_level_2 == Unknown` transfer
  step. It extracts 53,331 unknown cells from the full HLCA object, projects
  them into the Step09/Step12 semantic reference, compares with a 30D scANVI
  `ann_level_2` transfer, and tracks compact summaries/counts. Full H5AD
  inputs, query/reference caches, per-cell assignment tables, joined ledgers,
  and figures are ignored.
- Step15 was created as the manuscript-facing figure assembly step. It now
  owns copied plotting scripts for the final manuscript figures and support
  files such as short component labels, HLCA ann_level_2 colors, HLCA count
  tables, workflow source/PDF, and the 2.8 MB joined UMAP/Leiden/spectral table
  needed for the HLCA four-panel figure. Rendered figures are ignored.

## Table Of Contents For The Final Pipeline Document

This table of contents is intentionally more granular than a public README. The
point is to make every computational and plotting handoff auditable before we
decide what to upload.

1. Repository boundary and files that should not be uploaded
2. Step00: Define the starting gene universe, `n=33703`
3. Step00a: Locate the GenePT-released `NCBI_summary_of_genes.json`
4. Step00b: Count and freeze the 33,703 starting symbols
5. Step00c: Distinguish NCBI-only summaries from NCBI+UniProt summaries
6. Step00d: Record that the original GenePT JSON is redistributed in
   `data/external_reference_inputs/`
7. Step01: Download/audit current NCBI Gene summary texts and build the frozen
   cleaned 21,788-row input TSV
8. Step01a: Map the 33,703 symbols to current NCBI Entrez Gene IDs
9. Step01b: Fetch current NCBI Gene pages in chunks on Biowulf
10. Step01c: Parse the visible `Summary` section from changed NCBI HTML
11. Step01d: Reject symbol-only, metadata-only, and interface-contaminated text
12. Step01e: Merge chunks and compare 2026 summaries against GenePT summaries
13. Step01f: Run repair/rescue passes for failed or contaminated rows
14. Step01g: Audit but exclude ambiguous alias-rescue cases
15. Step01h: Remove `Gene Symbol <symbol>` prefixes and provider/page
    boilerplate
16. Step01i: Build the final summary-only input table, `n=21788`
17. Step01j: Identify and repair exactly 43 NCBI Datasets
    download-contaminated rows
18. Step01k: Export final frozen text TSV, split-group audits, cleaning report,
    metadata, and checksums
19. Step02: Embed the frozen cleaned 21,788-row text TSV with PubMedBERT
20. Step02a: Verify Step01 final TSV row count and zero remaining contamination
21. Step02b: Run PubMedBERT smoke test
22. Step02c: Embed the 21,788 summaries in 20 chunks
23. Step02d: Merge chunks by saved source-row index
24. Step02e: Validate row count, token lengths, and M shape `21788 x 768`
25. Step03: Select semantic dimension by Horn parallel analysis
26. Step03a: Center cleaned PubMedBERT M across genes
27. Step03b: Compute the real PCA/SVD spectrum
28. Step03c: Generate 200 coordinate-wise permuted null spectra in chunks
29. Step03d: Merge null spectra and apply the 95th-percentile crossing rule
30. Step03e: Record `k=50`, `d80=43`, `d90=99`, and variance explained
31. Step04: RossPCA sweep and model-selection figure
32. Step04a: Fit all RossPCA sweep models at fixed `k=50`
33. Step04b: For every fit, compute one-pass PR, fixed-point PR core size,
    retained core energy, convergence, W orthogonality, and collected sweep
    summaries
34. Step04c: Plot the model-selection figure from median fixed-point PR core
    size versus median retained core energy
35. Step04d: Record Step04 output files and validation checks
36. Step05: Select and export the canonical P basis
37. Step05a: Apply the `auto_upper_left` selection rule to random-initialized
    RossPCA fits
38. Step05b: Copy the selected `pubmedbert_ross_p.npz` into the stable canonical
    P path
39. Step05c: Export selection metadata and the upper-left-distance audit table
40. Step06: Compute final fixed-point PR component core genes
41. Step06a: Recompute component cores from the selected P only
42. Step06b: Export simple TSV/GMT, long audit table, component summary, and
    modeled background
43. Step07: Rerun GENCODE v50 gene-class prediction for M versus P
44. Step07a: Load GENCODE v50/Ensembl 116 exact-symbol labels
45. Step07b: Filter classes with fewer than 20 genes
46. Step07c: Build matched repeated stratified CV folds
47. Step07d: Train LR, RF, and XGB on M and P
48. Step07e: Collect fold-level, repeat-pooled, paired M-vs-P, and per-class
    metrics
49. Step07f: Plot gene-type confusion matrices
50. Step08: Annotate component cores with GO, Reactome, and RNAcentral
51. Step08a: Load external GMT libraries and map symbols to the modeled
    21,788-gene background
52. Step08b: Run hypergeometric enrichment with fixed filters
53. Step08c: Collapse redundant significant terms into display themes
54. Step08d: Export component theme tables, gene-theme ledger, and unresolved
    diagnostics
55. Step08e: Plot component-card figure from resolved Step08 output
56. Step09: Project single-cell expression matrices into semantic Z space
57. Step09a: Match expression genes to selected P by exact gene symbol
58. Step09b: Multiply `Z = X_matched P_matched`
59. Step09c: Center/scale Z within each cell dataset
60. Step09d: Drop C25 when dataset-level core-gene overlap is zero
61. Step10: Cardiomyocyte seed021 Mahalanobis outlier analysis
62. Step10a: Build cardiomyocyte Z from the selected seed021 P
63. Step10b: Drop C25 and compute global Ledoit-Wolf Mahalanobis distances
64. Step10c: Call the top 1 percent global outliers
65. Step10d: Test disease, subcluster, and sample-label enrichment
66. Step10e: Fit outlier-vs-rest elastic-net logistic regression
67. Step10f: Plot the cardiomyocyte outlier and component-weight figure
68. Step10g: Confirm historical seed077 artifacts are not used in final outputs
69. Step11: Build Banovich/Kropski HLCA newP core-filtered reference Z
70. Step11a: Project the Banovich/Kropski subset into selected P
71. Step11b: Audit component core-gene overlap and drop C25
72. Step11c: Build the `121894 x 49` `X_leiden` matrix
73. Step11d: Precompute KNN caches and Leiden graph edge files
74. Step12: Run Banovich/Kropski Leiden sweep and consensus clustering
75. Step12a: Sweep neighbor counts, resolutions, and 1,000 random seeds
76. Step12b: Collect partition catalogs and cluster-count summaries
77. Step12c: Select `nn40`, `resolution=0.275`, exact `k=6`
78. Step12d: Compute exact pairwise ARI for 983 exact-six partitions
79. Step12e: Choose medoid seed 493 and align labels to the medoid
80. Step12f: Compute per-cell consensus confidence and final labels at 0.90/0.95
81. Step12g: Plot UMAP/heatmap/spectral-comparison figures
82. Step13: Fit HLCA multinomial elastic-net models for cluster interpretation
83. Step13a: Use high-confidence consensus cells and standardized 49-axis Z
84. Step13b: Run CV over C and `l1_ratio`
85. Step13c: Select sparse model within balanced-accuracy tolerance
86. Step13d: Compute nearest-competitor coefficient-support summaries
87. Step13e: Plot the ann_level_2 heatmap and Enet support panel
88. Step14: Transfer HLCA `ann_level_2 == Unknown` cells
89. Step14a: Extract/query-cache the 53,331 Unknown cells
90. Step14b: Project Unknown cells into the reference-standardized 49-axis newP
    space
91. Step14c: Transfer labels by 50-NN semantic-space voting
92. Step14d: Transfer comparator labels in scANVI expression space
93. Step14e: Compare confident semantic-only, expression-only, both, and neither
    categories
94. Step14f: Plot composition, uncertainty density, UMAP, and combined transfer
    figures
95. Step15: Assemble manuscript result subsections and figure outputs
96. Step15a: Map each result subsection to its exact tables and figures
97. Step15b: Verify manuscript, supplement, tables, and captions use one basis
    version
98. Figure recipe index: exact script/input/output mapping for every final
    figure
99. Open decisions before GitHub upload

## Resolved Version Decisions For Upload

| Issue | Evidence | Why it matters | Final decision |
|---|---|---|---|
| Selected basis seed | `redopipeline/results/05_selected_basis/selected_basis_metadata.json` says `k50_ls1_seed021_random_normalized`; older manuscript-facing material still contains `seed077` language. | All downstream P, Z, component cores, cardiomyocyte, and HLCA results depend on this. | Use `seed021`. Exclude `seed077` from the current paper/repo except, if needed, as archived history outside the clean release. |
| Selected lambda wording | Current redo selects `lambda_score=1.0`, `lambda_ortho=0.1`, `seed=21`; older notes mention `lambda_score=0.5`. | Methods and figure captions must match the selected basis. | Use `lambda_score=1.0`, `seed=21`, selected after the 43 contaminated text strings were removed/repaired. |
| Step07/Step08 order | Local redo folders are `step07_annotation_enrichment/` and `step08_gene_class_prediction/`, but the paper order is gene-class first, annotation enrichment second. | A public repo should match the paper order; otherwise readers will misread the workflow. | Make new final repo folders in paper order: `step07_gene_class_prediction/`, then `step08_annotation_enrichment/`; copy/migrate only the selected current code into those folders. |
| Gene-class label set | Older Part 1 notes describe GenePT-style top-15 labels and different gene counts; current benchmark uses GENCODE v50/Ensembl 116, min class count 20, `21,674` genes across 13 classes after filtering. | Mixing label sources would make the benchmark non-reproducible and scientifically ambiguous. | Use the current GENCODE v50/Ensembl 116 benchmark. |
| NCBI live regeneration | NCBI Gene pages are not frozen. | A re-run from the website after 2026 may not reproduce the same summary text. | Upload the compressed frozen 33,703-row comparison input and regenerate the large Step01 result TSVs locally. Include redownload scripts only as provenance/reference utilities, not as the guaranteed reproduction path. |
| BioBasis50 | BioBasis50 was an early brainstorm item and is not represented by a rigorous current redo step. | Keeping it would force weak or undocumented rationale into the final repository. | Remove it from the active manuscript/repo narrative. Do not consider BioBasis50 again for this release. |
| Cell analysis branches | Some final cell task folders lack READMEs and must be reconstructed from scripts plus result metadata. | Missing READMEs increase the chance of uploading undocumented implicit assumptions. | Decide final figure scripts and public locations step-by-step when each figure is audited. |

## Step00: Starting Gene Universe

Goal: decide which genes the text pipeline begins from.

Verified current understanding:

- Starting symbol universe: `33,703` human gene symbols from the GenePT-released
  file `genePT_zenodo/GenePT_embedding_v2/NCBI_summary_of_genes.json`.
- This file was used to define the initial symbol universe and compare GenePT's
  historical collected summaries against a 2026 current-NCBI collection.
- The current PubMedBERT M was not computed from GenePT's released ADA embedding
  pickle.
- The NCBI+UniProt JSON was not the input for the current PubMedBERT branch.

Evidence paths:

- `genePT_zenodo/GenePT_embedding_v2/NCBI_summary_of_genes.json`
- `genePT_zenodo/GenePT_embedding_v2/NCBI_UniProt_summary_of_genes.json`
- `genespar_project/docs/part1_pipeline.md`

Migrated public-repo paths:

```text
gitrepo260830/pipeline/step00_gene_universe/
gitrepo260830/pipeline/step00_gene_universe/scripts/build_gene_universe.py
gitrepo260830/results/step00_gene_universe/
```

Step00 migrated outputs:

```text
gitrepo260830/results/step00_gene_universe/gene_universe_n33703_symbols.txt
gitrepo260830/results/step00_gene_universe/gene_universe_n33703_symbols.tsv
gitrepo260830/results/step00_gene_universe/step00_gene_universe_metadata.json
gitrepo260830/results/step00_gene_universe/step00_checksums.sha256
```

Current Step00 run summary:

```text
n_gene_symbols = 33703
n_symbols_with_summary_beyond_gene_symbol = 20593
n_symbol_only_or_empty_text = 13110
n_empty_values = 0
input_json_sha256 = 3db721b7cfbc35795428c6a7ab4e8a9c59fb5f5ccb8c64af50dd3c97c2d4de2e
gene_universe_n33703_symbols.txt_sha256 = 2ef632c48693ea4f81379c14cb937fff5c951857cf34bfa428cbf0998058794a
gene_universe_n33703_symbols.tsv_sha256 = 0ec917622a088b869ad9edb847b30fdc2d7001d42ab045311cad83bacb4f34fb
```
- `overleaf_genespar_manuscript/supp_gene_summary_pubmedbert_methods.tex`
- `project_summary_for_codex_overleaf.tex`

Questions for us when we review Step00:

- Should the GitHub repository include the original GenePT JSON, or should it
  instruct users to obtain it from GenePT/Zenodo?
- If the file is redistributed, do we need explicit license/provenance language?
- Should all scripts refer to this as the "starting symbol universe" rather than
  the "modeled gene universe" to avoid confusing it with `n=21788`?

## Step01: NCBI Summary Download, Repair Passes, And Final Input TSV

Goal: create the text table that is safe to feed into PubMedBERT.

Verified current understanding:

- Each of the `33,703` starting symbols was mapped to an NCBI Entrez Gene ID.
- Mapping used `mygene.querymany` with:
  - `scopes="symbol"`
  - `species="human"`
  - requested fields `symbol,name,taxid,entrezgene`
- If multiple hits were returned, the preferred hit was an exact
  case-insensitive symbol match; otherwise the first hit with an Entrez ID was
  used.
- For each mapped Entrez ID, the pipeline requested:
  - `https://www.ncbi.nlm.nih.gov/gene/<EntrezID>`
- The parser originally looked for a historical `div.rprt-section.gene-summary`
  block, but the main usable route parsed visible page text because current NCBI
  HTML layout had changed.
- The visible-text parser searched for a line exactly equal to `Summary`, then
  rejected metadata-only cases where the following line was a field label such
  as `Official Symbol`, `Official Full Name`, `Gene type`, or `Organism`.
- Summary text was read until the next major NCBI section label, including
  section stops such as `Expression`, `Orthologs`, `Genomic context`,
  `Genomic regions, transcripts, and products`, `Bibliography`, `GeneRIFs:
  Gene References Into Functions`, `Phenotypes`, `Variation`,
  `Pathways from PubChem`, and `Interactions`.
- Candidate summaries were whitespace-normalized.
- Candidate summaries were rejected if too short or if they looked like NCBI
  interface/metadata text instead of biological summary text.
- Intermediate scrape outputs sometimes stored text as `Gene Symbol <symbol>
  <summary>`. That prefix was removed before embedding.
- Recovery strategy:
  - first large rescrape attempts;
  - fixed parser after an unusable parser run;
  - repair pass for empty, symbol-only, or interface-contaminated rows;
  - conservative rescue pass for genes where GenePT had a summary but the 2026
    scrape remained empty;
  - alias-rescue branch was explored but not used in the final matrix.
- Final branch is conservative: ambiguous alias-rescue cases are excluded rather
  than filled from changed symbols or old GenePT text.

Important split groups after cleaning:

| Group | Count | Meaning |
|---|---:|---|
| `n15029_both-summary-identical-texts` | 15,029 | GenePT and 2026 summaries both non-empty and identical |
| `n01397_genePT-empty-new2026-summary` | 1,397 | GenePT empty, 2026 current NCBI summary non-empty |
| `n05362_both-summary-different-texts` | 5,362 | Both non-empty but text changed; current 2026 text used |
| `n00202_genePT-summary-new2026-empty` | 202 | GenePT had text, conservative 2026 branch did not rescue usable text |
| `n11713_both-empty-symbol-only` | 11,713 | Both sources empty or symbol-only |

Final retained PubMedBERT input generated in the clean repository after running
Step01:

```text
gitrepo260830/results/step01_ncbi_summary_texts/
  n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv
```

Final retained count:

```text
15,029 + 1,397 + 5,362 = 21,788 genes
```

Important columns:

- `gene_name`
- `embedding_text_summary_only`
- `embedding_text_gene_symbol_plus_summary`
- `source_group`

Actual embedded column:

```text
embedding_text_summary_only
```

Notable text-cleaning choices:

- Do not prepend gene symbols to the embedded text.
- Keep citation parentheticals inside biological summary text.
- Remove provider/date boilerplate such as RefSeq date tags.
- Remove trailing NCBI page/table boilerplate when detected.
- Do not use GenePT fallback summaries in the final current-summary branch.
- Repair exactly `43` rows containing NCBI Datasets download-package
  contamination by keeping only the current GeneSPAR/NCBI title text before the
  `[ Homo sapiens (human) ] Gene ID:` marker.

Migrated public-repo paths:

```text
gitrepo260830/pipeline/step01_ncbi_summary_texts/
gitrepo260830/pipeline/step01_ncbi_summary_texts/scripts/build_step01_summary_texts.py
gitrepo260830/pipeline/step01_ncbi_summary_texts/reference_redownload/README.md
gitrepo260830/pipeline/step01_ncbi_summary_texts/reference_redownload/scripts/
gitrepo260830/results/step01_ncbi_summary_texts/
```

Step01 migrated outputs:

```text
gitrepo260830/results/step01_ncbi_summary_texts/
  gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv
  n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv
  external_download_43genes_cleaning_report.tsv
  step01_ncbi_summary_texts_metadata.json
  step01_checksums.sha256
  split_groups_cleaned_for_embedding/
```

Upload policy for Step01:

- It is fine for the materialized TSV files above to exist locally after rerun.
- Do not track/upload those materialized TSV files.
- Upload the compressed exact reproduction input:

```text
gitrepo260830/data/frozen_inputs/
  gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv.gz
```

- Running `pipeline/step01_ncbi_summary_texts/scripts/build_step01_summary_texts.py`
  recreates the materialized TSV outputs locally, so a reader's post-run folder
  should match our local post-run folder.

Current Step01 run summary:

```text
n_total_comparison_rows = 33703
n_final_summary_rows = 21788
n_changed_external_download_rows = 43
final_summary_tsv_sha256 = 65fc3b5b4a7158835d6a75c15f2f1b841668148393e90b06574cfc48034c854a
comparison_tsv_sha256 = 34464978c6acd31d4207890e1087f8651f92571227782c8e163da9a6d02e17b7
remaining_external_download_pattern_counts = 0 for all tracked patterns
```

Legacy evidence paths:

- `genespar_project/data/gene_summaries/gene_summary_comparison_genePT_vs_geneSPAR_2026_raw.tsv`
- `genespar_project/data/gene_summaries/gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv`
- `genespar_project/data/gene_summaries/split_groups_cleaned_for_embedding/`
- `genespar_project/data/gene_summaries/embedding_inputs/n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept.tsv`
- `redopipeline/results/00_clean_input/n21788_geneSPAR-2026-current-summary-only_external-download-cleaned.tsv`
- `GeneSPARbiowulf/biowulf20260707_task001` through `GeneSPARbiowulf/biowulf20260707_task006`
- `GeneSPARbiowulf/biowulf20260707_task007`

Step01 validation notes:

- `pytest` is not installed in the local system Python used during this rebuild.
- Direct execution of `tests/test_step01_ncbi_summary_texts.py` passed.
- Optional reference-redownload scripts were syntax-checked but not executed,
  because execution would query live services and produce a new-date scrape.
- The clean repo final TSV is byte-identical to
  `redopipeline/results/00_clean_input/n21788_geneSPAR-2026-current-summary-only_external-download-cleaned.tsv`.
- The similarly named `genespar_project/...external-download-cleaned.tsv` has
  the same parsed row content but CRLF line endings, so its checksum differs.
  Use the `redopipeline` LF version as authoritative for the final embedding
  branch.

## Step02: PubMedBERT Embedding Of Frozen Cleaned Summary Texts

Goal: embed all rows from the final Step01 TSV with PubMedBERT.

Current reproducible step folder:

```text
redopipeline/step01_clean_pubmedbert_m/
```

The naming is slightly confusing: this is "Step01" inside `redopipeline`, but
it corresponds to Step02 in this broader end-to-end document because this
document reserves Step00 and Step01 for gene universe and NCBI collection.

Input:

```text
gitrepo260830/results/step01_ncbi_summary_texts/
  n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv
```

Legacy local input used for the actual seed021 M/P branch:

```text
redopipeline/results/00_clean_input/
  n21788_geneSPAR-2026-current-summary-only_external-download-cleaned.tsv
```

PubMedBERT model:

```text
microsoft/BiomedNLP-PubMedBERT-base-uncased-abstract-fulltext
```

Recovered HuggingFace revision:

```text
e1354b7a3a09615f6aba48dfad4b7a613eef7062
```

Biowulf cache audit on 2026-08-30 showed `refs/main` pointing to that revision
and only one cached snapshot under
`/data/duanx3/hf_cache/transformers/models--microsoft--BiomedNLP-PubMedBERT-base-uncased-abstract-fulltext/`.
The cached files were dated 2026-07-05, before the historical Step02 embedding
run on 2026-08-21.

Embedding details:

- `max_length=512`
- batch size `32`
- `20` chunks
- pooling: attention-mask mean of final hidden states
- stored dtype: `float32`
- no CLS pooling
- no L2 normalization, whitening, or dimensionality reduction at embedding time

Migrated public-repo paths:

```text
gitrepo260830/pipeline/step02_pubmedbert_embedding/
gitrepo260830/results/step02_pubmedbert_embedding/
```

Step02 local/GitHub policy:

- The local result mirror may contain the merged M NPZ, chunk NPZ files,
  chunk-row TSVs, runinfo JSONs, and generated summary files.
- Git should ignore those generated files.
- The uploaded repo should track scripts, Biowulf wrappers, README files, and
  `results/step02_pubmedbert_embedding/expected_outputs.json`.
- The recovered HuggingFace revision is now pinned in the migrated Step02 env
  and expected-output manifest.
- Historical Biowulf package versions from the audit: Python 3.9,
  `transformers==4.57.6`, `huggingface_hub==0.36.2`, `torch==2.8.0`,
  `numpy==2.0.2`.

Historical Biowulf command from `redopipeline/`:

```bash
source config.sh
bash step01_clean_pubmedbert_m/submit_pubmedbert_m_pipeline.sh
```

Historical jobs submitted:

```text
jobs/clean_input.sbatch
jobs/embed_pubmedbert_array.sbatch
jobs/merge_pubmedbert_m.sbatch
```

Migrated public Step02 Biowulf command from `gitrepo260830/`:

```bash
source pipeline/step02_pubmedbert_embedding/step02_env.sh
bash pipeline/step02_pubmedbert_embedding/submit_pubmedbert_embedding.sh
```

Migrated public Step02 jobs:

```text
jobs/check_input.sbatch
jobs/embed_pubmedbert_array.sbatch
jobs/merge_pubmedbert_m.sbatch
```

Main outputs:

```text
redopipeline/results/00_clean_input/
  n21788_geneSPAR-2026-current-summary-only_external-download-cleaned.tsv
  external_download_43genes_cleaning_report.tsv
  external_download_cleaning_metadata.json

redopipeline/results/01_pubmedbert_m/
  genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz
  summary/pubmedbert_clean_n21788_summary_only_embedding_summary.tsv
```

Validation:

```bash
$PYTHON_BIN step01_clean_pubmedbert_m/scripts/check_inputs.py
$PYTHON_BIN step01_clean_pubmedbert_m/scripts/check_m_output.py
```

Expected validation facts:

- `21,788` rows
- exactly `43` changed summary rows
- zero remaining external-download boilerplate
- M shape `21788 x 768`

## Step03: Horn Parallel Analysis On Cleaned PubMedBERT M

Current reproducible step folder:

```text
redopipeline/step02_horn/
```

Migrated public-repo paths:

```text
gitrepo260830/pipeline/step03_horn_parallel_analysis/
gitrepo260830/results/step03_horn_parallel_analysis/
```

Method:

- Center M across genes.
- Compute the real SVD/eigenvalue spectrum.
- For each null replicate, independently permute each embedding dimension across
  genes.
- Use `HORN_N_PERM=200`.
- Use `HORN_N_CHUNKS=20`.
- Use `HORN_SEED=2023`.
- Use the 95th percentile null threshold.
- Select k by the first crossing rule.

Exact crossing rule retained from the historical code:

```python
below = np.where(real <= null_pct)[0]
k = int(below[0]) if below.size else int(real.size)
```

This means `k=50` retains zero-based component indices `0..49`.

Command from `redopipeline/`:

```bash
source config.sh
bash step02_horn/submit_horn_pipeline.sh
```

Migrated public Step03 Biowulf command from `gitrepo260830/`:

```bash
source pipeline/step03_horn_parallel_analysis/step03_env.sh
bash pipeline/step03_horn_parallel_analysis/submit_horn_parallel_analysis.sh
```

Main output:

```text
redopipeline/results/02_horn/summary/pubmedbert_clean_n21788_horn_result.tsv
```

Migrated public outputs:

```text
gitrepo260830/results/step03_horn_parallel_analysis/summary/
  pubmedbert_clean_n21788_horn_result.json
  pubmedbert_clean_n21788_horn_result.tsv
  pubmedbert_clean_n21788_horn_result.npz

gitrepo260830/results/step03_horn_parallel_analysis/chunks/
  pubmedbert_clean_n21788_horn_chunk000of020.npz
  ...
  pubmedbert_clean_n21788_horn_chunk019of020.npz
```

Step03 local/GitHub policy:

- Track the small JSON and TSV Horn decision summary.
- Track `results/step03_horn_parallel_analysis/expected_outputs.json`.
- Do not track/upload the Horn chunk NPZ files or collected summary NPZ.
- The local result mirror may contain those ignored files after rerun.
- The regenerated public summary records the repo-relative Step02 M path rather
  than an old absolute scratch or Biowulf path.

Verified result:

```text
k = 50
d80 = 43
d90 = 99
variance_explained_by_horn_k = 0.8224591612376176
tracked_summary_json_sha256 = b7b36367bfcc972112d9829b2f486310890442acd11a59d70dab340807398c7f
tracked_summary_tsv_sha256 = 7d7771fd60b99621a9029063340de5b2d42123749a97504a24938b29bbc4c0cd
```

Do not reuse the older uncleaned PubMedBERT Horn result (`k=30`) for the current
pipeline.

## Step04: RossPCA Sweep And Model-Selection Figure

Current reproducible step folder:

```text
redopipeline/step04_rosspca_sweep/
```

Migrated public-repo paths:

```text
gitrepo260830/pipeline/step04_rosspca_sweep/
gitrepo260830/results/step04_rosspca_sweep/
```

Biowulf audit status:

- Audit run: `Sun Aug 30 22:10:59 EDT 2026` on `cn0047`.
- Biowulf root checked: `/data/duanx3/GeneSPAR`.
- The audit found exactly one Step04/RossPCA manifest:
  `/data/duanx3/GeneSPAR/redopipeline/results/04_rosspca_sweep/manifest/rosspca_run_manifest.tsv`.
- That manifest had SHA256
  `3d9ec4232abecc7a02a17d2782d043622cfb2a98bacf53f6470de932fac2e98f`,
  `404` rows excluding the header, and mtime
  `2026-08-21 22:43:39 -0400`.
- The audit found exactly one Step04 code folder:
  `/data/duanx3/GeneSPAR/redopipeline/step04_rosspca_sweep/`.
- The audited result folder reported `404` RossPCA metrics, `0` missing runs,
  and `1` ordinary PCA baseline.
- The seed021 row in the audited Biowulf selection table matched the current
  repository summary:
  `k50_ls1_seed021_random_normalized`, `lambda_score=1.0`,
  `lambda_ortho=0.1`, `seed=21`, `median_core_size=18.0`,
  `median_energy_retained=0.05057649003181808`,
  `one_time_pr_count_median=2369.0`, and
  `w_gram_fro_error_per_component=0.02398477338647836`.
- The audit did not find a `selected_basis_metadata.json` on Biowulf. That is
  a Step05 provenance item, not evidence for a competing Step04 sweep.

Inputs:

- cleaned PubMedBERT M from Step02
- Horn-selected `k=50` from Step03

This step is not one action. It has at least four separate substeps that should
remain separate in the final repository documentation: fit models, compute
per-fit concentration metrics, collect model-selection tables, and plot the
selection figure.

### Step04a: Fit All RossPCA Sweep Models

Goal: create the candidate sparse semantic bases after fixing `k=50`.

Script:

```text
redopipeline/step04_rosspca_sweep/scripts/fit_clean_pubmedbert_ross.py
```

Submit wrapper:

```text
redopipeline/step04_rosspca_sweep/submit_rosspca_sweep.sh
```

Job files:

```text
redopipeline/step04_rosspca_sweep/jobs/pca_baseline.sbatch
redopipeline/step04_rosspca_sweep/jobs/ross_fit_array.sbatch
redopipeline/step04_rosspca_sweep/jobs/collect_ross_sweep.sbatch
```

Default candidate set:

- random-normalized RossPCA initialization:
  - `lambda_score in {0.01, 0.1, 0.5, 1}`
  - seeds `1..100`
  - `400` fits
- PCA-initialized RossPCA:
  - same four `lambda_score` values
  - seed `2023`
  - `4` fits
- ordinary dense PCA baseline:
  - one deterministic reference run
- `lambda_ortho=0.1`
- `TOTAL_STEPS=5000`
- `SUBSAMPLE_FRACTION=0.05` for robust reconstruction scaling
- CPU/JAX run on Biowulf

Command from `redopipeline/`:

```bash
source config.sh
bash step04_rosspca_sweep/submit_rosspca_sweep.sh
```

Migrated public Step04 Biowulf command from `gitrepo260830/`:

```bash
source pipeline/step04_rosspca_sweep/step04_env.sh
bash pipeline/step04_rosspca_sweep/submit_rosspca_sweep.sh
```

Per-fit output directory pattern:

```text
redopipeline/results/04_rosspca_sweep/fits/
  k50_ls<lambda>_seed<seed>_<init>/
```

Each RossPCA fit directory should contain:

```text
pubmedbert_ross_p.npz
metadata.json
time_v.txt
```

The `pubmedbert_ross_p.npz` stores:

```text
genes, P, Z, W, mean
```

Implementation detail:

- `P` and `Z` are both saved as the learned gene-by-component score matrix from
  RossPCA.
- `W` is the learned component-by-embedding-dimension projection matrix.
- The input matrix M is loaded from the cleaned PubMedBERT `.npz`; the code
  prefers key `embeddings` and falls back to `raw_embeddings`.

### Step04b: Compute PR/Core/Energy Metrics And Collect Sweep Tables

Goal: summarize each candidate basis without using downstream expression,
disease, cell type, or HLCA labels.

Script:

```text
redopipeline/step04_rosspca_sweep/scripts/summarize_fit_metrics.py
```

This is the step you were referring to. It computes the median core size and
median retained energy, but the exact definitions matter:

- One-pass PR for component `j`:
  - use all genes in component `j`;
  - compute `sum(P_gj^2)^2 / sum(P_gj^4)`;
  - round and clip to get `one_time_pr_count`.
- Fixed-point PR core size:
  - square scores;
  - sort genes descending by squared component score;
  - initialize `k` from rounded full-column PR;
  - compute PR again only on the top-`k` prefix;
  - replace `k` by rounded prefix PR;
  - repeat until `k` stops changing or `max_iter=1000`.
- Retained core energy:
  - after the fixed-point `k` is found, compute
    `sum(top-k squared scores) / sum(all squared scores)`.
- Run-level median core size:
  - median of the 50 component fixed-point PR counts.
- Run-level median retained energy:
  - median of the 50 component retained-energy fractions.
- Orthogonality diagnostic:
  - normalize rows of `W`;
  - compute the Gram matrix;
  - report Frobenius error, including
    `w_gram_fro_error_per_component`.

Per-fit metric outputs:

```text
lambda_sweep_metrics.json
lambda_sweep_metrics.tsv
component_summary.tsv
```

Important per-fit fields:

```text
one_time_pr_count_median
iter_pr_count_median
iter_energy_retained_median
iter_steps_median
n_iter_converged
w_gram_fro_error_per_component
```

Important component-level fields:

```text
component
one_time_pr
one_time_pr_count
dense_pr
iter_pr_count
iter_energy_retained
iter_steps
iter_converged
```

The x-axis of the model-selection figure is not one-pass PR. It is
`iter_pr_count_median`, renamed to `median_core_size` in the collected
selection table.

The y-axis is not total explained variance. It is
`iter_energy_retained_median`, renamed to `median_energy_retained` in the
collected selection table.

Collection script:

```text
redopipeline/step04_rosspca_sweep/scripts/collect_ross_sweep.py
```

The collector:

- reads `manifest/rosspca_run_manifest.tsv`;
- checks each run's expected `lambda_sweep_metrics.json`;
- joins runtime information from `time_v.txt`;
- writes all per-fit metrics to `rosspca_sweep_metrics.tsv`;
- writes all component-level metrics to `rosspca_sweep_component_metrics.tsv`;
- groups runs by `(k, lambda_score, init)` and writes quartile/mean/median
  summaries to `rosspca_sweep_group_summary.tsv`;
- adds the ordinary PCA baseline to `pca_baseline_metrics.tsv`;
- writes the plot-ready model-selection table
  `combined_model_selection_points.tsv`.

### Step04c: Plot The Model-Selection Figure

Goal: plot the sweep as median fixed-point PR core size versus median retained
core energy, then mark the selected candidate.

Plot script:

```text
overleaf_genespar_manuscript/scripts/plot_k50_lambda_sweep.js
```

Migrated public plot script:

```text
gitrepo260830/pipeline/step04_rosspca_sweep/scripts/plot_k50_lambda_sweep.js
```

Actual plot input used by that script:

```text
redopipeline/results/04_rosspca_sweep/summary/
  combined_model_selection_points.tsv
```

Plot outputs:

```text
overleaf_genespar_manuscript/figures/fig_k50_lambda_sweep_energy_size.png
redopipeline/results/04_rosspca_sweep/figures/fig_k50_lambda_sweep_energy_size.png
```

Migrated public plot output:

```text
gitrepo260830/results/step04_rosspca_sweep/figures/fig_k50_lambda_sweep_energy_size.png
```

Plot encoding:

- filters rows to `k=50`;
- circles = random-normalized RossPCA runs;
- squares = PCA-initialized RossPCA runs;
- diamond = ordinary dense PCA baseline;
- colors encode `lambda_score` values:
  - `0.01`
  - `0.1`
  - `0.5`
  - `1.0`
- x-axis = `median_core_size`;
- y-axis = `median_energy_retained`;
- fixed display window:
  - x-axis `[13.8, 34.2]`
  - y-axis `[0.014, 0.057]`
- default selected fit tag is `auto_upper_left`, meaning the closest
  random-initialized point to the upper-left corner after axis normalization.

This figure is the bridge between Step04 and Step05. Step04 makes and plots the
candidate-model metrics. Step05 uses the same model-selection table to export
the chosen basis.

### Step04d: Main Step04 Outputs

```text
redopipeline/results/04_rosspca_sweep/manifest/rosspca_run_manifest.tsv
redopipeline/results/04_rosspca_sweep/fits/k50_ls*_seed*_random_normalized/
redopipeline/results/04_rosspca_sweep/fits/k50_ls*_seed*_pca/
redopipeline/results/04_rosspca_sweep/pca_baseline/
redopipeline/results/04_rosspca_sweep/summary/combined_model_selection_points.tsv
redopipeline/results/04_rosspca_sweep/summary/rosspca_sweep_metrics.tsv
redopipeline/results/04_rosspca_sweep/summary/rosspca_sweep_group_summary.tsv
redopipeline/results/04_rosspca_sweep/summary/rosspca_sweep_component_metrics.tsv
redopipeline/results/04_rosspca_sweep/summary/pca_baseline_metrics.tsv
redopipeline/results/04_rosspca_sweep/figures/fig_k50_lambda_sweep_energy_size.png
```

Migrated public summary-level outputs:

```text
gitrepo260830/results/step04_rosspca_sweep/manifest/rosspca_run_manifest.tsv
gitrepo260830/results/step04_rosspca_sweep/summary/collect_metadata.json
gitrepo260830/results/step04_rosspca_sweep/summary/combined_model_selection_points.tsv
gitrepo260830/results/step04_rosspca_sweep/summary/rosspca_sweep_metrics.tsv
gitrepo260830/results/step04_rosspca_sweep/summary/rosspca_sweep_group_summary.tsv
gitrepo260830/results/step04_rosspca_sweep/summary/rosspca_sweep_component_metrics.tsv
gitrepo260830/results/step04_rosspca_sweep/summary/pca_baseline_metrics.tsv
gitrepo260830/results/step04_rosspca_sweep/figures/fig_k50_lambda_sweep_energy_size.png
gitrepo260830/results/step04_rosspca_sweep/expected_outputs.json
```

Step04 local/GitHub policy:

- Track the manifest, summary TSV/JSON files, model-selection figure, and
  expected-output manifest.
- Do not track/upload `results/step04_rosspca_sweep/fits/`,
  `results/step04_rosspca_sweep/pca_baseline/`, or any Step04 NPZ arrays.
- The historical full Step04 result folder is about `2.6G`, almost entirely in
  per-fit directories.
- The tracked Step04 summary bundle is about `4.5M`, including the
  component-level audit table and figure.
- Public Step04 summaries were regenerated from historical fit metrics using
  the migrated collector with `--source-outbase`, so tracked path fields are
  repo-relative rather than old `/data/...` or local absolute paths.
- The migrated plot script regenerates a PNG byte-identical to the current
  manuscript/redopipeline figure.

After Step04b/04c, each fit directory should contain:

```text
pubmedbert_ross_p.npz
metadata.json
lambda_sweep_metrics.json
lambda_sweep_metrics.tsv
component_summary.tsv
time_v.txt
```

Validation:

```bash
$PYTHON_BIN pipeline/step04_rosspca_sweep/scripts/check_ross_sweep.py
```

Expected default checker result:

- `404` RossPCA fit metrics
- one ordinary PCA baseline
- selected fit `k50_ls1_seed021_random_normalized`

## Step05: Export Selected Canonical P Basis

Current reproducible step folder:

```text
redopipeline/step05_selected_basis/
```

Migrated public-repo paths:

```text
gitrepo260830/pipeline/step05_selected_basis/
gitrepo260830/results/step05_selected_basis/
```

Current selected fit:

```text
k50_ls1_seed021_random_normalized
```

Selection rule:

- Only random-initialized RossPCA candidates were eligible.
- Candidate points were plotted by:
  - x = median fixed-point PR core size
  - y = median retained coefficient energy
- The selected fit was the point closest to the upper-left corner after
  normalizing by the displayed model-selection axes:
  - x-axis range `[13.8, 34.2]`
  - y-axis range `[0.014, 0.057]`

Verified selected row:

```text
lambda_score = 1.0
lambda_ortho = 0.1
seed = 21
median_core_size = 18.0
median_energy_retained = 0.05057649003181808
one_time_pr_count_median = 2369.0
w_gram_fro_error_per_component = 0.02398477338647836
n_genes = 21788
k = 50
embedding_dim = 768
```

Command from `redopipeline/`:

```bash
python step05_selected_basis/scripts/export_selected_basis.py
```

Migrated public command from `gitrepo260830/`:

```bash
python pipeline/step05_selected_basis/scripts/export_selected_basis.py
python pipeline/step05_selected_basis/scripts/check_selected_basis.py
```

For the current migration, the public exporter was run with:

```bash
python pipeline/step05_selected_basis/scripts/export_selected_basis.py \
  --source-outbase /Users/duanx3/Documents/GeneSPAR/redopipeline/results/04_rosspca_sweep
```

The `--source-outbase` argument is only a way to locate ignored Step04 fit
directories during migration or rerun. The exported public metadata records the
reproducible source as `results/step04_rosspca_sweep/fits/...`, not the old
local path.

Canonical output:

```text
redopipeline/results/05_selected_basis/
  genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz
```

Migrated public canonical output:

```text
gitrepo260830/results/step05_selected_basis/
  genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz
```

Arrays in the selected `.npz`:

```text
genes, P, Z, W, mean
```

Observed array shapes and dtypes:

```text
genes: (21788,), <U25
P: (21788, 50), float32
Z: (21788, 50), float32
W: (50, 768), float32
mean: (768,), float32
P equals Z byte-for-byte within the NPZ
```

Step05 local/GitHub policy:

- Track the canonical selected basis NPZ:
  `results/step05_selected_basis/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz`.
- Track compact selected-fit provenance files:
  `selected_basis_metadata.json`,
  `selected_basis_model_selection_row.tsv`,
  `selected_basis_upper_left_distance_audit.tsv`,
  `selected_component_summary.tsv`,
  `selected_lambda_sweep_metrics.json`,
  `selected_lambda_sweep_metrics.tsv`, and
  `selected_metadata.json`.
- Do not track the exact-tag duplicate NPZ:
  `results/step05_selected_basis/k50_ls1_seed021_random_normalized_pubmedbert_ross_p.npz`.
- Do not track `selected_time_v.txt`; it is local runtime metadata with
  machine-specific command text.
- The canonical NPZ and exact-tag NPZ have the same SHA256:
  `f10789ad34de7bd2e5543ab02f1601f0997bccbfb745ccaaa452b85b36e0d7e3`.

## Step06: Fixed-Point PR Component Core Genes

Local source folder used for migration:

```text
redopipeline/step06_component_core_genes/
```

Biowulf audit status:

- Audit run: `Sun Aug 30 22:56:40 EDT 2026` on `cn0047`.
- Biowulf root checked: `/data/duanx3/GeneSPAR`.
- No Step06 code folder matching `*/step06_component_core_genes` was found.
- No Step06 result folder matching `*/06_component_core_genes` was found.
- Therefore the historical Step06 files available during this repository build
  are local working-folder artifacts, not a Biowulf mirror under the audited
  root. This is not a reproducibility blocker because Step06 is deterministic
  from the selected Step05 basis and Step01 gene order, and it was regenerated
  inside `gitrepo260830/`.

Migrated public-repo paths:

```text
gitrepo260830/pipeline/step06_component_core_genes/
gitrepo260830/results/step06_component_core_genes/
```

Inputs:

```text
gitrepo260830/results/step05_selected_basis/
  genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz

gitrepo260830/results/step01_ncbi_summary_texts/
  n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv

gitrepo260830/results/step05_selected_basis/
  selected_component_summary.tsv
```

The Step01 TSV is ignored by Git but reproduced locally by Step01. The Step05
NPZ and component summary are tracked.

Method for each component:

1. Square component scores.
2. Sort genes by descending absolute score using stable sort, so exact ties
   retain Step01 gene order.
3. Initialize `k` as rounded dense participation ratio.
4. Iterate `k <- round(PR(top-k squared scores))`.
5. Stop when `k` is unchanged or after 1,000 iterations.
6. Export the top-k genes as the component core.

Important boundary:

- Step06 does not refit RossPCA and does not use downstream annotation,
  disease, cell-type, or expression labels.
- The component-core outputs depend only on the selected Step05 `P` matrix and
  the Step01 gene order.

Historical command from `redopipeline/`:

```bash
python step06_component_core_genes/scripts/export_selected_component_core_genes.py
```

Migrated public command from `gitrepo260830/`:

```bash
python pipeline/step06_component_core_genes/scripts/export_selected_component_core_genes.py
python pipeline/step06_component_core_genes/scripts/check_component_core_genes.py
```

Verified summary:

```text
n_genes = 21788
n_components = 50
n_unique_core_genes = 4165
n_core_gene_rows = 4412
n_genes_in_multiple_component_cores = 223
mean_components_per_core_gene = 1.0593037214885954
max_components_per_gene = 4
component_core_count_min = 6
component_core_count_median = 18
component_core_count_max = 1821
component_retained_energy_min = 0.00795474143259101
component_retained_energy_median = 0.05057649003181808
component_retained_energy_max = 0.7863082414509421
```

Historical outputs:

```text
redopipeline/results/06_component_core_genes/
  selected_component_iterpr_gene_sets_simple.tsv
  selected_component_iterpr_gene_sets_simple.gmt
  selected_component_core_gene_summary.tsv
  selected_component_core_genes_long.tsv
  selected_component_core_genes_top20_preview.tsv
  selected_n21788_modeled_gene_background.txt
```

Migrated public outputs:

```text
gitrepo260830/results/step06_component_core_genes/
  selected_component_iterpr_gene_sets_simple.tsv
  selected_component_iterpr_gene_sets_simple.gmt
  selected_component_core_gene_summary.tsv
  selected_component_core_genes_long.tsv
  selected_component_core_genes_top20_preview.tsv
  selected_n21788_modeled_gene_background.txt
  step06_component_core_genes_metadata.json
  expected_outputs.json
```

Step06 local/GitHub policy:

- Track all canonical selected Step06 output tables, the GMT, modeled
  background, metadata, README, and expected-output manifest. The whole tracked
  Step06 result bundle is about `1M`.
- Do not track the fit-specific alias files:
  `k50_ls1_seed021_random_normalized_component_iterpr_gene_sets_simple.tsv`
  and
  `k50_ls1_seed021_random_normalized_component_iterpr_gene_sets_simple.gmt`.
- Those aliases are byte-identical to
  `selected_component_iterpr_gene_sets_simple.tsv` and
  `selected_component_iterpr_gene_sets_simple.gmt`.

Step06 checksum/audit notes:

- The migrated canonical simple TSV checksum is
  `04644a7b01b1fcbfeb1d5e0fb3bfa83b03ab876f92d2eeffc3ca809209d6e036`,
  matching the historical selected simple TSV.
- The migrated canonical GMT checksum is
  `b74893a2791eacb8df32fa36f7ae3ca8c3135fee96952507aaf1ec1f586b617e`,
  matching the historical selected GMT.
- The modeled background checksum is
  `c4f69ea4e16c7a2942080a222c9fb8c5775ac47ec39768b9274f9b5b40f4ef52`,
  matching the historical selected background.
- The regenerated long/summary/preview audit tables have the same component
  cores and counts as the historical files but not identical bytes, because
  last-decimal float strings differ after rerunning under the local migrated
  environment.
- Public metadata now records repo-relative paths and contains no old
  `/data/...`, `/Users/...`, `redopipeline`, or `GeneSPARbiowulf` path tokens.

## Step07: GENCODE v50 Gene-Class Prediction

Paper-order warning resolved:

- This is Step07 in the paper/results order.
- The current local provenance folder was named
  `redopipeline/step08_gene_class_prediction/` under the old execution order.
- The final public repository uses
  `pipeline/step07_gene_class_prediction/` and
  `results/step07_gene_class_prediction/`.

Version decision:

- Use the Aug 22 cleaned `redopipeline` gene-class rerun, not the July 29
  Biowulf gene-class result.
- The July 29 Biowulf result metadata points at the old `seed077` P basis and
  is not a final result for this release.
- The GENCODE v50 label table copied from the July task is acceptable because
  it is identical to the later copy and was revalidated against the current
  Step05 seed021 gene order:
  - label gene set equals Step05 gene set;
  - label gene order equals Step05 gene order;
  - label gene set equals Step01 gene set;
  - zero missing or extra label rows relative to Step05.

Local source folder used for migration:

```text
redopipeline/step08_gene_class_prediction/
redopipeline/results/08_gene_class_prediction_gencode_v50_min20/
```

Migrated public-repo paths:

```text
gitrepo260830/pipeline/step07_gene_class_prediction/
gitrepo260830/results/step07_gene_class_prediction/
```

Inputs in the migrated public repo:

```text
M = gitrepo260830/results/step02_pubmedbert_embedding/
    genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz

P = gitrepo260830/results/step05_selected_basis/
    genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz

labels = gitrepo260830/pipeline/step07_gene_class_prediction/input_data/
    genespar_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv
```

The Step02 M matrix is ignored by Git and regenerated by Step02. The Step05 P
basis and Step07 label inputs are tracked.

Label-construction rule:

- GENCODE v50, corresponding to Ensembl release 116.
- Exact GeneSPAR symbol to GENCODE `gene_name` on `gene` records.
- If multiple GENCODE gene records match one symbol, assign the most frequent
  `gene_type`; ties are resolved lexicographically.
- Tracked label source table:
  `pipeline/step07_gene_class_prediction/input_data/genespar_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv`.
- Reference rebuild script:
  `pipeline/step07_gene_class_prediction/scripts/build_gencode_v50_gene_type_labels.py`.

Benchmark:

- GENCODE v50, corresponding to Ensembl release 116.
- Exact-symbol matching to the 21,788-gene semantic universe.
- Remove `MISSING_GENCODE_LABEL` rows.
- Keep all gene classes with at least `20` genes.
- Final benchmark includes `21,674` genes across `13` classes.
- Repeated stratified CV: 5 folds x 5 repeats.
- Seed: `20260717`.
- Same folds for M and P.
- Features:
  - `M`, 768 dimensions
  - `P`, 50 dimensions
- Classifiers:
  - LR
  - RF
  - XGB

Classifier settings:

```text
LR: StandardScaler + LogisticRegression(max_iter=5000, solver=lbfgs)
RF: RandomForestClassifier(n_estimators=500, max_features=sqrt)
XGB: XGBClassifier(n_estimators=500, max_depth=4, learning_rate=0.05,
     subsample=0.9, colsample_bytree=0.9, tree_method=hist)
```

Historical commands from `redopipeline/`:

```bash
bash step08_gene_class_prediction/run_gene_class_smoke.sh
bash step08_gene_class_prediction/run_gene_class_prediction.sh
```

Migrated public commands from `gitrepo260830/`:

```bash
bash pipeline/step07_gene_class_prediction/run_gene_class_smoke.sh
bash pipeline/step07_gene_class_prediction/run_gene_class_prediction.sh
python pipeline/step07_gene_class_prediction/scripts/check_gene_class_results.py
```

The smoke script runs LR only on M/P with two folds and writes an ignored local
smoke output folder. The full script writes the tracked Step07 result bundle.
The migrated Python writers use deterministic gzip headers (`mtime=0`) for
`fold_assignments.tsv.gz` and `predictions.tsv.gz`.

Historical main outputs:

```text
redopipeline/results/08_gene_class_prediction_gencode_v50_min20/
  summary_by_condition_fold_mean.tsv
  paired_m_vs_p_summary.tsv
  repeat_pooled_metrics.tsv
  label_counts.tsv
  per_class_metrics.tsv
  predictions.tsv.gz
```

Migrated public outputs:

```text
gitrepo260830/results/step07_gene_class_prediction/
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

Step07 local/GitHub policy:

- Track the Step07 GENCODE label inputs and full compact benchmark result
  bundle; the result folder is about `4.9M`.
- Ignore local smoke-test outputs, generated swarm files, and per-fold
  `fold_runs/` subdirectories.
- Do not upload the Step02 M matrix here; Step02 already defines how to
  regenerate it locally.

Current result summary:

```text
n_clean_labeled_genes = 21674
n_classes = 13
n_fold_metric_rows = 150
n_prediction_rows = 650220
n_fold_assignment_rows = 541850
```

Class counts after the min-20 filter:

```text
protein_coding = 18482
miRNA = 1838
snoRNA = 396
lncRNA = 278
unprocessed_pseudogene = 254
transcribed_unprocessed_pseudogene = 99
IG_V_gene = 72
TR_J_gene = 66
TR_V_gene = 60
snRNA = 49
processed_pseudogene = 40
rRNA = 20
unitary_pseudogene = 20
```

Paired `P - M` macro-F1 mean differences:

```text
LR  = -0.03919547902220971
RF  = -0.003270155748659587
XGB =  0.002995066460701956
```

Interpretation warning:

- Do not describe Step07 as showing that P universally improves gene-class
  prediction over M.
- The result is classifier-dependent: P is slightly better for XGB macro-F1 in
  the current paired summary, while LR and RF are lower on P than on M.

## Step08: GO/Reactome/RNAcentral Annotation Enrichment

Paper-order/provenance warning:

- This is Step08 in the paper/results order.
- The local provenance folder was named
  `redopipeline/step07_annotation_enrichment/`.
- The migrated public folder is `pipeline/step08_annotation_enrichment/` with
  corresponding outputs in `results/step08_annotation_enrichment/`.
- The external GMT snapshots were originally staged in an older interpretation
  workflow, but Step08 itself uses the current Step06 seed021 component cores
  and the 21,788-gene modeled background.

Current local provenance folder:

```text
redopipeline/step07_annotation_enrichment/
```

Migrated public folders:

```text
gitrepo260830/pipeline/step08_annotation_enrichment/
gitrepo260830/results/step08_annotation_enrichment/
```

Inputs:

```text
results/step06_component_core_genes/selected_component_iterpr_gene_sets_simple.tsv
results/step06_component_core_genes/selected_component_core_genes_long.tsv
results/step06_component_core_genes/selected_n21788_modeled_gene_background.txt
results/step01_ncbi_summary_texts/n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv
```

External GMT libraries:

```text
pipeline/step08_annotation_enrichment/external_gene_sets/go/go_bp_human_from_gaf.gmt
pipeline/step08_annotation_enrichment/external_gene_sets/go/go_mf_human_from_gaf.gmt
pipeline/step08_annotation_enrichment/external_gene_sets/go/go_cc_human_from_gaf.gmt
pipeline/step08_annotation_enrichment/external_gene_sets/reactome/ReactomePathways.gmt
pipeline/step08_annotation_enrichment/external_gene_sets/rnacentral/rnacentral_hgnc_joined_rna_gene_sets.gmt
```

Important parameters:

```text
min overlap = 2
min term size = 5
max GO/Reactome term size = 500
max RNAcentral term size = 2500
q threshold = 0.05
q filter = component
cluster_jaccard = 0.50
cluster_overlap_coeff = 0.70
max_themes_per_component = 0
```

Commands:

```bash
bash pipeline/step08_annotation_enrichment/run_annotation_enrichment.sh
python pipeline/step08_annotation_enrichment/scripts/check_step08_enrichment.py
```

Main outputs:

```text
results/step08_annotation_enrichment/
  component_theme_enrichment_all_terms.tsv
  component_theme_summary.tsv
  component_gene_theme_ledger.tsv
  component_label_summary.tsv
  component_card_display_table.tsv
  component_go_reactome_rnacentral_theme_coverage_summary.tsv
  unresolved_component_diagnostics.tsv
  component_annotation_coverage.tsv
  component_summary_text_phrase_enrichment.tsv
  component_summary_text_phrase_audit.tsv
  resolved_component_summary_text_phrase_classification.tsv
  run_metadata.json
  step08_wrapper_metadata.json
  expected_outputs.json
```

Verified migrated facts:

- external GMT snapshots tracked: `9.3M`
- tabular result bundle tracked: `1.2M`
- background genes: `21,788`
- components: `50`
- core-gene rows: `4,412`
- unique core genes: `4,165`
- input gene sets: `14,399`
- tested gene sets after background and size filters: `13,029`
- all-term enrichment rows: `1,981`
- collapsed display-theme rows: `118`
- gene-theme ledger rows: `4,536`
- unresolved components: `8`
- resolved components in the phrase audit: `42`
- phrase audit classes: `28` real biological word signal, `8`
  boilerplate/name-template signal, and `6` mid-way.

Stale copied files intentionally excluded:

```text
step07_wrapper_metadata.json
resolved_component_summary_text_phrase_audit.tsv
resolved_component_summary_text_phrase_enrichment.tsv
unresolved_component_summary_text_phrase_enrichment.tsv
```

They came from the old local result folder but are not generated by the current
public Step08 scripts. Keeping them would make the public result folder look
more complete than it actually is.

Interpretation warning:

- This is an annotation layer, not evidence that a semantic component is itself
  a biological pathway.
- Internally generated or LLM-generated gene sets should not be used for final
  component naming.

## Step09: Expression Projection Into Z

General rule:

```text
Z = X_matched P_matched
```

Gene matching:

- exact gene-symbol matching
- use the saved `genes` array in the selected P `.npz` as authoritative
- do not assume the expression matrix gene order matches P
- ignore genes absent from either matrix

Standardization:

- For each analysis dataset, component values are centered and scaled across
  cells before distance, UMAP, Leiden, and regression analyses.
- The P basis is fixed and is not refit on expression data.

Component C25 rule:

- C25 has no fixed-point core genes among matched cardiomyocyte genes and among
  matched HLCA genes in the final analyses.
- Analyses requiring dataset-level component interpretability drop C25.
- Retained component IDs should keep original 1-based P component IDs; do not
  renumber C26 as C25.

Migrated public repo paths:

```text
pipeline/step09_expression_projection/
results/step09_expression_projection/
external_artifacts/step09_expression_projection.json
```

Public Step09 scripts:

```text
pipeline/step09_expression_projection/scripts/project_expression_to_z.py
pipeline/step09_expression_projection/scripts/check_step09_expression_projection.py
pipeline/step09_expression_projection/run_cardiomyocyte_projection.sh
pipeline/step09_expression_projection/run_hlca_banovich_kropski_projection.sh
pipeline/step09_expression_projection/run_step09_expression_projection.sh
```

Historical code source:

- Cardiomyocyte projection logic came from the projection block in
  `GeneSPARbiowulf/biowulf20260822_task001_cardio_seed021_mahalanobis/run_cardio_seed021_mahalanobis.py`.
- HLCA core-filtered projection logic came from
  `GeneSPARbiowulf/biowulf20260822_task002_banovich_newp_z50_leiden_sweep/prepare_newp_z50_input.py`.
- The raw `biowulf20260822_task001_banovich_newp_z50_umap_leiden` run was a
  diagnostic 50-component UMAP/Leiden run, not the paper-ordered Step09 output.

Large inputs are not uploaded:

```text
external_artifacts/cardiomyocyte/sample_heart_data.h5ad
external_artifacts/hlca_banovich_kropski/banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz
```

External-input checksums:

```text
cardiomyocyte H5AD bytes = 663779091
cardiomyocyte H5AD sha256 = 8e2917cf41100918ce61ca68577b565abc9f49b8971186b9621e894ecc85fdb4
HLCA prepared CSR NPZ bytes = 1377033360
HLCA prepared CSR NPZ sha256 = 888ad8489671048827e595cdf194d67695ac20c4582c2a2dd2bd31c31ae2d91a
```

Cardiomyocyte Step09 rerun:

```text
wrapper = pipeline/step09_expression_projection/run_cardiomyocyte_projection.sh
input_format = h5ad
match_order = p
p_dtype = float64
stats_dtype = float64
drop_zero_core_overlap = false
n_cells = 15846
n_input_genes = 36601
n_p_genes = 21788
n_matched_genes = 18558
Z_cell = 15846 x 50
X_leiden = 15846 x 50
zero-core-overlap component = C25
generated NPZ = results/step09_expression_projection/cardiomyocyte/z_cell_k50_ls1_seed021.npz
generated NPZ sha256 = 91a5b1b35b8fa8fbcaa8e8a6c9a326f3d5bab300179a3ee61038cb7caba49e90
```

Banovich/Kropski HLCA Step09 rerun:

```text
wrapper = pipeline/step09_expression_projection/run_hlca_banovich_kropski_projection.sh
input_format = csr-npz
match_order = x
p_dtype = float32
stats_dtype = float32
drop_zero_core_overlap = true
n_cells = 121894
n_input_genes = 17522
n_p_genes = 21788
n_matched_genes = 17522
dropped component = C25
Z_cell = 121894 x 49
X_leiden = 121894 x 49
generated NPZ = results/step09_expression_projection/hlca_banovich_kropski/banovich_newP_corefiltered_for_leiden_precompute.npz
generated NPZ sha256 = 2521d69023c3dc66218e7b6094f0df8807ee4a63cf702b63cde8a73d69342b80
```

Tracked Step09 result files:

```text
results/step09_expression_projection/cardiomyocyte/cardiomyocyte_seed021_matched_genes.tsv
results/step09_expression_projection/cardiomyocyte/cardiomyocyte_seed021_component_core_overlap.tsv
results/step09_expression_projection/cardiomyocyte/cardiomyocyte_seed021_projection_summary.json
results/step09_expression_projection/hlca_banovich_kropski/hlca_banovich_kropski_seed021_corefiltered_matched_genes.tsv
results/step09_expression_projection/hlca_banovich_kropski/hlca_banovich_kropski_seed021_corefiltered_component_core_overlap.tsv
results/step09_expression_projection/hlca_banovich_kropski/hlca_banovich_kropski_seed021_corefiltered_projection_summary.json
results/step09_expression_projection/expected_outputs.json
```

Validation already run locally:

```text
python pipeline/step09_expression_projection/scripts/check_step09_expression_projection.py
python pipeline/step09_expression_projection/scripts/check_step09_expression_projection.py --check-generated
/opt/anaconda3/bin/python -m pytest tests/test_step09_expression_projection.py
/opt/anaconda3/bin/python -m pytest tests/test_step00_gene_universe.py ... tests/test_step09_expression_projection.py
```

Current direct pytest result through Step10:

```text
43 passed
```

## Step10: Cardiomyocyte Seed021 Mahalanobis Outlier Analysis

Current task folder:

```text
GeneSPARbiowulf/biowulf20260822_task001_cardio_seed021_mahalanobis/
```

Submission-repo mirror:

```text
pipeline/step10_cardiomyocyte_outliers/
results/step10_cardiomyocyte_outliers/
```

Current submission-repo validation:

```bash
python pipeline/step10_cardiomyocyte_outliers/scripts/check_step10_cardiomyocyte_outliers.py
python pipeline/step10_cardiomyocyte_outliers/scripts/check_step10_cardiomyocyte_outliers.py --check-generated
pytest tests/test_step00_gene_universe.py \
  tests/test_step01_ncbi_summary_texts.py \
  tests/test_step02_pubmedbert_embedding.py \
  tests/test_step03_horn_parallel_analysis.py \
  tests/test_step04_rosspca_sweep.py \
  tests/test_step05_selected_basis.py \
  tests/test_step06_component_core_genes.py \
  tests/test_step07_gene_class_prediction.py \
  tests/test_step08_annotation_enrichment.py \
  tests/test_step09_expression_projection.py \
  tests/test_step10_cardiomyocyte_outliers.py
```

Main run wrapper:

```bash
bash GeneSPARbiowulf/biowulf20260822_task001_cardio_seed021_mahalanobis/run_cardio_seed021_mahalanobis.sh
```

Dataset:

- Chaffin et al. human cardiomyopathy single-nucleus RNA-seq cardiomyocyte data.
- `15,846` cardiomyocytes.
- Exact matched genes to P: `18,558`.

Current final outlier calculation:

- P source: seed021 selected basis.
- Z before component filtering: `15846 x 50`.
- Drop C25 for zero core-gene overlap.
- Use `49` standardized component dimensions.
- Covariance estimator: Ledoit-Wolf.
- Ledoit-Wolf shrinkage: `0.0005331134902989796`.
- Top fraction: `0.01`.
- Top n: `159`.
- D2 median: `46.65826082751758`.
- D2 p95: `83.48034733612606`.
- D2 p99: `104.69022051792092`.
- D2 max: `246.36442857263378`.

Strong label enrichment in current output:

- `SubCluster == CM-X1`
- top outlier cells: `117 / 159`
- full group count: `1,980 / 15,846`
- fold enrichment: `5.88902229845626`
- Fisher greater p: `2.683062623463445e-71`

Elastic-net outlier-vs-rest summary:

- response: top 1 percent global outlier membership versus all other
  cardiomyocytes
- selected C: `0.075`
- selected `l1_ratio`: `0.9`
- mean validation AUROC: `0.9467160874953432`
- mean validation average precision: `0.4453957647903918`
- final nonzero coefficients at abs > 1e-8: `30`
- final top1 coefficient energy fraction: `0.5394957705406807`
- final top5 coefficient energy fraction: `0.7249360896144507`

Main outputs:

```text
GeneSPARbiowulf/biowulf20260822_task001_cardio_seed021_mahalanobis/results/
  cardio_k50_ls1_seed021_mahalanobis/
```

Important suboutputs:

```text
global_ledoitwolf_mahalanobis_drop_zero_core/
outlier_enet_saga_unweighted_cv_top1_vs_rest_drop_zero_core/
figures/
```

Internal-only audit folder not for the clean public repo:

```text
basis_alignment_seed077_to_seed021/
```

That folder is useful only for checking that historical outputs are not being
mixed into the final seed021 analysis.

## Step11: Banovich/Kropski HLCA NewP Core-Filtered Reference Z

Current task folder:

```text
GeneSPARbiowulf/biowulf20260822_task002_banovich_newp_z50_leiden_sweep/
```

Purpose:

- Project the Banovich/Kropski subset of HLCA into the selected newP basis.
- Audit fixed-point core-gene overlap against matched HLCA expression genes.
- Drop original C25 because it has zero core-gene overlap.
- Build a 49-axis Z input for Leiden sweep and consensus.

Generated input:

```text
results/banovich_newP_corefiltered_leiden_sweep/input_corefiltered/
  banovich_newP_corefiltered_for_leiden_precompute.npz
```

Important matrix key:

```text
X_leiden
```

Reference dimensions:

- cells: `121,894`
- retained axes: `49`
- dropped 1-based component: `[25]`

Preparation commands on Biowulf:

```bash
cd /data/${USER}/GeneSPAR/GeneSPARbiowulf/biowulf20260822_task002_banovich_newp_z50_leiden_sweep
bash prepare_newp_z50_input.sh
bash preflight.sh
bash submit_precompute_leiden_graphs.sh
```

Graph precompute:

- one max `nn=60` neighbor cache
- six Leiden edge files
- Euclidean nearest neighbors on column-standardized Z
- edge weight `exp(-distance / median_neighbor_distance)`

## Step12: Banovich/Kropski Leiden Sweep And Consensus

Leiden sweep folder:

```text
GeneSPARbiowulf/biowulf20260822_task002_banovich_newp_z50_leiden_sweep/
```

Consensus folder:

```text
GeneSPARbiowulf/biowulf20260822_task005_banovich_newp_corefiltered_nn40_leiden_consensus/
```

Leiden sweep grid:

- `n_neighbors = 10,15,20,30,40,60`
- resolutions:
  - `0.02,0.04,0.06,0.08,0.10,0.125,0.15,0.175,0.20,0.225`
  - `0.25,0.275,0.30,0.35,0.40,0.45,0.50,0.60,0.70,0.80`
- seeds `1..1000`
- total candidate partitions: `120,000`

Selected consensus setting:

```text
n_neighbors = 40
resolution = 0.275
target k = 6
selection = exact k=6 seeds only
```

Verified consensus facts:

- exact-six partitions used: `983`
- cells: `121,894`
- pairwise comparisons: `482,653`
- medoid seed: `493`
- medoid mean ARI to other exact-six runs: `0.9837667597290783`
- median pairwise ARI exact: `0.977990598240922`
- p05 pairwise ARI exact: `0.9528055618833042`
- p95 pairwise ARI exact: `0.997434307420738`
- median cell consensus confidence: `1.0`
- p05 cell consensus confidence: `0.9989827275276184`
- p01 cell consensus confidence: `0.6531027555465698`

Final labels at threshold `0.95`:

| Label | Cells |
|---|---:|
| C1 | 39,728 |
| C2 | 26,839 |
| C3 | 23,677 |
| C4 | 17,730 |
| C5 | 6,794 |
| C6 | 3,160 |
| uncertain | 3,966 |

Consensus command:

```bash
cd /data/${USER}/GeneSPAR/GeneSPARbiowulf/biowulf20260822_task005_banovich_newp_corefiltered_nn40_leiden_consensus
bash submit_consensus_clusterings.sh
bash run_collect_leiden_consensus.sh
bash make_transfer_bundle.sh
```

Main outputs:

```text
results/banovich_newP_corefiltered_nn40_r0p275_leiden_consensus/
  summary/consensus_setting_summary.tsv
  summary/final_label_counts_by_threshold.tsv
  final_labels/final_consensus_labels_threshold_0p95.tsv
  cell_confidence/cell_consensus_confidence__leiden_nn40_r0p275_exact6.tsv
```

Migrated public-repo paths:

```text
gitrepo260830/pipeline/step12_hlca_leiden_consensus/
gitrepo260830/pipeline/step12_hlca_leiden_consensus/scripts/
gitrepo260830/results/step12_hlca_leiden_consensus/
```

Step12 migrated tracked outputs:

```text
gitrepo260830/results/step12_hlca_leiden_consensus/
  seed_outcomes/run_summary.json
  seed_outcomes/tables/leiden_cluster_count_distribution_by_nn_resolution.tsv
  seed_outcomes/tables/leiden_modal_cluster_count_by_nn_resolution.tsv
  seed_outcomes/tables/leiden_cluster_count_stability_candidates_by_nn.tsv
  pairwise_ari/candidate_settings.tsv
  pairwise_ari/summary/exact_pairwise_ari_summary.tsv
  pairwise_ari/summary/pairwise_ari_survival_plot_summary.tsv
  consensus/consensus_settings.tsv
  consensus/summary/consensus_summary__leiden_nn40_r0p275_exact6.json
  consensus/summary/consensus_setting_summary.tsv
  consensus/summary/consensus_confidence_by_cluster__leiden_nn40_r0p275_exact6.tsv
  consensus/summary/final_label_counts_by_threshold.tsv
  consensus/summary/medoid_scores__leiden_nn40_r0p275_exact6.tsv
  consensus/summary/cluster_label_mapping_to_medoid__leiden_nn40_r0p275_exact6.tsv
  expected_outputs.json
```

Step12 local-only copied/generated outputs:

```text
gitrepo260830/results/step12_hlca_leiden_consensus/consensus/final_labels/
gitrepo260830/results/step12_hlca_leiden_consensus/consensus/cell_confidence/
gitrepo260830/results/step12_hlca_leiden_consensus/consensus/within_method_pairwise_ari/
```

The local copied row-level outputs currently total about `23M` and are ignored
by Git. This is acceptable for the local mirror but they should not be uploaded.

Step12 validation:

```bash
cd gitrepo260830
/opt/anaconda3/bin/python pipeline/step12_hlca_leiden_consensus/scripts/check_step12_hlca_leiden_consensus.py
/opt/anaconda3/bin/python pipeline/step12_hlca_leiden_consensus/scripts/check_step12_hlca_leiden_consensus.py --check-generated
/opt/anaconda3/bin/python -m pytest tests/test_step12_hlca_leiden_consensus.py
```

Full migrated suite after Step12:

```text
54 passed
```

Current manuscript-source cross-check:

- Use `overleaf_genespar_manuscript/MainText260831.tex` and
  `overleaf_genespar_manuscript/supp260831.tex` as the current manuscript
  sources of record, not the older root-level manuscript drafts.
- `MainText260831.tex` already matches the migrated Step12 branch:
  `nn40/r0.275/exact6`, `983/1000`, C25 excluded, and the final 0.95 consensus
  rule.
- `supp260831.tex` had a Step12 arithmetic typo, saying `100,000` Leiden
  partitions despite listing six neighbor counts, 20 resolutions, and 1,000
  seeds. This was corrected to `120,000` on 2026-08-31.

## Step13: HLCA Multinomial Elastic-Net Cluster Interpretation

Current task folder:

```text
GeneSPARbiowulf/biowulf20260824_task002_hlca_newp_multiclass_enet_lr/
```

Biowulf recheck status:

- On 2026-08-31 11:20 EDT, a direct `find /data/duanx3 -maxdepth 7` lookup on
  Biowulf node `cn0878` did not find the final result directory named
  `banovich_newP_corefiltered_nn40_r0p275_consensus95_multiclass_enet_lr_L1_L6`.
- Therefore the migrated Step13 result files currently have local-mirror
  provenance in the working folder, but the exact final Step13 result directory
  has not been reverified in-place on Biowulf.
- Do not describe the Step13 compact result files as Biowulf-reverified unless
  the final directory is later located and checksums are compared.

Known scripts:

```text
run_hlca_multiclass_enet_lr.py
make_hlca_enet_multinomial_panelAB_shortnames.py
```

Current methods summary from the supplement:

- Use the high-confidence six-cluster consensus labels.
- Exclude cells labeled uncertain at consensus threshold `0.95`.
- Fit six-class multinomial elastic-net logistic regression on standardized
  49-component Z.
- Use stratified 80/20 split for CV and held-out testing.
- Use balanced class weights.
- Use scikit-learn `LogisticRegression`, `saga`, elastic-net.
- Hyperparameter grid:
  - `C in {0.0001,0.0002,0.0003,0.0005,0.0007,0.001,0.0015,0.002,0.003,0.005,0.007,0.01,0.015,0.02,0.03,0.05,0.07,0.1}`
  - `l1_ratio in {0.9,1.0}`
- Reported selected model in current supplement:
  - `C=0.007`
  - `l1_ratio=1.0`
  - mean CV balanced accuracy `0.985`
  - held-out balanced accuracy `0.985`
  - held-out macro-F1 `0.971`
  - final all-cell refit with `114` nonzero coefficients

Needs confirmation in our step-by-step review:

- Exact result output paths and whether all figure outputs in Overleaf are from
  this task or copied from a `tmp/` plotting directory.

## Step14: Transfer HLCA `ann_level_2 == Unknown` Cells

Current task folder:

```text
GeneSPARbiowulf/biowulf20260824_task001_hlca_annlevel2_unknown_newp_local_transfer/
```

Biowulf recheck status:

- On 2026-08-31 11:20 EDT, a direct `find /data/duanx3 -maxdepth 7` lookup on
  Biowulf node `cn0878` did not find the final result directory named
  `hlca_annlevel2_unknown_newp_corefiltered_local_transfer`.
- Therefore the migrated Step14 result files currently have local-mirror
  provenance in the working folder, but the exact final Step14 result directory
  has not been reverified in-place on Biowulf.
- Do not describe the Step14 compact result files as Biowulf-reverified unless
  the final directory is later located and checksums are compared.

Known scripts:

```text
run_annlevel2_unknown_newp_local_transfer.py
plot_updated_unknown_transfer_overlap.py
plot_annlevel2_unknown_newp_transfer_composition.py
make_annlevel2_unknown_newp_transfer_uncertainty_density.py
make_annlevel2_unknown_newp_transfer_z_umap_four_panel.py
make_annlevel2_unknown_newp_transfer_combined_2x3.py
```

Inputs:

- full HLCA h5ad
- query metadata from prior ann_level_2 Unknown cache
- newP core-filtered Banovich/Kropski reference Z
- consensus blob labels at threshold `0.95`
- scANVI ann_level_2 comparator assignments

Query set:

- `53,331` full-HLCA cells with `ann_level_2 == Unknown`

Transfer method:

- Euclidean 50-nearest-neighbor voting.
- Semantic transfer uses Banovich/Kropski reference labels: C1-C6 plus
  consensus `uncertain`.
- Expression comparator uses Banovich/Kropski `ann_level_2` labels in the
  30-dimensional HLCA scANVI expression embedding.
- Confidence = weighted vote share of the winning label.
- Uncertainty = `1 - confidence`.
- Confident threshold: uncertainty <= `0.2`, equivalently confidence >= `0.8`.
- Confident transfers into semantic C1-C6 count as confident semantic
  placements.
- Confident transfer into reference `uncertain` is tracked separately and is not
  counted as a confident placement into one of the six semantic clusters.

Verified summary:

| Metric | Value |
|---|---:|
| Unknown query cells | 53,331 |
| semantic C1-C6 confident | 28,114 |
| semantic C1-C6 confident fraction | 0.5271605632746432 |
| semantic any including uncertain confident | 29,484 |
| semantic confident uncertain | 1,370 |
| expression/scANVI ann_level_2 confident | 19,044 |
| expression confident fraction | 0.3570906227147438 |
| both confident | 9,646 |
| semantic only confident | 18,468 |
| expression only confident | 9,398 |
| neither confident | 15,819 |

Main outputs:

```text
results/hlca_annlevel2_unknown_newp_corefiltered_local_transfer/
  query_cache/
  newP_corefiltered_ann_level_2_k50_u0p2_hlca_euclidean/
  newP_corefiltered_blob_k50_u0p2_hlca_euclidean/
  comparison_newP_blob_vs_scanvi_annlevel2/
  figures/
```

## Step15: Manuscript Result Subsections

Final intended main result subsections after the 2026-08-30 decisions:

1. Horn's analysis selected a 50-dimensional semantic space.
2. GeneSPAR coordinates retained gene-class prediction signal.
3. RossPCA learned 50 semantic gene sets from PubMedBERT summaries.
4. GeneSPAR cell embeddings separated functional compartments in the Human Lung
   Cell Atlas.
5. GeneSPAR cell embeddings link disease-enriched cardiomyocyte outliers to
   interpretable components.

Skeptical note:

- BioBasis50 was an early brainstorm item and is excluded from the final
  narrative. Any manuscript text, captions, or old figure panels involving it
  should be removed rather than rationalized after the fact.
- The old seed077 wording in manuscript-facing material must be replaced with
  seed021, and old seed077 outputs should not be copied into the clean release.

## Figure Recipe Index

This section is intentionally an index first. We should verify each figure one
at a time before finalizing public instructions.

| Figure output | Generator found | Input basis/version | Status |
|---|---|---|---|
| `fig_k50_lambda_sweep_energy_size.png` | `gitrepo260830/pipeline/step04_rosspca_sweep/scripts/plot_k50_lambda_sweep.js` | Reads `gitrepo260830/results/step04_rosspca_sweep/summary/combined_model_selection_points.tsv`; default `SELECTED_FIT_TAG=auto_upper_left`, marks seed021 under the current redo table. | Verified; checksum matches current manuscript/redopipeline PNG |
| `fig_go_reactome_rnacentral_newP_resolved_component_cards_7x6.png/.pdf` | `overleaf_genespar_manuscript/scripts/plot_redopipeline_go_reactome_rnacentral_component_cards_7x6.py`; public optional helper now at `pipeline/step08_annotation_enrichment/scripts/make_go_reactome_component_cards.py` | paper Step08 annotation outputs migrated to `results/step08_annotation_enrichment/`; seed021 basis | Needs final figure-script migration/selection |
| `fig_gene_type_xgb_confusion_matrices_semantic_vs_sparse_gene_embeddings.png/.tiff` | `overleaf_genespar_manuscript/scripts/plot_gene_type_xgb_confusion_semantic_vs_sparse_gene_embeddings.py` | paper Step07 gene-class outputs; local folder/result prefix still `step08`/`08_...` | Likely current, verify exact input paths |
| `fig_summary_text_length_distribution.png/.pdf/.svg` | `tmp/summary_text_length_distribution/make_summary_text_length_distribution.py` | final 21,788 summary table | Needs public-location decision |
| `fig_hlca_newp_z_umap_consensus_spectral_annlevel2_three_panel.png/.pdf` | `tmp/make_hlca_newp_z_umap_three_panel/make_hlca_newp_z_umap_three_panel.py` | newP core-filtered HLCA consensus plus spectral comparison plus ann_level_2 | Needs public-location decision |
| `fig_hlca_level2_count_heatmap_panelA_notitle.png/.pdf` | `GeneSPARbiowulf/biowulf20260824_task002_hlca_newp_multiclass_enet_lr/make_hlca_enet_multinomial_panelAB_shortnames.py` | newP consensus threshold 0.95 | Likely current |
| `fig_hlca_enet_multinomial_support_panelB_shortnames_notitle.png/.pdf` | `GeneSPARbiowulf/biowulf20260824_task002_hlca_newp_multiclass_enet_lr/make_hlca_enet_multinomial_panelAB_shortnames.py` | newP multinomial Enet-LR task | Likely current |
| `fig_hcm_outliers_hcm_subset_components.png/.pdf` | `GeneSPARbiowulf/biowulf20260822_task001_cardio_seed021_mahalanobis/plot_seed021_hcm_outliers_hcm_enet_components.py` or `plot_seed021_hcm_outliers_hcm_subset_components.py` | seed021 cardio outlier outputs | Needs choose one generator |
| `fig_hlca_annlevel2_unknown_newp_transfer_composition_notitle.png/.pdf/.svg` | `GeneSPARbiowulf/biowulf20260824_task001_hlca_annlevel2_unknown_newp_local_transfer/plot_annlevel2_unknown_newp_transfer_composition.py` | newP Unknown transfer comparison | Likely current |
| `fig_hlca_annlevel2_unknown_newp_transfer_uncertainty_density_notitle.png/.pdf/.svg` | `GeneSPARbiowulf/biowulf20260824_task001_hlca_annlevel2_unknown_newp_local_transfer/make_annlevel2_unknown_newp_transfer_uncertainty_density.py` | newP Unknown transfer comparison | Likely current |
| `fig_hlca_annlevel2_unknown_newp_transfer_z_umap_four_panel.png/.pdf/.svg` | `GeneSPARbiowulf/biowulf20260824_task001_hlca_annlevel2_unknown_newp_local_transfer/make_annlevel2_unknown_newp_transfer_z_umap_four_panel.py` | newP Unknown transfer UMAP interpolation | Likely current |
| `fig_hlca_annlevel2_unknown_newp_transfer_combined_2x3_notitle.png/.pdf/.svg` | `GeneSPARbiowulf/biowulf20260824_task001_hlca_annlevel2_unknown_newp_local_transfer/make_annlevel2_unknown_newp_transfer_combined_2x3.py` | newP Unknown transfer combined panel | Likely current |

## Open Decisions Before GitHub Upload

1. Decide whether old seed077 outputs are deleted from the release staging area
   or kept only in a clearly excluded local archive.
2. Decide whether the GitHub repo includes generated large `.npz` result files
   or only scripts plus small metadata/checksum files.
3. Decide whether later large generated tables follow the Step01 policy:
   upload compact frozen inputs when exact reproduction requires them, and
   regenerate materialized result tables locally.
4. Move figure scripts out of `tmp/` and Biowulf task folders into a coherent
   public `scripts/figures/` structure only after each script's inputs are
   verified.
5. Ensure the manuscript, supplement, tables, and figure captions all use the
   same basis version, same label source, and same counts.
6. Add checksums or shape-check scripts for final artifacts: input TSV, M NPZ,
   P NPZ, component core TSV, annotation output, gene-class output, cardio Z,
   HLCA reference Z, consensus labels, and Unknown transfer outputs.

## Next Step For This File

Review Step00 together first. Once Step00 is agreed, revise this same markdown
file in place, then move to Step01. The major version choices are now fixed;
the remaining work is to verify exact code, inputs, outputs, and final figure
ownership step by step.
