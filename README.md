# MESIC

This repository contains the code and small reproducibility files for the MESIC
analysis pipeline.

The repository is organized in numbered steps. For each step:

- `pipeline/stepXX_*` contains the scripts or wrappers to run.
- `results/stepXX_*` contains the small tracked outputs, summaries, and
  expected-output manifests.
- large generated files are recreated locally and are not stored on GitHub.

## Setup

Create the analysis environment:

```bash
conda env create -f environment.yml
conda activate genespar
```

Several steps require large external datasets that are not included in this
repository. Put those files under `external_artifacts/` as described in
`external_artifacts/README.md`, or set the environment variables documented in
the relevant step README.

## Run Order

Run steps from the repository root unless a step README says otherwise.

| Step | Run | Main inputs | Main outputs |
|---|---|---|---|
| Step00 gene universe | `python pipeline/step00_gene_universe/scripts/build_gene_universe.py` | `data/external_reference_inputs/NCBI_summary_of_genes.json` | `results/step00_gene_universe/` gene-symbol universe |
| Step01 NCBI summary texts | `python pipeline/step01_ncbi_summary_texts/scripts/build_step01_summary_texts.py` | Step00 output and `data/frozen_inputs/` compressed comparison table | cleaned summary-text TSVs under `results/step01_ncbi_summary_texts/` |
| Step02 PubMedBERT embeddings | `bash pipeline/step02_pubmedbert_embedding/submit_pubmedbert_embedding.sh` | Step01 cleaned summary-text TSV | PubMedBERT embedding matrix and chunk summaries under `results/step02_pubmedbert_embedding/` |
| Step03 Horn analysis | `bash pipeline/step03_horn_parallel_analysis/submit_horn_parallel_analysis.sh` | Step02 embedding matrix | Horn-analysis summaries under `results/step03_horn_parallel_analysis/` |
| Step04 RossPCA sweep | `bash pipeline/step04_rosspca_sweep/submit_rosspca_sweep.sh` | Step02 embedding matrix and Step03 decision summary | RossPCA sweep summaries and selection plot under `results/step04_rosspca_sweep/` |
| Step05 selected basis | `python pipeline/step05_selected_basis/scripts/export_selected_basis.py` | Step04 sweep summaries and selected Step04 fit directory | selected MESIC basis under `results/step05_selected_basis/` |
| Step06 component core genes | `python pipeline/step06_component_core_genes/scripts/export_selected_component_core_genes.py` | Step05 selected basis | component core-gene tables and GMT under `results/step06_component_core_genes/` |
| Step07 gene-class prediction | `bash pipeline/step07_gene_class_prediction/run_gene_class_prediction.sh` | Step02 embedding matrix, Step05 basis, and GENCODE labels | classifier metrics and predictions under `results/step07_gene_class_prediction/` |
| Step08 annotation enrichment | `bash pipeline/step08_annotation_enrichment/run_annotation_enrichment.sh` | Step06 core genes and bundled GO/Reactome/RNAcentral gene sets | component annotation tables under `results/step08_annotation_enrichment/` |
| Step09 expression projection | `bash pipeline/step09_expression_projection/run_step09_expression_projection.sh` | Step05 basis, Step06 core genes, and external expression datasets | projected cell matrices and audit summaries under `results/step09_expression_projection/` |
| Step10 cardiomyocyte outliers | `bash pipeline/step10_cardiomyocyte_outliers/run_step10_cardiomyocyte_outliers.sh` | Step09 cardiomyocyte projection and cardiomyocyte metadata | outlier summaries, enrichment tables, model summaries, and optional figures under `results/step10_cardiomyocyte_outliers/` |
| Step11 HLCA reference projection | `bash pipeline/step11_hlca_reference_projection/run_step11_hlca_reference_projection.sh` | Step09 HLCA projection | reference audit and graph-precompute outputs under `results/step11_hlca_reference_projection/` |
| Step12 HLCA Leiden consensus | see `pipeline/step12_hlca_leiden_consensus/README.md` | Step11 graph precompute outputs | sweep summaries, pairwise-ARI summaries, and consensus summaries under `results/step12_hlca_leiden_consensus/` |
| Step13 HLCA elastic-net interpretation | `bash pipeline/step13_hlca_multiclass_enet/run_step13_hlca_multiclass_enet.sh` | Step09 HLCA projection and Step12 final labels | multinomial model summaries and coefficients under `results/step13_hlca_multiclass_enet/` |
| Step14 HLCA unknown-cell transfer | see `pipeline/step14_hlca_unknown_transfer/README.md` | full/core HLCA files, Step09 HLCA projection, and Step12 labels | transfer summaries and label-count tables under `results/step14_hlca_unknown_transfer/` |
| Step15 manuscript figures | `bash pipeline/step15_manuscript_figures/run_step15_manuscript_figures.sh` | results from previous steps | manuscript figure files under `results/step15_manuscript_figures/figures/` |

Each `results/stepXX_*/expected_outputs.json` records the files expected after
running that step. Use those manifests to check whether local regenerated
outputs match the repository's expected structure.

## Manuscript Figures

The workflow diagram is a static PowerPoint/PDF asset. The other manuscript
figures are generated by these scripts:

| Figure | Script or wrapper |
|---|---|
| Gene-type confusion matrices | `pipeline/step15_manuscript_figures/scripts/step07_gene_class_prediction/plot_gene_type_xgb_confusion_semantic_vs_sparse_gene_embeddings.py` |
| Component annotation cards | `pipeline/step15_manuscript_figures/scripts/step08_annotation_enrichment/plot_go_reactome_rnacentral_component_cards_7x6.py` |
| Cardiomyocyte outlier summary | `pipeline/step15_manuscript_figures/scripts/step10_cardiomyocyte_outliers/plot_hcm_outliers_hcm_subset_components.py` |
| Supplementary cardiomyocyte profiles | `pipeline/step15_manuscript_figures/scripts/step10_cardiomyocyte_outliers/plot_cardio_top1_outlier_component_profiles.py` |
| HLCA UMAP and overlap heatmap | `pipeline/step15_manuscript_figures/scripts/step12_hlca_leiden_consensus/make_hlca_newp_four_panel_umap_heatmap.py` |
| HLCA elastic-net component panel | `bash pipeline/step13_hlca_multiclass_enet/plot_step13_hlca_multiclass_enet_panel.sh` |
| HLCA unknown-cell transfer panel | `bash pipeline/step14_hlca_unknown_transfer/plot_step14_transfer_figures.sh` |

## Large Files

GitHub contains code, small input snapshots, compact result summaries, and
figure-support files. Large external datasets, model caches, and generated
matrices are not tracked. They are either downloaded from the public sources
listed in `external_artifacts/` or regenerated by running the steps above.

Before committing new files, check that no staged file is larger than 20 MB:

```bash
git diff --cached --name-only -z | while IFS= read -r -d '' f; do
  bytes=$(git cat-file -s ":$f")
  if [ "$bytes" -gt 20971520 ]; then
    printf '%s\t%s\n' "$bytes" "$f"
  fi
done
```

The command should print nothing.

## Tests

Run:

```bash
python -m pytest tests
```
