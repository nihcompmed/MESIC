# Step15: Manuscript Figure Plotting

Step15 is a figure rendering and provenance-audit layer. It does not fit
models, cluster cells, project embeddings, transfer labels, or create new
scientific results. The reader-facing plotting notebooks live in
`figure_plotting/notebooks/`; their compact input tables live in
`figure_plotting/data/`; rendered files are written to the top-level `figure/`
directory.

The old Step15 analysis-style scripts are not part of this contract. This step
uses `figure_plotting` plus explicit upstream bridges from Steps 07, 08, 10,
12, 13, and 14.

## Commands

Plot from the prepared `figure_plotting/data/` inputs and write a Step15 audit:

```bash
bash pipeline/step15_manuscript_figures/run_step15_manuscript_figures.sh
```

Audit only, without executing notebooks:

```bash
RUN_NOTEBOOKS=0 bash pipeline/step15_manuscript_figures/run_step15_manuscript_figures.sh
```

After running Steps 00-14, refresh/validate all available upstream plotting
bridges before rendering:

```bash
REFRESH_PLOTTING_DATA=1 REQUIRE_UPSTREAM_SOURCE_INPUTS=1 \
  bash pipeline/step15_manuscript_figures/run_step15_manuscript_figures.sh
```

`REFRESH_PLOTTING_DATA=1` runs the Figure 2, 3, 4, 5, 6, and 7 bridge scripts
before the notebooks. `REQUIRE_UPSTREAM_SOURCE_INPUTS=1` makes the Step15 audit
fail if upstream bridge inputs are absent and also defaults
`FIGURE5_REBUILD_FROM_UPSTREAM=1`, so Figure 5 is rebuilt from Step12h UMAP and
the auxiliary Step12 spectral labels. Leave it at `0` when only plotting from
the prepared compact tables supplied in `figure_plotting/data/`.

For Figure 5 panel B, the lightweight validation bridge can make the spectral
check mandatory after rerunning the auxiliary spectral branch or copying the
historical Task009 final-label file into the documented results path:

```bash
FIGURE5_REQUIRE_SPECTRAL_PROVENANCE=1 REFRESH_PLOTTING_DATA=1 \
  bash pipeline/step15_manuscript_figures/run_step15_manuscript_figures.sh
```

Use `FIGURE5_SPECTRAL_NN30_FINAL_LABELS=/path/to/final_consensus_labels__spectral_nn30_k06_exact6__threshold_0p95.tsv`
to point either Figure 5 bridge at a generated/restored file outside the
default results path. Use `FIGURE5_UMAP_SOURCE=/path/to/umap.npz` and
`FIGURE5_ANNOTATION_SOURCE_NPZ=/path/to/annotation.npz` when restoring trusted
generated artifacts outside their default paths.

## Outputs

Audit outputs:

```text
results/step15_manuscript_figures/figure_plotting_contract_audit.json
results/step15_manuscript_figures/figure_plotting_input_inventory.tsv
results/step15_manuscript_figures/manuscript_figure_inventory.tsv
results/step15_manuscript_figures/executed_notebooks/
```

Rendered figure outputs:

```text
figure/Figure_1.*
figure/Figure_2.*
figure/Figure_3.*
figure/Figure_4.*
figure/Figure_5.*
figure/Figure_6.*
figure/Figure_7.*
```

The `figure/` files are local render products. Their bytes can differ across
Matplotlib, Pillow, font, PDF backend, libjpeg/libtiff, and operating-system
versions even when the plotted values are unchanged. The audit target is the
plotting-input tables and their upstream bridge scripts.

## Figure Contracts

| Figure | Active plotting path | Upstream connection | Status |
|---|---|---|---|
| Figure 1 | Static workflow source in `results/step15_manuscript_figures/workflow260825_editable_source.pptx` | Manual schematic | Manual, not code-generated |
| Figure 2 | `figure_plotting/notebooks/figure2_gene_type_confusion_matrices.ipynb` | `pipeline/step07_gene_class_prediction/scripts/export_figure2_gene_type_confusion_matrices.py` reads Step07 XGBoost held-out predictions | Direct Step07 bridge |
| Figure 3 | `figure_plotting/notebooks/figure3_component_annotation_cards_9x5.ipynb` | `pipeline/step08_annotation_enrichment/scripts/export_figure3_component_cards_9x5_plotting_table.py` reads Step08 component-card table | Direct Step08 bridge |
| Figure 4 | `figure_plotting/notebooks/figure4_hcm_outliers_hcm_subset_components.ipynb` | `figure_plotting/scripts/figure4_hcm_outliers_hcm_subset_components_from_step10.py` reads Step10 Mahalanobis and elastic-net outputs | Direct Step10 bridge |
| Figure 5 | `figure_plotting/notebooks/figure5_hlca_umap_consensus_spectral_annlevel2_heatmap.ipynb` | `figure_plotting/scripts/figure5_hlca_umap_inputs_from_step12.py` validates checked-in inputs; `figure_plotting/scripts/figure5_hlca_umap_inputs_from_upstream.py` rebuilds inputs from Step12 Leiden, Step12h UMAP, Step12 spectral, and Step09 HLCA annotations | Direct bridge when upstream source inputs exist |
| Figure 6 | `figure_plotting/notebooks/figure6_hlca_enet_component_weights_3x2.ipynb` | `pipeline/step13_hlca_multiclass_enet/scripts/export_figure6_hlca_enet_weights.py` reads Step13 coefficients | Direct Step13 bridge |
| Figure 7 | `figure_plotting/notebooks/figure7_hlca_unknown_transfer_composition.ipynb` | Step14d generates the joined transfer ledger and reference-label ledger; `pipeline/step14_hlca_unknown_transfer/scripts/export_figure7_hlca_unknown_transfer_composition.py` converts them to plotting tables | Direct Step14 bridge |

## Figure 5 Boundary

Figure 5 now has two explicit paths. The lightweight bridge validates the
checked-in compact plotting inputs against Step12 Leiden labels and, when the
auxiliary spectral final-label file is present, against Step12 spectral labels.

The full source bridge rebuilds the notebook input tables from upstream files:

```bash
bash pipeline/step12_hlca_leiden_consensus/run_step12h_hlca_umap.sh
python figure_plotting/scripts/figure5_hlca_umap_inputs_from_upstream.py
```

Inputs required by the full bridge:

```text
results/step12_hlca_leiden_consensus/consensus/final_labels/final_consensus_labels_threshold_0p95.tsv
results/step12_hlca_leiden_consensus/umap/newP_corefiltered_z49_umap_nn40_min0p1_seed2023_consensus95.npz
results/step12_hlca_spectral_consensus/consensus/final_labels/final_consensus_labels__spectral_nn30_k06_exact6__threshold_0p95.tsv
external_artifacts/hlca_banovich_kropski/banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz
figure_plotting/data/figure5_hlca_ann_level_2_color_key.tsv
```

The color key is a tracked plotting-design input. The UMAP and spectral
branches are seeded but not byte-stable across package/runtime versions; full
reruns should be compared at the label/table contract level and visually for
UMAP layout, not by rendered image hash.

## Notebook Execution

The Step15 wrapper runs:

```text
figure_plotting/notebooks/figure2_gene_type_confusion_matrices.ipynb
figure_plotting/notebooks/figure3_component_annotation_cards_9x5.ipynb
figure_plotting/notebooks/figure4_hcm_outliers_hcm_subset_components.ipynb
figure_plotting/notebooks/figure5_hlca_umap_consensus_spectral_annlevel2_heatmap.ipynb
figure_plotting/notebooks/figure6_hlca_enet_component_weights_3x2.ipynb
figure_plotting/notebooks/figure7_hlca_unknown_transfer_composition.ipynb
```

Executed notebook copies are written under
`results/step15_manuscript_figures/executed_notebooks/`. The source notebooks
are not modified by the runner.
