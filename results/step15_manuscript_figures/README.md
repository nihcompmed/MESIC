# Step15 Results

This folder contains manuscript-facing figure support and workflow assets.

Tracked support files:

- `manuscript_figure_inventory.tsv`
- `workflow260825.pdf`
- `workflow260825_editable_source.pptx`
- `figure_support/component_short_labels_for_manuscript_figures.tsv`
- `figure_support/nn40_r0p275_consensus95_by_ann_level_2_counts_top9.tsv`
- `figure_support/nn40_r0p275_consensus95_by_ann_level_2_counts_full.tsv`
- `figure_support/hlca_ann_level_2_color_key.tsv`
- `figure_support/leiden_spectral_consensus_joined_labels_umap.tsv.gz`

The 2.8 MB joined UMAP table is intentionally tracked as figure-support data:
without it, the final HLCA four-panel figure would depend on an un-migrated
historical spectral-consensus task. Rendered figures under `figures/` are
generated locally and ignored by Git.
