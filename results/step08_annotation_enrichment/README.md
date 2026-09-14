# Step08 Results

This folder contains the current GO/Reactome/RNAcentral annotation-enrichment
layer for the selected seed021 Step06 component cores.

Tracked outputs:

```text
component_theme_enrichment_all_terms.tsv
component_theme_summary.tsv
component_gene_theme_ledger.tsv
component_label_summary.tsv
component_card_display_table.tsv
component_card_theme_gene_summary_texts_long.tsv
component_go_reactome_rnacentral_theme_coverage_summary.tsv
component_annotation_coverage.tsv
unresolved_component_diagnostics.tsv
component_summary_text_phrase_enrichment.tsv
component_summary_text_phrase_audit.tsv
resolved_component_summary_text_phrase_classification.tsv
run_metadata.json
step08_wrapper_metadata.json
expected_outputs.json
```

Canonical enrichment design:

```text
n_background_genes = 21788
n_components = 50
n_core_gene_rows = 4412
n_unique_core_genes = 4165
n_gene_sets_input = 14399
n_gene_sets_tested_after_background_and_size_filter = 13029
n_unresolved_components = 8
q_threshold = 0.05
q_filter = component
min_overlap = 2
min_term_size = 5
max_GO_Reactome_term_size = 500
max_RNAcentral_term_size = 2500
```

The phrase audit classifies the 42 resolved components as:

```text
real_bio_word = 28
boilerplate_or_name_template = 8
mid_way = 6
```

This result should be interpreted as database/text-supported component
annotation, not as proof that the corresponding semantic axes are biological
pathways.
