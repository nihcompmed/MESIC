# Step08: GO/Reactome/RNAcentral Annotation Enrichment

Step08 assigns reproducible external annotation themes to the Step06
fixed-point PR component cores. It is an annotation layer over the selected
seed021 component cores, not an independent proof that a semantic component is
a biological pathway.

This is Step08 in the paper-ordered repository. The local provenance folder
used the old execution order, where annotation enrichment came before the
gene-class benchmark.

## Inputs

Tracked Step06 component-core tables:

```text
results/step06_component_core_genes/selected_component_iterpr_gene_sets_simple.tsv
results/step06_component_core_genes/selected_component_core_genes_long.tsv
results/step06_component_core_genes/selected_n21788_modeled_gene_background.txt
```

Generated Step01 text table used only by the Step08b phrase audit:

```text
results/step01_ncbi_summary_texts/n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv
```

The Step01 table is regenerated locally by Step01 and ignored by Git.

Tracked external GMT snapshots:

```text
pipeline/step08_annotation_enrichment/external_gene_sets/go/go_bp_human_from_gaf.gmt
pipeline/step08_annotation_enrichment/external_gene_sets/go/go_mf_human_from_gaf.gmt
pipeline/step08_annotation_enrichment/external_gene_sets/go/go_cc_human_from_gaf.gmt
pipeline/step08_annotation_enrichment/external_gene_sets/reactome/ReactomePathways.gmt
pipeline/step08_annotation_enrichment/external_gene_sets/rnacentral/rnacentral_hgnc_joined_rna_gene_sets.gmt
```

These snapshots are included so the enrichment result does not depend on live
GO, Reactome, or RNAcentral updates.

## Step08a: Enrichment And Theme Collapse

Run from the repository root:

```bash
python pipeline/step08_annotation_enrichment/scripts/run_go_reactome_rnacentral_enrichment.py
```

Default parameters:

```text
min_overlap = 2
min_term_size = 5
max_GO_Reactome_term_size = 500
max_RNAcentral_term_size = 2500
q_threshold = 0.05
q_filter = component
term_cluster_jaccard = 0.50
term_cluster_overlap_coefficient = 0.70
max_themes_per_component = 0
```

Method summary: hypergeometric over-representation against the Step06 modeled
gene background, Benjamini-Hochberg correction, deterministic greedy collapse
of redundant enriched terms by overlap among component-core genes, and an
explicit unresolved bucket for core genes not covered by retained themes.

## Step08b: Summary-Text Phrase Audit

Run after Step08a:

```bash
python pipeline/step08_annotation_enrichment/scripts/audit_summary_text_phrase_enrichment.py
```

This audit checks whether resolved component labels are supported by recurring
content in the cleaned NCBI summary texts or are dominated by boilerplate/name
templates. The manual classification table is embedded in the script and is
intentionally conservative.

## Step08c: Optional Component-Card Figure

The card figure helper reads the Step08 tables and writes PNG/PDF cards under
`results/step08_annotation_enrichment/figures/` by default:

```bash
python pipeline/step08_annotation_enrichment/scripts/make_go_reactome_component_cards.py
```

Set `COMPONENT_CARD_FONT_DIR`, or `COMPONENT_CARD_REGULAR_FONT` and
`COMPONENT_CARD_BOLD_FONT`, if the default system font search cannot find
Liberation Sans, Arial, or DejaVu Sans.

## Validation

```bash
python pipeline/step08_annotation_enrichment/scripts/check_step08_enrichment.py
```

The checker validates tracked input/output checksums, core row counts,
component coverage, unresolved-component counts, and public metadata hygiene.

## Outputs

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
