# Step06 Results

This folder contains component core-gene tables derived from the selected MESIC
basis.

Tracked outputs:

```text
selected_component_iterpr_gene_sets_simple.tsv
selected_component_iterpr_gene_sets_simple.gmt
selected_component_core_gene_summary.tsv
selected_component_core_genes_long.tsv
selected_component_core_genes_wide.tsv
selected_component_core_genes_top20_preview.tsv
selected_n21788_modeled_gene_background.txt
step06_component_core_genes_metadata.json
expected_outputs.json
```

The wide table is a core-only convenience view with columns `C01` through
`C50`, rank-aligned by descending absolute component score and padded with
empty cells for smaller component cores.

Local generated outputs that are ignored by Git:

```text
k50_ls1_seed021_random_normalized_component_iterpr_gene_sets_simple.tsv
k50_ls1_seed021_random_normalized_component_iterpr_gene_sets_simple.gmt
```

The ignored fit-specific files duplicate the simple TSV/GMT outputs.
