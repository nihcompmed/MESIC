# Step06: Component Core Genes

Step06 derives fixed-point participation-ratio core genes for each of the 50
selected seed021 RossPCA components.

## Inputs

Canonical selected basis from Step05:

```text
results/step05_selected_basis/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz
```

Generated Step01 embedding input TSV:

```text
results/step01_ncbi_summary_texts/
  n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv
```

Step05 component summary used for validation:

```text
results/step05_selected_basis/selected_component_summary.tsv
```

## Method

For each selected `P` component:

1. square the component scores;
2. sort genes by descending absolute score, using a stable sort so exact ties
   retain the Step01 gene order;
3. initialize `k` as the rounded dense participation ratio;
4. iterate `k <- round(PR(top-k squared scores))` until `k` stops changing;
5. export the top-`k` genes as that component's core.

The output gene cores therefore depend only on the selected Step05 `P` matrix
and the Step01 gene order. Step06 does not refit RossPCA.

## Run

From the repository root:

```bash
python pipeline/step06_component_core_genes/scripts/export_selected_component_core_genes.py
python pipeline/step06_component_core_genes/scripts/check_component_core_genes.py
```

## Outputs

Canonical tracked outputs are written to:

```text
results/step06_component_core_genes/
```

Key files:

```text
selected_component_iterpr_gene_sets_simple.tsv
selected_component_iterpr_gene_sets_simple.gmt
selected_component_core_gene_summary.tsv
selected_component_core_genes_long.tsv
selected_component_core_genes_top20_preview.tsv
selected_n21788_modeled_gene_background.txt
step06_component_core_genes_metadata.json
expected_outputs.json
```

The exporter also writes fit-specific alias files named with the selected fit
tag. They are byte-identical to the canonical simple TSV/GMT and are ignored by
Git because they add no information.
