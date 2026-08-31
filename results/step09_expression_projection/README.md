# Step09 Results

This folder contains compact audit outputs for projecting cell-level expression
matrices into the selected seed021 GeneSPAR P basis.

Tracked outputs:

```text
cardiomyocyte/cardiomyocyte_seed021_matched_genes.tsv
cardiomyocyte/cardiomyocyte_seed021_component_core_overlap.tsv
cardiomyocyte/cardiomyocyte_seed021_projection_summary.json
hlca_banovich_kropski/hlca_banovich_kropski_seed021_corefiltered_matched_genes.tsv
hlca_banovich_kropski/hlca_banovich_kropski_seed021_corefiltered_component_core_overlap.tsv
hlca_banovich_kropski/hlca_banovich_kropski_seed021_corefiltered_projection_summary.json
expected_outputs.json
```

Generated but ignored local matrices:

```text
cardiomyocyte/z_cell_k50_ls1_seed021.npz
hlca_banovich_kropski/banovich_newP_corefiltered_for_leiden_precompute.npz
```

Observed target summaries:

```text
cardiomyocyte: 15846 cells, 36601 input genes, 18558 matched P genes, 50 retained axes
HLCA Banovich/Kropski: 121894 cells, 17522 input genes, 17522 matched P genes, C25 dropped, 49 retained axes
```

Both datasets have zero matched core-gene overlap for C25. Step09 keeps C25 for
the cardiomyocyte projection and drops it for the prepared HLCA matrix because
that HLCA matrix is the input to the downstream core-filtered Leiden analysis.

Source websites for the large untracked inputs are documented in:

```text
external_artifacts/README.md
external_artifacts/step09_expression_projection.json
```
