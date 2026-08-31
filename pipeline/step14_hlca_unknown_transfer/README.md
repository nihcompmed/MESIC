# Step14: HLCA Unknown-Cell Transfer

This step asks whether full-HLCA cells left as `ann_level_2 == Unknown` can be
placed by local neighbors in the Step12 semantic cluster reference.

Inputs and parameters:

- query cells: 53,331 full-HLCA cells with `cell_type == unknown` and
  `ann_level_2 == Unknown`
- semantic reference: the Step09 Banovich/Kropski core-filtered 49D GeneSPAR Z
  matrix and Step12 `0.95` consensus labels
- expression comparator: 30D HLCA `X_scanvi_emb`
- transfer rule: Euclidean 50-nearest-neighbor voting
- confidence rule: uncertainty threshold `0.2`, equivalent to top-label vote
  fraction at least `0.8`

Run order:

```bash
bash pipeline/step14_hlca_unknown_transfer/run_step14a_prepare_query_cache.sh
bash pipeline/step14_hlca_unknown_transfer/run_step14b_cache_reference_scanvi.sh
bash pipeline/step14_hlca_unknown_transfer/run_step14c_scanvi_annlevel2_transfer.sh
bash pipeline/step14_hlca_unknown_transfer/run_step14d_newp_transfer_and_compare.sh
```

Plot Step14 figures:

```bash
bash pipeline/step14_hlca_unknown_transfer/plot_step14_transfer_figures.sh
```

The full-HLCA and HLCA-core H5AD files are not uploaded. Their expected local
paths and source websites are documented in
`external_artifacts/step14_hlca_unknown_transfer.json`.
