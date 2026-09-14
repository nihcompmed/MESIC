# Step05 Results

This is a local output directory. It may be empty in the repository release
before Step05 is run. In a post-run working copy, it contains the selected
MESIC basis and compact result tables generated from Step04.

Generated outputs:

```text
genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz
selected_basis_metadata.json
selected_basis_model_selection_row.tsv
selected_basis_upper_left_distance_audit.tsv
selected_component_summary.tsv
selected_lambda_sweep_metrics.json
selected_lambda_sweep_metrics.tsv
selected_metadata.json
k50_ls1_seed021_random_normalized_pubmedbert_ross_p.npz
selected_time_v.txt
```

The exact-tag NPZ is a duplicate of the canonical basis file. The durable
reviewer-facing contract for this step is documented in
`pipeline/step05_selected_basis/README.md`; do not treat pre-existing files
under `results/` as required shipped inputs.
