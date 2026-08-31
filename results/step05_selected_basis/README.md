# Step05 Results

This folder contains the canonical selected seed021 RossPCA basis and compact
provenance tables.

Tracked outputs:

```text
genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz
selected_basis_metadata.json
selected_basis_model_selection_row.tsv
selected_basis_upper_left_distance_audit.tsv
selected_component_summary.tsv
selected_lambda_sweep_metrics.json
selected_lambda_sweep_metrics.tsv
selected_metadata.json
expected_outputs.json
```

Local generated outputs that are ignored by Git:

```text
k50_ls1_seed021_random_normalized_pubmedbert_ross_p.npz
selected_time_v.txt
```

The ignored exact-tag NPZ is byte-identical to the canonical NPZ. It is useful
locally for tracing the source fit but redundant for the GitHub release.

Canonical selected fit:

```text
k50_ls1_seed021_random_normalized
lambda_score = 1.0
lambda_ortho = 0.1
seed = 21
median_core_size = 18.0
median_energy_retained = 0.05057649003181808
```
