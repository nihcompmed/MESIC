# Step13 Results

This folder contains the compact result bundle for the HLCA multinomial
elastic-net cluster-interpretation run.

Tracked outputs include CV summaries, selected-model summaries, held-out test
metrics, coefficient tables, and interpretation notes. Per-cell held-out
prediction TSVs and rendered figures are regenerated locally and ignored by Git.

The reviewer-facing contract is documented in
`pipeline/step13_hlca_multiclass_enet/README.md` and checked with
`bash pipeline/step13_hlca_multiclass_enet/run_step13_check.sh`. The historical
`expected_outputs.json` file is a checksum aid for this compact bundle, not the
source of the method definition.
