# Step13 Results

This folder contains the compact result bundle for the final HLCA multinomial
elastic-net cluster-interpretation run.

Final primary model:

- selection: `within_0p5pp_sparse`
- `C=0.007`, `l1_ratio=1.0`
- held-out balanced accuracy: `0.9850758358513524`
- held-out macro F1: `0.971248333484642`
- final all-cell refit nonzero coefficients: `114`

The maximum-balanced-accuracy model and two sparse alternatives are retained in
the same tables for audit. Per-cell held-out prediction TSVs and rendered
figures are regenerated locally and ignored by Git.
