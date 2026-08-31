# Step11 Results

This folder contains the compact tracked audit for the Banovich/Kropski HLCA
reference matrix and graph-precompute specification.

Tracked outputs:

```text
hlca_reference_matrix_audit.json
expected_outputs.json
```

Generated but ignored local/HPC outputs:

```text
precompute/
```

The ignored precompute folder is expected to contain the full-cell KNN cache,
Leiden affinity matrices, igraph edge caches, and summary files after Step11d
is run.

Key current values:

```text
cells = 121894
matched expression genes = 17522
source components = 50
retained components = 49
dropped component = C25
graph matrix key = X_leiden
precompute neighbors = 10,15,20,30,40,60
metric = euclidean
weight mode = exp_distance_median_scale
```
