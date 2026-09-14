# Step11: HLCA Reference Projection And Graph Precompute

Step11 prepares the Banovich/Kropski HLCA reference object used by the later
Leiden-consensus analysis. It consumes the core-filtered HLCA matrix produced by
Step09, validates the reference handoff, and precomputes reusable KNN and
Leiden graph caches for Step12.

Step11 does not redownload the HLCA atlas, does not refit the MESIC basis,
does not run the Leiden seed sweep, and does not choose consensus labels.

## Inputs

Generated Step09 HLCA reference matrix:

```text
results/step09_expression_projection/hlca_banovich_kropski/banovich_newP_corefiltered_for_leiden_precompute.npz
```

This file is intentionally ignored by Git. It is recreated by Step09 from the
prepared Banovich/Kropski HLCA CSR matrix documented in:

```text
external_artifacts/step09_expression_projection.json
```

The `banovich_newP_corefiltered_for_leiden_precompute.npz` filename is retained
as a historical generated-output name. It is not a new method name.

Tracked Step09 audit inputs:

```text
results/step09_expression_projection/hlca_banovich_kropski/hlca_banovich_kropski_seed021_corefiltered_projection_summary.json
results/step09_expression_projection/hlca_banovich_kropski/hlca_banovich_kropski_seed021_corefiltered_component_core_overlap.tsv
results/step09_expression_projection/hlca_banovich_kropski/hlca_banovich_kropski_seed021_corefiltered_matched_genes.tsv
```

## Step11a: Validate The Reference Handoff

Run:

```bash
bash pipeline/step11_hlca_reference_projection/run_step11_audit.sh
```

The current reference matrix facts are:

```text
cells = 121894
matched expression genes = 17522
source components = 50
retained components = 49
dropped zero-core-overlap component = C25
matrix key used for graphs = X_leiden
```

The audit is written to:

```text
results/step11_hlca_reference_projection/hlca_reference_matrix_audit.json
```

## Step11b: Enforce The Component Filter

The zero-core-overlap component was removed in Step09 before writing the HLCA
reference matrix. Step11 enforces that the input NPZ contains the retained and
dropped component metadata and that the dropped component is C25.

This matters because the older unfiltered HLCA exploratory objects used all 50
axes. Those objects should not be used for the final Leiden-consensus branch.

## Step11c: Define The Reference `X_leiden` Matrix

Step11 uses the standardized Step09 `X_leiden` array, not the unstandardized
`Z_cell` array, for graph construction.

Current shape:

```text
X_leiden = 121894 x 49 float32
```

Required reference NPZ arrays:

```text
X_leiden: standardized Step09 Z matrix used for graphs, shape 121894 x 49
Z_cell: unstandardized Step09 projection matrix, shape 121894 x 49
cell_ids: Banovich/Kropski HLCA cell identifiers, length 121894
matched_genes: exact matched expression genes, length 17522
source_n_components: scalar 50
retained_n_components: scalar 49
dropped_component_1based: [25]
kept_component_1based: [1..24,26..50]
z_standardize_mean: Step09 per-component means, length 49
z_standardize_sd: Step09 per-component standard deviations, length 49
```

If this NPZ is absent, rerun the Step09 HLCA wrapper first:

```bash
bash pipeline/step09_expression_projection/run_hlca_banovich_kropski_projection.sh
```

## Reviewer Cache Choices

The convenience wrapper is audit-only unless precompute is explicitly enabled:

```bash
bash pipeline/step11_hlca_reference_projection/run_step11_hlca_reference_projection.sh
```

That command writes/validates the Step11 reference audit and then stops. It does
not create the KNN/Leiden graph caches needed by Step12.

For a full Step00-to-Step12 regeneration, run Step11 with:

```bash
RUN_PRECOMPUTE=1 bash pipeline/step11_hlca_reference_projection/run_step11_hlca_reference_projection.sh
```

or submit the precompute job on Biowulf:

```bash
bash pipeline/step11_hlca_reference_projection/submit_step11_precompute_graphs.sh
```

Those commands create the default Step12 cache directory:

```text
results/step11_hlca_reference_projection/precompute/
```

If the graph caches are restored from a previous trusted run instead of
regenerated, place them at that default directory or set Step12
`LEIDEN_PRECOMPUTE_DIR=/path/to/precompute`. Restored caches should be
validated before Step12:

```bash
python pipeline/step11_hlca_reference_projection/scripts/check_step11_hlca_reference_projection.py --check-precompute --sample-tag nfull
```

## Step11d: Precompute KNN And Leiden Graph Caches

Run the full precompute on a machine with enough memory and CPU time:

```bash
bash pipeline/step11_hlca_reference_projection/run_step11_precompute_graphs.sh
```

Default graph settings:

```text
n_neighbors = 10,15,20,30,40
metric = euclidean
edge weight = exp(-distance / median_neighbor_distance)
sample = full 121894 cells
```

Clean-shell threading defaults in `run_step11_precompute_graphs.sh`:

```text
STEP11_THREADS = 16
N_JOBS = 16
LOKY_MAX_CPU_COUNT = 16
OMP_NUM_THREADS = 1
MKL_NUM_THREADS = 1
OPENBLAS_NUM_THREADS = 1
```

`N_JOBS` is passed to scikit-learn `NearestNeighbors`. The BLAS/OpenMP caps are
set to 1 to avoid multiplying thread counts inside the 16-way neighbor search.
However, the historical Biowulf setup commonly exported `OMP_NUM_THREADS=4`
before step wrappers were run. Because this wrapper uses
`${OMP_NUM_THREADS:-1}`, it preserves that preexisting value. Under that
historical setup, the expected Step11 threading was:

```text
STEP11_THREADS = 16
N_JOBS = 16
LOKY_MAX_CPU_COUNT = 16
OMP_NUM_THREADS = 4
MKL_NUM_THREADS = 1
OPENBLAS_NUM_THREADS = 1
```

The `threading` block in `summary/run_summary_*.json` is the authoritative
record for a generated precompute run.

Outputs are written under:

```text
results/step11_hlca_reference_projection/precompute/
```

The expected full-cache filenames are:

```text
knn_neighbors_maxnn40_euclidean_nfull.npz
leiden_affinity_nn10_euclidean_nfull.npz
leiden_affinity_nn15_euclidean_nfull.npz
leiden_affinity_nn20_euclidean_nfull.npz
leiden_affinity_nn30_euclidean_nfull.npz
leiden_affinity_nn40_euclidean_nfull.npz
leiden_igraph_edges_nn10_euclidean_nfull.npz
leiden_igraph_edges_nn15_euclidean_nfull.npz
leiden_igraph_edges_nn20_euclidean_nfull.npz
leiden_igraph_edges_nn30_euclidean_nfull.npz
leiden_igraph_edges_nn40_euclidean_nfull.npz
summary/leiden_precompute_summary_nfull.tsv
summary/run_summary_nfull.json
```

These files are generated artifacts and are ignored by Git.

Precompute output schema:

```text
knn_neighbors_maxnn*_*.npz:
  indices, distances, cell_ids, row_index_in_full_z, row_index_in_full_z49,
  n_full_cells, n_cells, n_features, max_n_neighbors, metric

leiden_affinity_nn*_*.npz:
  SciPy CSR sparse matrix with shape n_cells x n_cells and float32 weights

leiden_igraph_edges_nn*_*.npz:
  edges, weights, cell_ids, row_index_in_full_z, row_index_in_full_z49,
  n_vertices, metadata_json

summary/leiden_precompute_summary_*.tsv:
  n_neighbors, n_vertices, n_edges_undirected, median_neighbor_distance,
  seconds, affinity_npz, igraph_edges_npz, reused

summary/run_summary_*.json:
  step, operation, sample_tag, n_cells, n_full_cells, n_features,
  n_neighbors_values, metric, weight_mode, neighbor_cache, threading, outputs,
  input
```

## Smoke Test

For a small local sanity check:

```bash
PRECOMPUTE_SAMPLE_N=1000 N_NEIGHBORS_VALUES=10,20 \
bash pipeline/step11_hlca_reference_projection/run_step11_precompute_graphs.sh
```

This creates `n1000` cache files in the same ignored precompute directory.
Validate those smoke caches with:

```bash
python pipeline/step11_hlca_reference_projection/scripts/check_step11_hlca_reference_projection.py --check-precompute --sample-tag n1000
```

## Biowulf Run

After Step09 has produced the HLCA reference NPZ on Biowulf:

```bash
cd /path/to/MESIC
bash pipeline/step11_hlca_reference_projection/submit_step11_precompute_graphs.sh
```

The wrapper writes
`pipeline/step11_hlca_reference_projection/step11_hlca_reference_precompute.swarm`
and submits it with `swarm`. Default resources are 48 GB, 16 threads, 6 hours,
and the `norm` partition. Override `SWARM_GB`, `SWARM_THREADS`,
`SWARM_WALLTIME`, `SWARM_PARTITION`, `LOG_DIR`, or `SWARM_FILE` only when the
target cluster requires it. The job writes the same result paths as the local
command.

## Validation

Validate the tracked Step11 audit bundle:

```bash
python pipeline/step11_hlca_reference_projection/scripts/check_step11_hlca_reference_projection.py
```

Also validate the ignored Step09 reference NPZ if it is present locally:

```bash
python pipeline/step11_hlca_reference_projection/scripts/check_step11_hlca_reference_projection.py --check-reference-npz
```

After graph precompute finishes, validate generated caches:

```bash
python pipeline/step11_hlca_reference_projection/scripts/check_step11_hlca_reference_projection.py --check-precompute --sample-tag nfull
```

The precompute validation opens the generated NPZ files and checks their array
schemas, dimensions, graph metadata, sample tag, matrix key, retained-component
count, and dropped-component metadata.
