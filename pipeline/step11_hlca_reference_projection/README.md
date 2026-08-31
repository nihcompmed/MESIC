# Step11: HLCA Reference Projection And Graph Precompute

Step11 prepares the Banovich/Kropski HLCA reference object used by the later
Leiden-consensus analysis. It consumes the core-filtered HLCA matrix produced by
Step09, validates the reference handoff, and precomputes reusable KNN and
Leiden graph caches for Step12.

Step11 does not redownload the HLCA atlas, does not refit the GeneSPAR basis,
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

If this NPZ is absent, rerun the Step09 HLCA wrapper first:

```bash
bash pipeline/step09_expression_projection/run_hlca_banovich_kropski_projection.sh
```

## Step11d: Precompute KNN And Leiden Graph Caches

Run the full precompute on a machine with enough memory and CPU time:

```bash
bash pipeline/step11_hlca_reference_projection/run_step11_precompute_graphs.sh
```

Default graph settings:

```text
n_neighbors = 10,15,20,30,40,60
metric = euclidean
edge weight = exp(-distance / median_neighbor_distance)
sample = full 121894 cells
```

Outputs are written under:

```text
results/step11_hlca_reference_projection/precompute/
```

The expected full-cache filenames are:

```text
knn_neighbors_maxnn60_euclidean_nfull.npz
leiden_affinity_nn10_euclidean_nfull.npz
leiden_affinity_nn15_euclidean_nfull.npz
leiden_affinity_nn20_euclidean_nfull.npz
leiden_affinity_nn30_euclidean_nfull.npz
leiden_affinity_nn40_euclidean_nfull.npz
leiden_affinity_nn60_euclidean_nfull.npz
leiden_igraph_edges_nn10_euclidean_nfull.npz
leiden_igraph_edges_nn15_euclidean_nfull.npz
leiden_igraph_edges_nn20_euclidean_nfull.npz
leiden_igraph_edges_nn30_euclidean_nfull.npz
leiden_igraph_edges_nn40_euclidean_nfull.npz
leiden_igraph_edges_nn60_euclidean_nfull.npz
summary/leiden_precompute_summary_nfull.tsv
summary/run_summary_nfull.json
```

These files are generated artifacts and are ignored by Git.

## Smoke Test

For a small local sanity check:

```bash
PRECOMPUTE_SAMPLE_N=1000 N_NEIGHBORS_VALUES=10,20 \
bash pipeline/step11_hlca_reference_projection/run_step11_precompute_graphs.sh
```

This creates `n1000` cache files in the same ignored precompute directory.

## Biowulf Run

After Step09 has produced the HLCA reference NPZ on Biowulf:

```bash
cd /path/to/GeneSPAR
bash pipeline/step11_hlca_reference_projection/submit_step11_precompute_graphs.sh
```

The wrapper uses `swarm` and writes the same result paths as the local command.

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
