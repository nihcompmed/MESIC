# Step12: HLCA Leiden Sweep And Consensus

Step12 runs the Banovich/Kropski HLCA Leiden robustness sweep on the Step11
core-filtered reference graph caches and derives consensus labels. The
underlying reference matrix contains 49 retained axes because Step09 dropped
zero-core-overlap component C25 before writing the HLCA handoff NPZ; Step11
validates that handoff and builds the graph caches used here.

This step does not remake the selected basis and does not download the HLCA
expression object.

## Inputs

Generated Step11 graph caches:

```text
results/step11_hlca_reference_projection/precompute/
```

Those files are ignored by Git. They are recreated from the Step09 HLCA
reference NPZ by:

```bash
bash pipeline/step11_hlca_reference_projection/run_step11_precompute_graphs.sh
```

Tracked Step11 reference audit:

```text
results/step11_hlca_reference_projection/hlca_reference_matrix_audit.json
```

Step12 expects:

```text
n_cells = 121894
retained components = 49
dropped component = C25
graph matrix key = X_leiden
graph metric = euclidean
graph weight mode = exp_distance_median_scale
```

Step12e can optionally read this prepared HLCA metadata artifact when writing
row-level final label tables:

```text
external_artifacts/hlca_banovich_kropski/banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz
```

That NPZ is the Step09-prepared Banovich/Kropski HLCA CSR artifact documented
in `external_artifacts/step09_expression_projection.json`. In Step12 it is
used only to copy cell IDs and annotation columns into exported label tables;
it does not affect Leiden clustering, pairwise ARI, medoid choice, or consensus
votes. The default `METADATA_NPZ` is empty so row-level label exports have a
minimal, location-independent schema. Setting `METADATA_NPZ` or
`Z49_METADATA_TSV` intentionally enriches those row-level tables and changes
their file hashes.

## Runtime, Threading, And Cache Reuse

Step12 is CPU-oriented. It does not use JAX or GPU kernels directly, although
device or package differences can enter through upstream Step09 and Step11
artifacts.

Clean-shell defaults from `step12_env.sh`:

```text
Step12a swarm threads = 2
Step12d exact-ARI swarm threads = 1
Step12e consensus swarm threads = 1
LOKY_MAX_CPU_COUNT = 1
OMP_NUM_THREADS = 1
MKL_NUM_THREADS = 1
OPENBLAS_NUM_THREADS = 1
```

If the historical Biowulf standard environment was sourced first, Step12
preserved the preexisting `OMP_NUM_THREADS=4` because `step12_env.sh` uses
`${OMP_NUM_THREADS:-1}`. In that launch mode the expected thread settings were:

```text
Step12a swarm threads = 2
Step12d exact-ARI swarm threads = 1
Step12e consensus swarm threads = 1
LOKY_MAX_CPU_COUNT = 1
OMP_NUM_THREADS = 4
MKL_NUM_THREADS = 1
OPENBLAS_NUM_THREADS = 1
```

Default `FORCE_RERUN=0` means generated Step12 files are reused when complete.
For a clean regeneration from Step11 graph caches, either start with an empty
Step12 result directory or set `FORCE_RERUN=1` for the heavy Step12a, Step12d,
and Step12e generating jobs. New generated metadata records thread and package
provenance; older complete generated outputs may lack that runtime block.

The root README records the whole-pipeline run-location table and the local and
Biowulf package-version snapshots. Step12 itself is driven by `numpy`,
`pandas`, `scipy`, `scikit-learn`, `igraph`, and `leidenalg`; JAX is not used
directly in Step12 but can affect the upstream Step09 matrix that Step11
consumes.

## Reviewer Rerun Choices

For a full Step00-to-Step12 regeneration, Step11 must produce the full
`nfull` graph caches before Step12a:

```bash
RUN_PRECOMPUTE=1 bash pipeline/step11_hlca_reference_projection/run_step11_hlca_reference_projection.sh
```

or, on Biowulf:

```bash
bash pipeline/step11_hlca_reference_projection/submit_step11_precompute_graphs.sh
```

Then run Step12 from those caches. Use `FORCE_RERUN=1` when the intent is a
clean recomputation rather than reuse of local generated outputs:

```bash
FORCE_RERUN=1 bash pipeline/step12_hlca_leiden_consensus/submit_step12a_leiden_sweep.sh
bash pipeline/step12_hlca_leiden_consensus/run_step12b_collect_sweep.sh
bash pipeline/step12_hlca_leiden_consensus/run_step12c_seed_outcomes.sh
FORCE_RERUN=1 bash pipeline/step12_hlca_leiden_consensus/submit_step12d_pairwise_ari.sh
bash pipeline/step12_hlca_leiden_consensus/run_step12d_collect_pairwise_ari.sh
FORCE_RERUN=1 bash pipeline/step12_hlca_leiden_consensus/submit_step12e_consensus.sh
bash pipeline/step12_hlca_leiden_consensus/run_step12f_collect_consensus.sh
```

If the Step11 caches are restored from a previous trusted run rather than
generated in the current run, point Step12 at them:

```bash
LEIDEN_PRECOMPUTE_DIR=/path/to/precompute \
bash pipeline/step12_hlca_leiden_consensus/submit_step12a_leiden_sweep.sh
```

The restored directory must contain the full-cache files:

```text
leiden_igraph_edges_nn10_euclidean_nfull.npz
leiden_igraph_edges_nn15_euclidean_nfull.npz
leiden_igraph_edges_nn20_euclidean_nfull.npz
leiden_igraph_edges_nn30_euclidean_nfull.npz
leiden_igraph_edges_nn40_euclidean_nfull.npz
```

If the goal is only to validate the compact checked-in Step12 summaries, run:

```bash
bash pipeline/step12_hlca_leiden_consensus/run_step12_check.sh
```

That validation-only path does not require the ignored Step11 graph caches or
ignored Step12 sweep directory. If ignored row-level Step12 outputs are present
locally, add `--check-generated`.

## Step12a: Sweep Leiden Settings

Generate the full grid:

```bash
bash pipeline/step12_hlca_leiden_consensus/run_step12a_make_sweep_grid.sh
```

Default grid:

```text
n_neighbors = 10,15,20,30,40
resolution = 0.02,0.04,0.06,0.08,0.10,0.125,0.15,0.175,0.20,0.225,0.25,0.275,0.30,0.35,0.40,0.45,0.50,0.60,0.70,0.80
seeds = 1..1000
total Leiden partitions = 100000
bundle size = 200
algorithm = leidenalg.RBConfigurationVertexPartition
```

Submit the sweep on Biowulf after Step11 precompute finishes:

```bash
bash pipeline/step12_hlca_leiden_consensus/submit_step12a_leiden_sweep.sh
```

Each run writes a partition NPZ, a cluster-count TSV, and a metadata JSON under:

```text
results/step12_hlca_leiden_consensus/sweep/
```

The sweep directory is a generated Biowulf-scale artifact and is ignored by Git.

Per-run output schema:

```text
partition NPZ:
  labels, row_index_in_full_z, row_index_in_full_z49, cell_ids,
  run_id, resolution, seed, n_neighbors

cluster-count TSV:
  run_id, method, resolution, seed, n_neighbors, cluster, n_cells, fraction

metadata JSON:
  run_id, method, algorithm, resolution, seed, n_neighbors, n_cells,
  n_clusters, cluster-size summaries, fit_seconds, graph_npz,
  graph_metadata_json, partition_npz, cluster_counts_tsv,
  threading, package_versions
```

## Step12b: Collect Sweep Catalog

After all Step12a swarm rows finish:

```bash
bash pipeline/step12_hlca_leiden_consensus/run_step12b_collect_sweep.sh
```

This collects:

```text
results/step12_hlca_leiden_consensus/sweep/summary/leiden_partition_catalog.tsv
results/step12_hlca_leiden_consensus/sweep/summary/leiden_resolution_cluster_count_summary.tsv
results/step12_hlca_leiden_consensus/sweep/summary/completion_audit.tsv
```

These summary files are regenerated from the ignored partition metadata.

## Step12c: Summarize Seed Outcomes

Run:

```bash
bash pipeline/step12_hlca_leiden_consensus/run_step12c_seed_outcomes.sh
```

Tracked seed-outcome tables are:

```text
results/step12_hlca_leiden_consensus/seed_outcomes/tables/leiden_cluster_count_distribution_by_nn_resolution.tsv
results/step12_hlca_leiden_consensus/seed_outcomes/tables/leiden_modal_cluster_count_by_nn_resolution.tsv
results/step12_hlca_leiden_consensus/seed_outcomes/tables/leiden_recurrent_candidate_settings.tsv
results/step12_hlca_leiden_consensus/seed_outcomes/tables/leiden_cluster_count_stability_candidates_by_nn.tsv
```

The final `nn40/resolution=0.275` setting produced exactly six clusters in
983 of 1,000 seeds. The other 17 seeds at this setting produced five clusters.

Recurrent noncollapsed settings are settings whose modal cluster count appears
in more than 900 of 1,000 seeds:

| n_neighbors | resolution | modal k | seeds |
|---:|---:|---:|---:|
| 10 | 0.080 | 5 | 928/1000 |
| 10 | 0.100 | 5 | 963/1000 |
| 10 | 0.125 | 5 | 910/1000 |
| 10 | 0.225 | 6 | 913/1000 |
| 15 | 0.100 | 5 | 958/1000 |
| 15 | 0.125 | 5 | 992/1000 |
| 15 | 0.225 | 6 | 925/1000 |
| 15 | 0.250 | 6 | 919/1000 |
| 20 | 0.100 | 5 | 938/1000 |
| 20 | 0.125 | 5 | 978/1000 |
| 20 | 0.225 | 6 | 943/1000 |
| 20 | 0.250 | 6 | 962/1000 |
| 30 | 0.100 | 5 | 926/1000 |
| 30 | 0.125 | 5 | 972/1000 |
| 30 | 0.150 | 5 | 995/1000 |
| 30 | 0.225 | 6 | 904/1000 |
| 30 | 0.250 | 6 | 965/1000 |
| 30 | 0.275 | 6 | 970/1000 |
| 30 | 0.400 | 8 | 950/1000 |
| 40 | 0.100 | 5 | 901/1000 |
| 40 | 0.125 | 5 | 971/1000 |
| 40 | 0.150 | 5 | 997/1000 |
| 40 | 0.175 | 5 | 951/1000 |
| 40 | 0.250 | 6 | 952/1000 |
| 40 | 0.275 | 6 | 983/1000 |
| 40 | 0.400 | 8 | 924/1000 |
| 40 | 0.450 | 8 | 970/1000 |

## Step12d: Compute Exact Pairwise ARI For Candidate Settings

The exact-ARI scripts read the 27 recurrent candidate settings from
`LEIDEN_SETTING_SPECS` in `step12_env.sh`, write selected run tables under
`pairwise_ari/`, and submit pairwise ARI chunks for those settings.

Submit exact pairwise ARI:

```bash
bash pipeline/step12_hlca_leiden_consensus/submit_step12d_pairwise_ari.sh
```

Collect the pairwise summaries and optional survival plot:

```bash
bash pipeline/step12_hlca_leiden_consensus/run_step12d_collect_pairwise_ari.sh
```

The tracked exact-ARI summary is a compact historical subset with 10 comparison
rows, while `candidate_settings.tsv` records all 27 recurrent candidates. A
full Step12d rerun can regenerate a 27-candidate exact-ARI summary from the raw
sweep outputs and exact-ARI chunks. In the tracked rows,
`nn40_k6_r0p275_all` has the best fraction of seed pairs with ARI at least
0.95:

```text
nn30/r0.275 k6: 0.9097277277277277
nn40/r0.275 k6: 0.9530910910910911
```

## Step12e: Build Final Consensus

Submit the final consensus job:

```bash
bash pipeline/step12_hlca_leiden_consensus/submit_step12e_consensus.sh
```

Consensus method:

```text
1. select only exact-k6 partitions for nn40/resolution=0.275
2. compute exact all-pairs ARI among the 983 selected seeds
3. choose the medoid seed by highest mean ARI to all other selected seeds
4. align every seed's cluster IDs to the medoid by maximum overlap
5. compute per-cell consensus votes and confidence
6. write final labels at confidence thresholds 0.90 and 0.95
```

The final medoid seed is 493.

Consensus output schema:

```text
within-method ARI NPZ:
  ari, mean_ari_per_run, medoid_idx, medoid_seed, n_runs, n_cells

medoid scores TSV:
  setting_id, run_id, seed, mean_ari_to_other_runs, is_medoid

cluster-label mapping TSV:
  setting_id, run_id, seed, query_dense_code, query_original_label,
  matched_medoid_dense_code, matched_medoid_cluster

cell confidence TSV:
  cell_index, optional metadata columns when METADATA_NPZ or Z49_METADATA_TSV
  is set, setting_id, consensus_cluster, consensus_dense_code, consensus_confidence,
  medoid_cluster, medoid_dense_code, medoid_original_label, n_runs, vote_C*

final label TSV:
  cell_index, optional metadata columns when METADATA_NPZ or Z49_METADATA_TSV
  is set, leiden_consensus_cluster, leiden_consensus_confidence,
  leiden_final_label, medoid_cluster, medoid_seed, setting_id
```

Collect the final consensus tables:

```bash
bash pipeline/step12_hlca_leiden_consensus/run_step12f_collect_consensus.sh
```

## Step12f: Final Label Threshold

The current final paper branch uses the 0.95 confidence threshold:

```text
assigned cells = 117928
uncertain cells = 3966
total cells = 121894
```

Cluster sizes at threshold 0.95:

```text
C1 = 39728
C2 = 26839
C3 = 23677
C4 = 17730
C5 = 6794
C6 = 3160
uncertain = 3966
```

The 0.90 threshold is also retained as a sensitivity output but is not the
current final label set.

## Optional Figure Handoff

The Step12 scripts can generate diagnostic seed-outcome, pairwise-ARI survival,
UMAP, and annotation heatmap figures. These figure directories are ignored
until the final manuscript figure versions are selected.

The reviewer-facing Figure 5 handoff is under `figure_plotting/`, not Step15.
There are two bridges.

The lightweight validation bridge checks the current compact Figure 5 plotting
tables against the Step12 Leiden final labels:

```bash
python figure_plotting/scripts/figure5_hlca_umap_inputs_from_step12.py
```

That bridge validates that the Step12 0.95 final Leiden labels reproduce
Figure 5 panel A labels and the Leiden side of panel D after mapping `C1` to
`L1`, through `C6` to `L6`, with `uncertain` unchanged. It does not derive the
UMAP coordinates, spectral labels, or HLCA level-2 labels.

For full Figure 5 plotting-table regeneration, first compute the shared UMAP
from the Step09 `X_leiden` matrix:

```bash
bash pipeline/step12_hlca_leiden_consensus/run_step12h_hlca_umap.sh
```

Historical Figure 5 UMAP settings are:

```text
matrix = Step09 X_leiden
n_neighbors = 40
min_dist = 0.1
metric = euclidean
random_state = 2023
UMAP_THREADS = 4 in the wrapper
```

Then run the stricter Figure 5 source bridge after the auxiliary spectral
branch has produced its nn=30 threshold-0.95 final-label TSV:

```bash
python figure_plotting/scripts/figure5_hlca_umap_inputs_from_upstream.py
```

That source bridge reads Step12 Leiden labels, Step12h UMAP coordinates, the
Step12 auxiliary spectral consensus labels, and the Step09-prepared HLCA
annotation NPZ. It writes the three notebook input tables under
`figure_plotting/data/`. UMAP coordinates are seeded but not treated as
byte-identical across `umap-learn`, numba, BLAS/threading, CPU, or platform
versions.

Tracked compact figure inputs from this step include:

```text
results/step12_hlca_leiden_consensus/seed_outcomes/tables/
results/step12_hlca_leiden_consensus/pairwise_ari/summary/
results/step12_hlca_leiden_consensus/consensus/summary/
```

## Step12g: Annotation-Level Agreement

The final high-confidence Leiden labels are compared with all five HLCA
annotation levels after the Step12 consensus labels are fixed:

```bash
bash pipeline/step12_hlca_leiden_consensus/run_step12g_annlevel_agreement.sh
```

By default, Step12g reads:

```text
results/step12_hlca_leiden_consensus/consensus/final_labels/final_consensus_labels_threshold_0p95.tsv
external_artifacts/hlca_banovich_kropski/banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz
```

It joins the Step12 labels to the Step09-prepared HLCA annotation metadata by
`cell_index`, the preserved row order of the Banovich/Kropski reference object.
Step12g uses the annotation arrays only for descriptive agreement metrics; HLCA
annotations are not used to define the Leiden clusters or choose the consensus
setting.

This recomputes the ARI, AMI, and V-measure table under:

```text
results/step12_hlca_leiden_consensus/annlevel_agreement/
```

The detailed Step12g contract is in
`pipeline/step12_hlca_leiden_consensus/README_step12g_hlca_annlevel_agreement.md`.

## Validation

Validate the tracked Step12 bundle:

```bash
bash pipeline/step12_hlca_leiden_consensus/run_step12_check.sh
```

Also validate local generated outputs if the ignored per-cell outputs have been
materialized:

```bash
bash pipeline/step12_hlca_leiden_consensus/run_step12_check.sh --check-generated
```
