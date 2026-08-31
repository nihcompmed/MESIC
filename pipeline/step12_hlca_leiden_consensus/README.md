# Step12: HLCA Leiden Sweep And Consensus

Step12 runs the Banovich/Kropski HLCA Leiden robustness sweep on the Step11
core-filtered reference graph caches and derives consensus labels. The graph
caches contain 49 retained axes after component C25 was excluded in Step11.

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

The tracked exact-ARI summary contains the currently available exact-ARI
comparison rows. A full Step12d rerun regenerates the 27-candidate summary from
the raw sweep outputs and exact-ARI chunks. In the tracked rows,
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

## Step12g: Figures

This step can generate diagnostic seed-outcome, pairwise-ARI survival, UMAP,
and annotation heatmap figures. The figure directories are ignored until the
final manuscript figure versions are selected.

Tracked compact figure inputs from this step include:

```text
results/step12_hlca_leiden_consensus/seed_outcomes/tables/
results/step12_hlca_leiden_consensus/pairwise_ari/summary/
results/step12_hlca_leiden_consensus/consensus/summary/
```

## Manuscript Cross-Check

The current manuscript sources of record are:

```text
overleaf_genespar_manuscript/MainText260831.tex
overleaf_genespar_manuscript/supp260831.tex
```

These files use the same final Step12 branch as the repository:

```text
nn40/resolution=0.275
983/1000 exact-k6 runs
medoid seed = 493
0.95 assigned cells = 117928
0.95 uncertain cells = 3966
```

Older manuscript drafts that mention `nn30`, `995/1000`, `118104` assigned
cells, or `3790` uncertain cells are not the current manuscript sources.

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
