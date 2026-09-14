# Step12 Auxiliary: HLCA Spectral Consensus For Figure 5

This folder contains the executable auxiliary spectral consensus branch used
for Figure 5 panel B. It is not the primary Step12 Leiden consensus branch used
by Steps 13 and 14.

The settings below were audited from repository code and the Biowulf
Task006/008/009 run outputs, not on supplementary PDF prose.

## Position In The Pipeline

The spectral branch starts from the same 121,894-cell Banovich/Kropski HLCA
core-filtered matrix and Step11 KNN cache used by the Leiden consensus work:

- Step09 prepares the 49-axis HLCA `X_leiden` handoff.
- Step11 writes the full KNN cache under
  `results/step11_hlca_reference_projection/precompute/`.
- The auxiliary spectral branch precomputes spectral embeddings, runs 1,000
  KMeans assignments per neighbor setting, and builds a medoid-aligned
  consensus.

Figure 5 panel B uses the nn=30, k=6, exact-six-cluster, threshold-0.95
spectral consensus final labels after aligning raw spectral cluster names to
the Step12 Leiden label order. The public rerun defaults use the Step11
`knn_neighbors_maxnn40_euclidean_nfull.npz` cache because the branch only needs
nn=30 and nn=40. The historical Biowulf run used a max_nn60 cache; the first
40 neighbor columns are the relevant portion for this branch.

## Run The Spectral Branch

Run after Step09 and the full Step11 precompute have completed. On Biowulf,
submit the three heavy stages in order:

```bash
bash pipeline/step12_hlca_spectral_consensus/submit_step12s_spectral_precompute.sh
bash pipeline/step12_hlca_spectral_consensus/submit_step12s_spectral_assignment.sh
bash pipeline/step12_hlca_spectral_consensus/run_step12s_collect_spectral_assignment.sh
bash pipeline/step12_hlca_spectral_consensus/submit_step12s_spectral_consensus.sh
bash pipeline/step12_hlca_spectral_consensus/run_step12s_collect_spectral_consensus.sh
```

The stage outputs are generated under:

```text
results/step12_hlca_spectral_consensus/precompute/
results/step12_hlca_spectral_consensus/assignment_sweep/
results/step12_hlca_spectral_consensus/consensus/
```

For a reviewer who restores trusted generated artifacts instead of rerunning
the heavy branch, place the nn=30 threshold-0.95 final-label TSV at:

```text
results/step12_hlca_spectral_consensus/consensus/final_labels/final_consensus_labels__spectral_nn30_k06_exact6__threshold_0p95.tsv
```

That restored file is sufficient for Figure 5 panel B validation and plotting,
but it is not a rerun of the 1,000-seed spectral branch.

## Historical Biowulf Settings

Task006 spectral precompute:

```text
n_neighbors = 30,40
spectral embedding dimensions = 12
spectral random_state = 20260822
eigen solver = arpack
input cells = 121894
input features = 49
neighbor cache = Step11 nfull KNN cache; historical run used max_nn60, public default uses max_nn40
swarm threads = 16
OMP_NUM_THREADS/MKL_NUM_THREADS/OPENBLAS_NUM_THREADS/LOKY_MAX_CPU_COUNT = 16 in the task config
```

Task008 spectral assignment sweep:

```text
n_neighbors = 30,40
k = 6
seeds = 1..1000
row-normalize first k spectral coordinates = yes
KMeans n_init = 10
KMeans max_iter = 300
KMeans algorithm = lloyd
total partitions = 2000
seeds per swarm row = 100
swarm rows = 20
swarm threads = 4
OMP_NUM_THREADS/MKL_NUM_THREADS/OPENBLAS_NUM_THREADS/LOKY_MAX_CPU_COUNT = 4 in the task config
```

Task009 spectral pairwise consensus:

```text
settings = spectral_nn30_k06_exact6, spectral_nn40_k06_exact6
expected runs per setting = 1000
selection = exact_k_only
thresholds = 0.90,0.95
pairwise ARI comparisons per setting = 499500
consensus swarm threads = 1
OMP_NUM_THREADS/MKL_NUM_THREADS/OPENBLAS_NUM_THREADS/LOKY_MAX_CPU_COUNT = 1 in the task config
```

The spectral provenance audit was captured on Biowulf on 2026-09-04 at
01:23:17 EDT from:

```text
python = /data/duanx3/conda/envs/genespar_jaxgpu/bin/python
Python = 3.10.20
numpy = 2.2.6
pandas = 2.3.3
scipy = 1.15.2
scikit-learn = 1.7.2
matplotlib = 3.10.9
```

This package snapshot differs from the later general Biowulf environment dump
for the same executable path. Do not merge those two snapshots by assumption.
For this auxiliary spectral branch, cite the spectral-provenance audit values.

## Audited Output Contract

Task006 audited outputs:

| File | Size bytes | SHA256 |
|---|---:|---|
| `spectral_affinity_nn30_nfull.npz` | 17862404 | `4ad116318254c94aa0ab34f66799e4a3f8809806b82304c32ef14c9ccb367011` |
| `spectral_embedding_nn30_dim12_nfull.npz` | 6771009 | `37b42e1086f279b742b27a308e6902604c431934f7bd07a5f4f2360cdf0c11a6` |
| `spectral_affinity_nn40_nfull.npz` | 23384582 | `22ed05b6b7de661d1e20de15fd8b49b9cd0252bac80a998806d3a8d211a5ff3b` |
| `spectral_embedding_nn40_dim12_nfull.npz` | 6791583 | `3928cf17e816efc984f948a6c01e22fa0182af3755388316ec201f1dfe249926` |

Task008 audited outputs:

| Output | Audit value |
|---|---|
| `spectral_assignment_grid.tsv` SHA256 | `30f227a65770d683306ab2efebff2e949d9fd369ce9def48f8292b9950f2e151` |
| `summary/spectral_assignment_partition_catalog.tsv` SHA256 | `6560d8cdd385e85c6d835f14a305cde8eab62f847d18fbeb8732c1e16cd5e4a6` |
| partition NPZ count | 2000 |
| partition NPZ aggregate SHA256 | `b6221add5debc7db68580ade8b8be243baba4553adf16eb094dff1f21222634a` |
| cluster-count file count | 2000 |
| cluster-count aggregate SHA256 | `087cdcbc10015778dd9bde0b749f0642e8163c4ad6f2bdcb1adec1ae6d2398be` |
| partition-metadata file count | 2000 |
| partition-metadata aggregate SHA256 | `2865d0e583f501031dd896449947e4abd578e1abe8353dcf143c7dab2389f3d3` |

Task009 audited outputs:

| File | Size bytes | SHA256 |
|---|---:|---|
| `consensus_settings.tsv` | 745 | `7709e6239317e5f5d57462d93f7ca57e2685d0daec2d7ca015f2831d3a619205` |
| `consensus_runs.tsv` | 1945116 | `af5f66fc49a4b65010360f068f138fb812b71ddfc9d5895f91a3ab2698dba6a0` |
| `summary/consensus_setting_summary.tsv` | 4405 | `e2cbb6c15cd071b5acf726f0abdba66f4d9265f34effdd88300795a9c243d80e` |
| `summary/final_label_counts_by_threshold.tsv` | 3508 | `b5450293e39e660ac35e526af7cd60980b180885cb4f0ee42d79c7dc8b0d2d6d` |
| `summary/consensus_summary__spectral_nn30_k06_exact6.json` | 2764 | `cbeb569d4f6294642fea3be9eaefe8e40b4bfd4096cad438192b8fa27f0017a1` |
| `summary/consensus_summary__spectral_nn40_k06_exact6.json` | 2745 | `9e80d298894100620c968db5615ec7178cbee775fe1e469cb2cb931295f99cdc` |
| `final_labels/final_consensus_labels__spectral_nn30_k06_exact6__threshold_0p95.tsv` | 5862097 | `8a86bff0f56e5a283c04bbe0e8c74e483225c85bb4c5694bd910992ee57c03ce` |
| `final_labels/final_consensus_labels__spectral_nn40_k06_exact6__threshold_0p95.tsv` | 5618415 | `ce2914cd56376f85533da88a54de064ad9c8074a7dec774d913a186b403d6666` |

The nn=30 threshold-0.95 file contains 121,894 rows with raw counts:

```text
C1 = 36081
C2 = 30325
C3 = 23402
C4 = 17974
C5 = 7301
C6 = 6784
uncertain = 27
```

The audited consensus summary for nn=30 recorded medoid seed 135, median
pairwise ARI 0.9998324598996187, 5th percentile pairwise ARI
0.9995325007547037, and 95th percentile pairwise ARI 0.9999849820038362.

## Figure 5 Bridge

To validate Figure 5 panel B against this auxiliary spectral consensus, copy
or regenerate the nn=30 threshold-0.95 final-label TSV at:

```text
results/step12_hlca_spectral_consensus/consensus/final_labels/final_consensus_labels__spectral_nn30_k06_exact6__threshold_0p95.tsv
```

Then run:

```bash
python figure_plotting/scripts/figure5_hlca_umap_inputs_from_step12.py \
  --require-spectral-provenance
```

The bridge verifies `cell_index == 0..121893`, aligns raw spectral labels to
the Step12 Leiden labels by maximum overlap on confident cells, maps aligned
`C1..C6` to Figure 5 `S1..S6`, and compares every row to
`figure_plotting/data/figure5_hlca_umap_points.tsv.gz`.

The local audit mapping was:

```text
C1 -> C1
C2 -> C2
C3 -> C3
C4 -> C4
C5 -> C6
C6 -> C5
```

After that mapping, the Figure 5 prepared `spectral_label` column had zero
mismatches against the Biowulf Task009 nn=30 threshold-0.95 labels.

For full Figure 5 plotting-table regeneration from upstream outputs, also run
the Step12h UMAP script and then the stricter Figure 5 source bridge:

```bash
bash pipeline/step12_hlca_leiden_consensus/run_step12h_hlca_umap.sh
python figure_plotting/scripts/figure5_hlca_umap_inputs_from_upstream.py
```

The source bridge reads this spectral output, the Step12 Leiden output, the
Step12h UMAP output, and the Step09-prepared HLCA annotation NPZ. It writes the
three notebook inputs under `figure_plotting/data/`.

## Current Limitation

The branch is now runnable from public paths, but the full 1,000-seed spectral
rerun is computationally heavy and was not rerun locally during this audit.
UMAP coordinates used by the full Figure 5 source bridge are separately
computed by Step12h and are seeded but not byte-stable across package/runtime
versions.
