# Step04: RossPCA Sweep

Step04 fits and audits the candidate RossPCA semantic bases after Step03 has
selected `k=50` by Horn parallel analysis.

This step has three distinct parts:

- Step04a fits the RossPCA sweep and ordinary dense PCA baseline.
- Step04b computes fixed-point participation-ratio core sizes, retained core
  energy, and W-orthogonality diagnostics for every fit.
- Step04c plots the model-selection figure from median fixed-point PR core size
  versus median retained core energy.

## Inputs

Generated Step02 matrix:

```text
results/step02_pubmedbert_embedding/
  genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz
```

Tracked Step03 Horn decision:

```text
results/step03_horn_parallel_analysis/summary/
  pubmedbert_clean_n21788_horn_result.json
```

Required Step03 value:

```text
k = 50
```

## Sweep Design

RossPCA random-normalized initialization:

```text
lambda_score = 0.01, 0.1, 0.5, 1.0
seed = 1..100
n_fits = 400
```

RossPCA PCA initialization:

```text
lambda_score = 0.01, 0.1, 0.5, 1.0
seed = 2023
n_fits = 4
```

Ordinary dense PCA baseline:

```text
k = 50
seed = 2023
n_fits = 1
```

Shared RossPCA configuration:

```text
lambda_ortho = 0.1
total_steps = 5000
subsample_fraction = 0.05
embedding_key = embeddings
```

The historical run used CPU JAX on Biowulf through a JAX-capable environment.
The vendored `ross_proj` source used by the run is included under
`code/src/ross_proj/`.

## Run On Biowulf

From the repository root:

```bash
source pipeline/step04_rosspca_sweep/step04_env.sh
bash pipeline/step04_rosspca_sweep/submit_rosspca_sweep.sh
```

The submit wrapper first runs:

```text
pipeline/step04_rosspca_sweep/scripts/audit_step04_environment.py
```

and writes:

```text
results/step04_rosspca_sweep/step04_environment_audit.json
```

Then it submits:

```text
pipeline/step04_rosspca_sweep/jobs/pca_baseline.sbatch
pipeline/step04_rosspca_sweep/jobs/ross_fit_array.sbatch
pipeline/step04_rosspca_sweep/jobs/collect_ross_sweep.sbatch
```

The same audit can also be run as a standalone Slurm job:

```bash
sbatch pipeline/step04_rosspca_sweep/jobs/audit_environment.sbatch
```

That audit file is local generated metadata unless we explicitly decide to track
a Biowulf run's exact package versions.

Important environment overrides:

```text
PYTHON_BIN
PUBMEDBERT_NPZ
HORN_JSON
ROSS_OUTBASE
ROSS_K
ROSS_LAMBDA_SCORES
ROSS_RANDOM_SEED_START
ROSS_RANDOM_SEED_END
ROSS_PCA_INIT_SEEDS
LAMBDA_ORTHO
TOTAL_STEPS
SUBSAMPLE_FRACTION
ROSS_ARRAY_MAX_CONCURRENT
```

Do not set `ROSS_PCA_INIT_SEEDS` to `1..100` unless you explicitly want a
different experiment. The current paper branch used only seed `2023` for
PCA-initialized RossPCA fits.

## Manual Commands

Create the run manifest:

```bash
python pipeline/step04_rosspca_sweep/scripts/make_run_manifest.py
```

Run one RossPCA fit from the manifest:

```bash
bash pipeline/step04_rosspca_sweep/run_one_ross_fit.sh 1
```

Compute the ordinary PCA baseline:

```bash
python pipeline/step04_rosspca_sweep/scripts/compute_pca_baseline.py
python pipeline/step04_rosspca_sweep/scripts/summarize_fit_metrics.py \
  --fit-dir results/step04_rosspca_sweep/pca_baseline \
  --npz-name pubmedbert_pca_baseline.npz \
  --model pubmedbert_clean \
  --method ordinary_pca
```

After all fits complete, collect summaries and validate:

```bash
python pipeline/step04_rosspca_sweep/scripts/collect_ross_sweep.py
python pipeline/step04_rosspca_sweep/scripts/check_ross_sweep.py
```

Plot the model-selection figure:

```bash
npm install
node pipeline/step04_rosspca_sweep/scripts/plot_k50_lambda_sweep.js
```

The Node script requires `@napi-rs/canvas`; `package.json` pins the version used
for the local verification run.

## Selection

The model-selection figure plots:

```text
x = median fixed-point PR core size
y = median retained coefficient energy
```

The selected fit is the random-initialized RossPCA point closest to the
upper-left plot corner after normalizing both axes by the fixed plot limits:

```text
selected_fit_tag = k50_ls1_seed021_random_normalized
lambda_score = 1.0
lambda_ortho = 0.1
seed = 21
median_core_size = 18.0
median_energy_retained = 0.05057649003181808
```

This step selects the candidate fit; Step05 copies that fit into the canonical
stable basis path.
