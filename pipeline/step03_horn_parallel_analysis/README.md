# Step03: Horn Parallel Analysis

Step03 selects the semantic dimension `k` used by the RossPCA sweep. It runs
Horn parallel analysis on the cleaned PubMedBERT matrix `M` from Step02.

The input `M` from Step02 is uncentered. Step03 centers it internally by
subtracting the mean of each embedding dimension across genes before computing
the real eigenvalue spectrum.

## Input

Run Step02 first so this generated local file exists:

```text
results/step02_pubmedbert_embedding/
  genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz
```

Expected Step02 matrix facts:

```text
n_genes = 21788
embedding_dim = 768
dtype = float32
input_observed_sha256 = 619cb4b48c9c6fccff70da07528455d56193552b69310fa2afef0fd0aa16ced8
```

## Method

The Step03 script:

1. Loads the `embeddings` matrix from Step02.
2. Centers `M` across genes.
3. Computes the real SVD eigenvalue spectrum.
4. Generates coordinate-wise permuted null matrices. Each embedding dimension is
   permuted independently across genes.
5. Computes a null eigenvalue spectrum for each permutation.
6. Selects `k` by the first crossing where the real eigenvalue is less than or
   equal to the 95th percentile of the null spectrum.

Fixed configuration:

```text
n_chunks = 20
n_perm = 200
seed = 2023
percentile = 95
embedding_key = embeddings
```

Parallelization grid:

```text
chunk_id = 0, 1, ..., 19
perm_id assigned to a chunk when perm_id % 20 == chunk_id
10 null permutations per chunk
200 total null permutations
```

The crossing rule is zero-based:

```python
below = np.where(real <= null_pct)[0]
k = int(below[0]) if below.size else int(real.size)
```

For the cleaned 21,788-gene PubMedBERT matrix, this gives:

```text
k = 50
d80 = 43
d90 = 99
variance_explained_by_horn_k = 0.8224591612376176
```

The Step04 sweep uses this cleaned-matrix result.

## Run On Biowulf

From the repository root:

```bash
source pipeline/step03_horn_parallel_analysis/step03_env.sh
bash pipeline/step03_horn_parallel_analysis/submit_horn_parallel_analysis.sh
```

This submits:

```text
pipeline/step03_horn_parallel_analysis/jobs/horn_chunk_array.sbatch
pipeline/step03_horn_parallel_analysis/jobs/collect_horn.sbatch
```

The wrapper first validates the Step02 matrix contract with:

```bash
python pipeline/step02_pubmedbert_embedding/scripts/check_pubmedbert_m.py
```

Then it submits the Horn computation as a Slurm array and submits collection as
a dependency:

```bash
sbatch --parsable --array=0-$((HORN_N_CHUNKS - 1)) \
  pipeline/step03_horn_parallel_analysis/jobs/horn_chunk_array.sbatch

sbatch --parsable --dependency=afterok:${horn_job} \
  pipeline/step03_horn_parallel_analysis/jobs/collect_horn.sbatch
```

Important environment overrides:

```text
PYTHON_BIN
PUBMEDBERT_NPZ
HORN_OUTBASE
HORN_N_CHUNKS
HORN_N_PERM
HORN_SEED
HORN_PERCENTILE
HORN_EMBEDDING_KEY
```

## Manual Commands

Run one chunk:

```bash
python pipeline/step03_horn_parallel_analysis/scripts/horn_chunk.py \
  --chunk-id 0 \
  --n-chunks 20 \
  --n-perm 200 \
  --seed 2023
```

After all chunks exist, collect and validate:

```bash
python pipeline/step03_horn_parallel_analysis/scripts/collect_horn.py
python pipeline/step03_horn_parallel_analysis/scripts/check_horn_result.py --require-npz
```

These commands do not change the Step02 matrix. They compute or validate the
Horn spectra and the selected dimensionality record.

## Output

Generated local output:

```text
results/step03_horn_parallel_analysis/
  chunks/pubmedbert_clean_n21788_horn_chunk000of020.npz
  ...
  summary/pubmedbert_clean_n21788_horn_result.json
  summary/pubmedbert_clean_n21788_horn_result.tsv
  summary/pubmedbert_clean_n21788_horn_result.npz
```

The JSON and TSV summary are generated Step03 outputs. Step04 reads the JSON
file as its generated upstream input. In a fresh checkout they do not exist
until Step03 has been run.

Generated decision summary:

```text
results/step03_horn_parallel_analysis/summary/pubmedbert_clean_n21788_horn_result.json
results/step03_horn_parallel_analysis/summary/pubmedbert_clean_n21788_horn_result.tsv
```

Generated local array output shapes:

```text
each chunk real_eigs = 768
each chunk null_eigs = 10 x 768
collected null_eigs = 200 x 768
collected null_percentile = 768
collected null_mean = 768
```
