# Step03 Results

This is a local output directory. It may be empty in the GitHub repository
before Step03 is run. In a post-run working copy, this folder contains the
generated Horn decision summary:

```text
summary/pubmedbert_clean_n21788_horn_result.json
summary/pubmedbert_clean_n21788_horn_result.tsv
```

In a local post-run working copy, this folder also contains generated Horn
arrays:

```text
chunks/
summary/pubmedbert_clean_n21788_horn_result.npz
```

Those generated array files are ignored by Git so they can remain locally
without being uploaded.

The durable reviewer-facing contract for this step is documented in
`pipeline/step03_horn_parallel_analysis/README.md`; do not treat pre-existing
files under `results/` as required shipped inputs.

To recreate them, first run Step02, then run Step03 from the repository root:

```bash
source pipeline/step03_horn_parallel_analysis/step03_env.sh
bash pipeline/step03_horn_parallel_analysis/submit_horn_parallel_analysis.sh
```

Expected selected dimension:

```text
k = 50
n_perm = 200
seed = 2023
percentile = 95
d80 = 43
d90 = 99
variance_explained_by_horn_k = 0.8224591612376176
```
