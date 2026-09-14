# Step02 Results

This is a local output directory. It may be empty in the GitHub repository
before Step02 is run. In a post-run working copy, this folder contains the
generated PubMedBERT matrix and chunk outputs:

```text
genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz
chunks/
summary/
```

Those generated files are ignored by Git so they can remain locally without
being uploaded.

The generated NPZ is the uncentered Step02 PubMedBERT embedding matrix `M`
with 21,788 rows and 768 columns. Centering is performed downstream for
Horn/PCA-related analysis, not in Step02.

To recreate them, first run Step01, then run Step02 from the repository root:

```bash
source pipeline/step02_pubmedbert_embedding/step02_env.sh
bash pipeline/step02_pubmedbert_embedding/submit_pubmedbert_embedding.sh
```

The durable reviewer-facing contract for this step is documented in
`pipeline/step02_pubmedbert_embedding/README.md`; do not treat pre-existing
files under `results/` as required shipped inputs.

The PubMedBERT model revision is pinned to:

```text
e1354b7a3a09615f6aba48dfad4b7a613eef7062
```

This revision was recovered from the Biowulf HuggingFace cache audit on
2026-08-30; the audit record is
`pipeline/step02_pubmedbert_embedding/biowulf_environment_20260830.txt`. Still
do not overstate the checksum guarantee for this step: GPU/fp16 inference and
NPZ serialization can make byte-identical reproduction more fragile than the
Step00/Step01 text-table steps.
