# Step02 Results

In the GitHub-tracked state, this folder contains this README and
`expected_outputs.json`. In a local post-run working copy, this folder also
contains the generated PubMedBERT matrix and chunk outputs:

```text
genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz
chunks/
summary/
```

Those generated files are ignored by Git so they can remain locally without
being uploaded.

To recreate them, first run Step01, then run Step02 from the repository root:

```bash
source pipeline/step02_pubmedbert_embedding/step02_env.sh
bash pipeline/step02_pubmedbert_embedding/submit_pubmedbert_embedding.sh
```

The tracked `expected_outputs.json` records the expected row counts, model
configuration, chunk text hashes, matrix shape, and observed current local
checksums.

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
