# Frozen Inputs

Frozen inputs are deterministic inputs used by the final reproducibility path.

This folder contains compact inputs that must be versioned for exact
reproduction, but should not be expanded into large materialized TSVs in the
GitHub upload.

## Step01 Frozen Comparison Input

```text
gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv.gz
```

This gzip file contains the frozen 33,703-row comparison between the GenePT
summary snapshot and the 2026 NCBI summary collection. Step01 expands it into:

```text
results/step01_ncbi_summary_texts/
  gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv
```

Expected compressed SHA-256:

```text
fd96bcbb9a7dff3268687073f25737d6c1579f3bc8042a7b2d1e87df5dfa7bbc
```

Expected uncompressed/materialized TSV SHA-256 after running Step01:

```text
34464978c6acd31d4207890e1087f8651f92571227782c8e163da9a6d02e17b7
```

The live NCBI redownload scripts are provenance utilities. They are not the
source of exact reproduction because NCBI Gene pages can change.
