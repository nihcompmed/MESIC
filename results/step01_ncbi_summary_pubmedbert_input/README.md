# Step01 Results: NCBI Summary PubMedBERT Input

This is a generated local output directory. A fresh GitHub checkout can
recreate it from Supplemental Data and Step00 source artifacts.

Frozen Step01 reads:

```text
results/step00_ncbi_summary_sources/
  gene_universe_n33703_symbols.txt
  gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv.gz
```

Run from the repository root:

```bash
bash pipeline/step01_ncbi_summary_pubmedbert_input/run_frozen_ncbi_summary_pubmedbert_input.sh
```

After running, this folder should contain:

```text
gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv
n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv
external_download_43genes_cleaning_report.tsv
step01_ncbi_summary_pubmedbert_input_metadata.json
step01_checksums.sha256
split_groups_cleaned_for_embedding/
```

Current-data PubMedBERT inputs are generated under dated subdirectories such as
`current_ftp_YYYYMMDD/`; those are local audit products, not frozen paper
inputs.
