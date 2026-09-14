# Step00 Results: NCBI Summary Sources

This directory contains deterministic Step00 source artifacts generated from
`supplemental_data/ncbi_summary_pubmedbert_input/`.

Tracked deterministic artifacts:

```text
gene_universe_n33703_symbols.txt
gene_universe_n33703_symbols.tsv
gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv.gz
step00_gene_universe_metadata.json
step00_gene_universe_checksums.sha256
step00_ncbi_summary_comparison_metadata.json
step00_ncbi_summary_comparison_summary.tsv
step00_ncbi_summary_comparison_checksums.sha256
expected_outputs.json
```

The frozen path is:

```bash
bash pipeline/step00_ncbi_summary_sources/run_frozen_supplemental_step00.sh
bash pipeline/step01_ncbi_summary_pubmedbert_input/run_frozen_ncbi_summary_pubmedbert_input.sh
```

Dated current-NCBI source audit outputs are intentionally local and ignored:

```text
current_ftp_YYYYMMDD/
current_redownload/
```
