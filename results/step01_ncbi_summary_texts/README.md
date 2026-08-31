# Step01 Results

In the GitHub-tracked state, this folder intentionally contains only this
README and `expected_outputs.json` before Step01 is run. In a local post-run
working copy, this same folder contains the generated large Step01 TSVs. They
are generated from:

```text
data/frozen_inputs/gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv.gz
```

Run from the repository root:

```bash
python pipeline/step01_ncbi_summary_texts/scripts/build_step01_summary_texts.py
```

After running, this folder should contain:

```text
gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv
n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv
external_download_43genes_cleaning_report.tsv
step01_ncbi_summary_texts_metadata.json
step01_checksums.sha256
split_groups_cleaned_for_embedding/
```

Those generated files are ignored by Git so they can remain in the local
working copy without being uploaded as repository source files.

The tracked `expected_outputs.json` records the expected checksums for the
ignored generated files.
