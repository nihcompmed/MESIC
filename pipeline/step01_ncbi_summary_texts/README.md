# Step01: NCBI Summary Texts

Step01 builds the frozen gene-summary text input used by the final PubMedBERT
embedding step.

The guaranteed reproduction path does not redownload live NCBI Gene pages.
Instead, it starts from a compressed frozen 33,703-row
GenePT-vs-GeneSPAR-2026 comparison table:

```text
data/frozen_inputs/
  gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv.gz
```

That comparison table is provenance from the July/August 2026 NCBI collection
and repair workflow. NCBI pages can change; rerunning a live scrape later is not
expected to reproduce the exact text used in the paper.

## Deterministic Output

The deterministic Step01 builder:

1. Verifies that the 33,703 comparison rows match the Step00 gene universe.
2. Splits rows into five audit groups:
   - both GenePT and 2026 summaries non-empty and identical;
   - GenePT empty, 2026 non-empty;
   - both non-empty but different;
   - GenePT non-empty, 2026 empty;
   - both empty or symbol-only.
3. Excludes the last two groups from PubMedBERT embedding.
4. Uses the 2026 current-NCBI summary text for every retained row.
5. Applies the narrow 43-row NCBI Datasets download-package contamination
   repair.
6. Writes the final 21,788-row summary-only input TSV.

## Run

From the repository root:

```bash
python pipeline/step01_ncbi_summary_texts/scripts/build_step01_summary_texts.py
```

The script first materializes the frozen comparison table locally, then writes
the final retained PubMedBERT input and audit files.

Generated outputs:

```text
results/step01_ncbi_summary_texts/
  gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv
  n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv
  external_download_43genes_cleaning_report.tsv
  step01_ncbi_summary_texts_metadata.json
  step01_checksums.sha256
  split_groups_cleaned_for_embedding/
```

These generated TSVs may remain in the local working copy after the step is
run, but they are intentionally not tracked as source files. A fresh clone
recreates them by running the command above.

The 202-gene alias-rescue branch was audited historically but is not used in
the final input. This final branch is deliberately named `no-alias-rescue`.
