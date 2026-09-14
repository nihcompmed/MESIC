# Step01: NCBI Summary PubMedBERT Input

Step01 turns Step00 NCBI summary source tables into PubMedBERT-ready text
inputs. It owns row selection, final text columns, split-group ledgers, and the
43-row download-package text repair for the frozen July 2026 path.

Step01 does not download NCBI data. Frozen reproduction reads Step00 frozen
source artifacts or the equivalent Supplemental Data files. Current reruns read
current Step00 source tables and produce date-dependent PubMedBERT inputs.

## Frozen Paper Input

Run:

```bash
bash pipeline/step00_ncbi_summary_sources/run_frozen_supplemental_step00.sh
bash pipeline/step01_ncbi_summary_pubmedbert_input/run_frozen_ncbi_summary_pubmedbert_input.sh
```

Step01 reads:

```text
results/step00_ncbi_summary_sources/
  gene_universe_n33703_symbols.txt
  gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv.gz
```

It writes:

```text
results/step01_ncbi_summary_pubmedbert_input/
  gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv
  n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv
  external_download_43genes_cleaning_report.tsv
  step01_ncbi_summary_pubmedbert_input_metadata.json
  step01_checksums.sha256
  split_groups_cleaned_for_embedding/
```

The final TSV is the default Step02 input. PubMedBERT embeds
`embedding_text_summary_only`.

The deterministic builder:

1. Verifies the 33,703-row comparison table matches the Step00 gene universe.
2. Splits rows into five summary-availability/text-equality groups.
3. Excludes rows where the July 2026 NCBI summary is empty.
4. Uses the July 2026 NCBI summary text for every retained row.
5. Repairs 43 rows contaminated by NCBI Datasets download-package page text.
6. Writes the frozen 21,788-row PubMedBERT input.

## Direct Supplemental Data Route

The frozen final input is also distributed as:

```text
supplemental_data/ncbi_summary_pubmedbert_input/data/
  03_pubmedbert_ncbi_summary_input_n21788.tsv.gz
```

That file can be expanded directly for Step02-only audits, but the full
pipeline path above is clearer because it shows how Step00 source artifacts
lead to the same Step01 table.

If the deterministic Step00 result files are absent, the frozen Step01 builder
falls back to the Supplemental Data copies of file `00` and file `02`:

```bash
python pipeline/step01_ncbi_summary_pubmedbert_input/scripts/build_frozen_ncbi_summary_pubmedbert_input.py
```

For an explicit direct-Supplemental run:

```bash
python pipeline/step01_ncbi_summary_pubmedbert_input/scripts/build_frozen_ncbi_summary_pubmedbert_input.py \
  --comparison-tsv supplemental_data/ncbi_summary_pubmedbert_input/data/02_cleaned_genept_vs_july2026_ncbi_summary_comparison_n33703.tsv.gz \
  --genept-json supplemental_data/ncbi_summary_pubmedbert_input/data/00_genept_released_ncbi_summary_snapshot_n33703.json.gz
```

## Current NCBI FTP Input

After running the Step00 FTP source download:

```bash
PYTHON_BIN=python bash pipeline/step00_ncbi_summary_sources/run_current_ncbi_ftp_summary_collection.sh
```

build a current PubMedBERT input with:

```bash
bash pipeline/step01_ncbi_summary_pubmedbert_input/run_current_ncbi_ftp_pubmedbert_input.sh
```

The Step01 current FTP builder reads:

```text
results/step00_ncbi_summary_sources/current_ftp_YYYYMMDD/
  current_ncbi_ftp_gene_summary_exact_symbol_n33703.tsv
```

and writes:

```text
results/step01_ncbi_summary_pubmedbert_input/current_ftp_YYYYMMDD/
  n<N>_current_ncbi_ftp_pubmedbert_input_exact_symbol.tsv
  current_ncbi_ftp_pubmedbert_input_overlap_report.tsv
  current_ncbi_ftp_pubmedbert_input_metadata.json
  current_ncbi_ftp_pubmedbert_input_checksums.sha256
```

This is a reproducible current-data route, not the exact paper route. Use a
separate Step02 output directory and set `INPUT_TSV`, `EXPECTED_INPUT_ROWS`,
`EXPECTED_INPUT_SHA256`, and `EXPECTED_N_GENES` when embedding it.

## Current HTML Input

The live HTML route is preserved for historical continuity:

```bash
bash pipeline/step00_ncbi_summary_sources/run_current_ncbi_summary_collection.sh
bash pipeline/step01_ncbi_summary_pubmedbert_input/run_current_html_pubmedbert_input.sh
```

Treat this as provenance. NCBI HTML is not a stable bulk data interface.
