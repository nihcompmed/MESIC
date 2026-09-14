# Step00: NCBI Summary Sources

Step00 defines the 33,703-gene universe and builds NCBI summary source tables
and source-drift audits. It does not create PubMedBERT-ready model input. That
selection and formatting boundary belongs to Step01.

This distinction is not cosmetic. NCBI Gene summaries are live records, and
NCBI does not provide a versioned summary-text release matching the July 7,
2026 collection used for the paper. Exact paper reproduction therefore starts
from frozen Supplemental Data. Current NCBI reruns are still useful, but only as
date-dependent source audits and as a way for readers to build their own
current PubMedBERT input in Step01.

## Inputs

Frozen Supplemental Data files live under:

```text
supplemental_data/ncbi_summary_pubmedbert_input/data/
```

Key files:

```text
00_genept_released_ncbi_summary_snapshot_n33703.json.gz
01_july2026_genept_vs_ncbi_gene_summary_snapshot_n33703.tsv.gz
02_cleaned_genept_vs_july2026_ncbi_summary_comparison_n33703.tsv.gz
03_pubmedbert_ncbi_summary_input_n21788.tsv.gz
```

`00` defines the GenePT symbol universe. `01` is the archived July 7, 2026
GenePT-vs-NCBI comparison snapshot. `02` is the cleaned 33,703-row source
comparison. `03` is already a Step01 PubMedBERT input, not a Step00 source
table.

## Frozen Step00

Run:

```bash
bash pipeline/step00_ncbi_summary_sources/run_frozen_supplemental_step00.sh
```

This writes deterministic source artifacts under:

```text
results/step00_ncbi_summary_sources/
```

Expected outputs:

```text
gene_universe_n33703_symbols.txt
gene_universe_n33703_symbols.tsv
gene_summary_comparison_genePT_vs_geneSPAR_2026_cleaned_for_embedding.tsv.gz
step00_gene_universe_metadata.json
step00_gene_universe_checksums.sha256
step00_ncbi_summary_comparison_metadata.json
step00_ncbi_summary_comparison_summary.tsv
step00_ncbi_summary_comparison_checksums.sha256
```

Then run Step01 to create the frozen 21,788-row PubMedBERT input:

```bash
bash pipeline/step01_ncbi_summary_pubmedbert_input/run_frozen_ncbi_summary_pubmedbert_input.sh
```

## Current NCBI FTP Source Audit

For a current from-scratch NCBI source download, run:

```bash
PYTHON_BIN=python bash pipeline/step00_ncbi_summary_sources/run_current_ncbi_ftp_summary_collection.sh
```

The wrapper downloads current NCBI bulk files:

```text
https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_summary.gz
https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz
```

It maps the same 33,703 GenePT symbols to current NCBI human `gene_info` rows
by exact official symbol, joins current `gene_summary.gz` text by GeneID,
applies the same terminal-provider cleaning used by the frozen path, and writes
a dated source directory:

```text
results/step00_ncbi_summary_sources/current_ftp_YYYYMMDD/
```

The primary Step00 source table is:

```text
current_ncbi_ftp_gene_summary_exact_symbol_n33703.tsv
```

Step00 also writes a source/audit comparison against the frozen files:

```text
current_ncbi_ftp_cleaned_vs_frozen_summaries_exact_symbol_n33703.tsv
current_ncbi_ftp_nonempty_summary_overlap_report.tsv
current_ncbi_ftp_exact_symbol_comparison_metadata.json
current_ncbi_ftp_checksums.sha256
```

To turn the current Step00 source table into a model input, run Step01:

```bash
bash pipeline/step01_ncbi_summary_pubmedbert_input/run_current_ncbi_ftp_pubmedbert_input.sh
```

That Step01 output may have a different row count from the frozen paper input.

## September 4, 2026 Audit

Using NCBI FTP files downloaded on September 4, 2026, the current source table
had 21,819 genes with non-empty cleaned NCBI summaries. Compared with the
frozen 21,788-row Step01 input:

```text
n_overlap_genes = 21729
n_current_only_not_in_frozen_final = 90
n_frozen_final_missing_from_current = 59
n_overlap_identical_text = 21171
n_overlap_different_text = 558
fraction_frozen_final_genes_recovered_by_current = 0.9972920873875528
fraction_current_genes_found_in_frozen_final = 0.9958751546816994
jaccard_current_vs_frozen_final_gene_sets = 0.993189505439254
fraction_overlap_genes_with_identical_text = 0.9743200331354411
```

This is the right reviewer-facing claim: live NCBI reruns substantially overlap
the frozen input, but they are not expected to be byte-identical.

## Historical HTML Collection

The July 7, 2026 HTML collection code is preserved under:

```text
historical_20260707/
```

The modern live-HTML wrapper is:

```bash
bash pipeline/step00_ncbi_summary_sources/run_current_ncbi_summary_collection.sh
```

It creates a Step00 current HTML source table under
`results/step00_ncbi_summary_sources/current_redownload/`. Use this as
historical provenance, not as the primary reviewer route. Live HTML is less
stable than the NCBI FTP files and can change page structure or return
non-content responses.

## Git Policy

Keep this Step00 code folder, frozen Supplemental Data, and deterministic
Step00 manifests. Do not commit dated current outputs:

```text
results/step00_ncbi_summary_sources/current_ftp_YYYYMMDD/
results/step00_ncbi_summary_sources/current_redownload/
```
