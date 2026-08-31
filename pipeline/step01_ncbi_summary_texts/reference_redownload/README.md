# Reference Redownload Workflow

These notes and scripts document how a current-NCBI comparison table can be
regenerated. They are provenance, not the deterministic reproduction path for
the paper.

Historical role of each reference task:

- task004: reran the current NCBI Gene scrape with a parser adapted to the
  changed NCBI Gene page layout;
- task005: repaired rows polluted by NCBI UI/error text;
- task006: rescued rows where a GenePT summary existed but the current scrape
  initially returned symbol-only text;
- task007: audited alias/current-symbol rescue candidates for the 202
  GenePT-summary / 2026-empty rows, but this alias-rescue branch is not used in
  the final `no-alias-rescue` PubMedBERT input;
- `make_gene_summary_comparison_table.py`: built the 33,703-row comparison
  table between the GenePT snapshot and the 2026 NCBI collection;
- `make_genespar_2026_summary_only_embedding_input.py`: built the 21,788-row
  summary-only input before the later 43-row download-package contamination
  repair;
- `make_clean_input.py`: repaired the 43 contaminated rows by keeping only the
  current NCBI title before the `[ Homo sapiens (human) ] Gene ID:` marker.

Do not present a future live NCBI redownload as an exact reproduction of the
paper input. It is at best a rerun under a new retrieval date.

## Optional Reference Scripts

```text
scripts/map_symbols_to_ncbi_gene_ids.py
scripts/fetch_ncbi_summary_chunk.py
scripts/collect_current_ncbi_summaries.py
```

These scripts are intentionally separated from the deterministic Step01 builder.
They can be used to produce a new current-NCBI scrape, but their output should
be labeled by retrieval date and should not overwrite the frozen table used for
the manuscript.
