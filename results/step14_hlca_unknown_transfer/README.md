# Step14 Results

This folder contains compact summaries for the Step14 HLCA unknown-cell
transfer analysis. Step14 starts from the full HLCA object, the HLCA core
object, the Step09 Banovich/Kropski MESIC projection, the Step09-prepared HLCA
annotation arrays, and the Step12 final 0.95 Leiden labels.

Row-level query metadata, projected query matrices, reference scANVI caches,
per-cell transfer assignments, the joined comparison ledger, optional UMAP
plotting tables, and rendered figures are regenerated locally and ignored by
Git. Tracked outputs here include compact cache summaries, transfer summaries,
label-count tables, confidence-category counts, run metadata, and the Figure 7
composition support counts.

`expected_outputs.json` is a checksum aid for this compact historical result
bundle, not the reviewer-facing contract. The contract is documented in
`pipeline/step14_hlca_unknown_transfer/README.md` and the Step14 script
docstrings.
