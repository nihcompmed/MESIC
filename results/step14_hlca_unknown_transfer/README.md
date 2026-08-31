# Step14 Results

This folder contains compact summaries for the final HLCA unknown-cell transfer
analysis. Row-level query metadata, projected query matrices, reference scANVI
caches, per-cell transfer assignments, joined comparison tables, and rendered
figures are regenerated locally and ignored by Git.

Main final counts:

- query cells: `53,331`
- confident semantic transfer into one of C1-C6: `28,114` (`0.5271605632746432`)
- confident semantic transfer including `uncertain`: `29,484`
- confident semantic transfer into the reference `uncertain` label: `1,370`
- confident scANVI `ann_level_2` transfer: `19,044` (`0.3570906227147438`)
- both semantic C1-C6 and scANVI confident: `9,646`
- semantic-only confident: `18,468`
- scANVI-only confident: `9,398`
- neither confident: `15,819`

The semantic transfer result should not be described as recovery of true labels;
it is an auxiliary placement into the Step12 reference cluster structure.
