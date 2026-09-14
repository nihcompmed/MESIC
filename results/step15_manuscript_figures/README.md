# Step15 Results

This folder contains Step15 audit outputs and the manual workflow schematic
source. The current manuscript plotting inputs are in `figure_plotting/data/`,
not in this result folder.

Current Step15 audit outputs:

- `figure_plotting_contract_audit.json`
- `figure_plotting_input_inventory.tsv`
- `manuscript_figure_inventory.tsv`

Manual Figure 1 assets:

- `workflow260825.pdf`
- `workflow260825_editable_source.pptx`

Rendered figures are written to the top-level `figure/` directory by the
`figure_plotting/notebooks/` notebooks. They are local render products and are
ignored by Git.

If older `figure_support/` files are present in a local checkout, treat them as
historical manuscript-support leftovers. They are not read by the recreated
Step15 wrapper or by the active Figure 2-7 plotting notebooks.
