# Step05: Selected Basis Export

Step05 exports the RossPCA basis selected from the Step04 model-selection
sweep.

## Inputs

Tracked Step04 model-selection table:

```text
results/step04_rosspca_sweep/summary/combined_model_selection_points.tsv
```

Local Step04 selected fit directory:

```text
results/step04_rosspca_sweep/fits/k50_ls1_seed021_random_normalized/
```

Generated Step01 embedding input TSV:

```text
results/step01_ncbi_summary_texts/
  n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv
```

## Selection Rule

The default selection rule is `auto_upper_left`: restrict to random-initialized
RossPCA fits and choose the point closest to the upper-left corner of the Step04
plot after normalizing by the fixed plot limits.

```text
x = median fixed-point PR core size
y = median retained coefficient energy
x-axis range = [14.5, 27.5]
y-axis range = [0.013, 0.056]
```

The selected Step04 fit directory is:

```text
k50_ls1_seed021_random_normalized
```

## Run

From the repository root, after Step04 has produced local fit directories:

```bash
python pipeline/step05_selected_basis/scripts/export_selected_basis.py
python pipeline/step05_selected_basis/scripts/check_selected_basis.py
```

If the Step04 fit directories are stored outside this checkout, pass their
result root explicitly:

```bash
python pipeline/step05_selected_basis/scripts/export_selected_basis.py \
  --source-outbase /path/to/results/step04_rosspca_sweep
```

## Outputs

The downstream basis file is:

```text
results/step05_selected_basis/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz
```

It contains:

```text
genes, P, Z, W, mean
```

Observed public array shapes:

```text
genes = 21788
P = 21788 x 50
Z = 21788 x 50
W = 50 x 768
mean = 768
```

The exact-tag NPZ copy and `selected_time_v.txt` can be regenerated locally and
are ignored by Git.
