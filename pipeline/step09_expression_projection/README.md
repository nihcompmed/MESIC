# Step09: Expression Projection Into Z Space

Step09 projects expression matrices into the selected seed021 GeneSPAR basis:

```text
Z = X_matched P_matched
```

This step owns exact gene-symbol matching, optional zero-core-overlap component
filtering, and within-dataset Z standardization. It does not run Leiden,
Mahalanobis outlier calling, consensus clustering, label transfer, or figure
generation.

## Inputs

Tracked upstream GeneSPAR basis:

```text
results/step05_selected_basis/genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz
```

Tracked component cores:

```text
results/step06_component_core_genes/selected_component_core_genes_long.tsv
```

Large untracked expression inputs:

```text
external_artifacts/cardiomyocyte/sample_heart_data.h5ad
external_artifacts/hlca_banovich_kropski/banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz
```

Their checksums and required wrapper environment variables are listed in:

```text
external_artifacts/step09_expression_projection.json
```

## Where To Download Source Data

Cardiomyocyte data come from the Broad Single Cell Portal study for Chaffin et
al., Nature 2022:

```text
https://singlecell.broadinstitute.org/single_cell/study/SCP1303/single-nuclei-profiling-of-human-dilated-and-hypertrophic-cardiomyopathy#study-download
https://doi.org/10.1038/s41586-022-04817-8
```

The Step09 wrapper expects:

```text
external_artifacts/cardiomyocyte/sample_heart_data.h5ad
```

That H5AD is a local processed object derived from the SCP1303 processed
expression/metadata files. Readers should download the SCP1303 processed files
from the study-download page and either place an equivalent H5AD at the
expected path or point `CARDIOMYOCYTE_H5AD` to their local equivalent. Do not
describe `sample_heart_data.h5ad` as a GitHub artifact or assume it is hosted
with that exact filename.

HLCA data come from the integrated Human Lung Cell Atlas v1.0:

```text
https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293
https://data.humancellatlas.org/hca-bio-networks/lung/atlases/lung-v1-0
https://doi.org/10.1038/s41591-023-02327-2
```

The Step09 wrapper expects:

```text
external_artifacts/hlca_banovich_kropski/banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz
```

That CSR NPZ is a prepared Banovich/Kropski subset from the HLCA core H5AD. The
public website provides the HLCA core object; it does not provide our prepared
CSR NPZ as an original file. Before submission, this exact prepared artifact
should either be deposited or paired with an audited preprocessing script.

## Step09a: Cardiomyocyte Projection

Run from the repository root after placing the H5AD at the manifested path:

```bash
bash pipeline/step09_expression_projection/run_cardiomyocyte_projection.sh
```

Or point to a local copy:

```bash
CARDIOMYOCYTE_H5AD=/path/to/sample_heart_data.h5ad \
bash pipeline/step09_expression_projection/run_cardiomyocyte_projection.sh
```

Important choices:

```text
input_format = h5ad
match_order = p
p_dtype = float64
stats_dtype = float64
drop_zero_core_overlap = false
expected retained components = 50
```

The P-order match reproduces the historical cardiomyocyte projection. C25 has
zero component-core overlap in the cardiomyocyte matched genes, but Step09 keeps
all 50 axes. Any cardiomyocyte-specific filtering is a Step10 decision.

## Step09b: Banovich/Kropski HLCA Projection

Run from the repository root after placing the prepared CSR NPZ at the
manifested path:

```bash
bash pipeline/step09_expression_projection/run_hlca_banovich_kropski_projection.sh
```

Or point to a local copy:

```bash
HLCA_BANOVICH_CSR_NPZ=/path/to/banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz \
bash pipeline/step09_expression_projection/run_hlca_banovich_kropski_projection.sh
```

Important choices:

```text
input_format = csr-npz
match_order = x
p_dtype = float32
stats_dtype = float32
drop_zero_core_overlap = true
expected retained components = 49
dropped component = C25
```

The X-order match reproduces the historical HLCA prepared-input order. C25 is
removed before writing the core-filtered HLCA matrix because none of its Step06
core genes are present in the matched HLCA gene set.

## Run Both Targets

```bash
bash pipeline/step09_expression_projection/run_step09_expression_projection.sh
```

## Validation

Default validation checks the tracked compact audit files and does not require
the ignored NPZ matrices:

```bash
python pipeline/step09_expression_projection/scripts/check_step09_expression_projection.py
```

To check the local generated Z matrices after rerun:

```bash
python pipeline/step09_expression_projection/scripts/check_step09_expression_projection.py --check-generated
```

To also check the large external inputs placed under `external_artifacts/`:

```bash
python pipeline/step09_expression_projection/scripts/check_step09_expression_projection.py --check-external-inputs
```

## Outputs

Tracked compact outputs:

```text
results/step09_expression_projection/cardiomyocyte/cardiomyocyte_seed021_matched_genes.tsv
results/step09_expression_projection/cardiomyocyte/cardiomyocyte_seed021_component_core_overlap.tsv
results/step09_expression_projection/cardiomyocyte/cardiomyocyte_seed021_projection_summary.json
results/step09_expression_projection/hlca_banovich_kropski/hlca_banovich_kropski_seed021_corefiltered_matched_genes.tsv
results/step09_expression_projection/hlca_banovich_kropski/hlca_banovich_kropski_seed021_corefiltered_component_core_overlap.tsv
results/step09_expression_projection/hlca_banovich_kropski/hlca_banovich_kropski_seed021_corefiltered_projection_summary.json
```

Ignored local generated matrices:

```text
results/step09_expression_projection/cardiomyocyte/z_cell_k50_ls1_seed021.npz
results/step09_expression_projection/hlca_banovich_kropski/banovich_newP_corefiltered_for_leiden_precompute.npz
```
