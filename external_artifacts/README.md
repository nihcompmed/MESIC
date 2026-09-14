# External Artifacts

This directory is a documented landing place for required large inputs that are
not uploaded to GitHub.

The repository tracks manifests here, not the artifacts themselves. After a
reader obtains or regenerates an external artifact, it should be placed at the
manifested path so the corresponding pipeline wrapper can run without changing
code.

For Step09, see:

```text
external_artifacts/step09_expression_projection.json
```

For Step14, see:

```text
external_artifacts/step14_hlca_unknown_transfer.json
```

Step14 also uses the full HLCA v1.0 H5AD as the source of the 53,331
`cell_type == unknown` and `ann_level_2 == Unknown` query cells. The Step14
manifest records the expected local path, CELLxGENE collection version, dataset
version, direct H5AD asset URL, byte size, SHA256 checksum, cell count, and
feature count. The historical Biowulf file with relative path
`datasets/HLCA/hlca_lung_v1_0_full_2282447cells.h5ad` had byte size
21,860,171,922 and SHA256
`ab7348fb57e9cf15077c60d9a62b990b92edf9a7028fead2675b3bb21c864308`.

For Step07 GENCODE gene-type labels, download the versioned GENCODE v50 human
GTF:

```text
https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz
```

Place it at:

```text
external_artifacts/gencode/gencode.v50.annotation.gtf.gz
```

or set `GENCODE_GTF` to the local path before running Step07. The expected
SHA256 checksum is:

```text
83fba3e9b03f0b8c958f3595c6c350adc55f468abf8b0e47b6d5284cfe13a453
```

This is GENCODE release 50, Ensembl release 116, genome build GRCh38.p14. The
GTF header records date 2026-04-08. The full compressed file is about 119 MiB,
so it is not included in Supplemental Data.

## Step09 Source Websites

Cardiomyocyte source data:

```text
https://singlecell.broadinstitute.org/single_cell/study/SCP1303/single-nuclei-profiling-of-human-dilated-and-hypertrophic-cardiomyopathy#study-download
```

This is the Broad Single Cell Portal entry for Chaffin et al., Nature 2022:

```text
https://doi.org/10.1038/s41586-022-04817-8
```

HLCA source data:

```text
https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293
https://data.humancellatlas.org/hca-bio-networks/lung/atlases/lung-v1-0
https://datasets.cellxgene.cziscience.com/5f863718-02a6-46cb-83e7-52be988b915b.h5ad
https://datasets.cellxgene.cziscience.com/688185ad-11c2-4172-a53a-f4f1f4076860.h5ad
```

These are the CELLxGENE collection and HCA atlas page for Sikkema et al.,
Nature Medicine 2023:

```text
https://doi.org/10.1038/s41591-023-02327-2
```

Step09 expression-projection inputs:

```text
external_artifacts/cardiomyocyte/sample_heart_data.h5ad
external_artifacts/hlca_banovich_kropski/banovich_hlca_log_normalized_X_matched_genes_with_annlevels_csr.npz
```

These are prepared expression artifacts, not public source files shipped with
the GitHub repository. The cardiomyocyte H5AD is about 633 MiB and the prepared
Banovich/Kropski HLCA CSR NPZ is about 1.31 GiB. They cannot be placed in the
30 MB Supplemental Data package.

For the cardiomyocyte artifact, download these SCP1303 files into:

```text
external_artifacts/cardiomyocyte/scp1303/
```

Required files:

```text
DCM_HCM_Expression_Matrix_V1.mtx
DCM_HCM_Expression_Matrix_barcodes_norm_V1.tsv
DCM_HCM_Expression_Matrix_genes_norm_V1.tsv
DCM_HCM_MetaData_V1.txt
DCM_HCM_UMAP_V1.txt
```

`DCM_HCM_Expression_Matrix_V1.mtx` is already log-normalized CellBender
expression as provided by SCP1303. MESIC does not perform another expression
normalization step before projection.

Then run:

```bash
python pipeline/step09_expression_projection/scripts/prepare_cardiomyocyte_h5ad_from_scp1303.py
```

The 15,846 selected cardiomyocyte cell IDs are tracked under:

```text
supplemental_data/step09_cardiomyocyte_sample/
```

For the HLCA artifact, download the versioned HLCA core H5AD into:

```text
external_artifacts/hlca_core/hlca_lung_v1_0_core_584944cells.h5ad
```

Source version:

```text
CELLxGENE collection_id = 6f6d381a-7701-4781-935c-db10d30de293
CELLxGENE collection_version_id = 3e480820-4fd0-4722-84e3-4602f8c28a70
CELLxGENE dataset_id = 066943a2-fdac-4b29-b348-40cede398e4e
CELLxGENE dataset_version_id = 688185ad-11c2-4172-a53a-f4f1f4076860
```

For the HLCA core H5AD, MESIC uses the processed/log-normalized `X` matrix and
does not perform another expression normalization step before projection.

Then run:

```bash
python pipeline/step09_expression_projection/scripts/prepare_hlca_banovich_kropski_csr_from_hlca_core.py
```

Current submission caveat: both Step09 expression inputs can now be regenerated
from public source downloads plus upstream pipeline outputs and, for the
cardiomyocyte branch, one small Supplemental Data cell list. The heavy
preparation jobs were not rerun during this audit, so we should describe them
as source-tree specified and dry-run validated, not empirically rerun-confirmed.
