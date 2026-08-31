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
```

These are the CELLxGENE collection and HCA atlas page for Sikkema et al.,
Nature Medicine 2023:

```text
https://doi.org/10.1038/s41591-023-02327-2
```

Submission caveat: the Step09 and Step14 expression projections/transfers are
reproducible only if the cardiomyocyte H5AD, HLCA full/core H5AD files, and the
prepared Banovich/Kropski HLCA CSR NPZ are available by data deposition or
another documented source. The GitHub checkout alone is deliberately not large
enough to contain those inputs.
