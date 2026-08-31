# Step08 External Gene-Set Snapshots

This folder contains the GMT snapshots used by Step08 annotation enrichment:

- GO Biological Process from a `HUMAN-uniprot.gaf` conversion.
- GO Molecular Function from a `HUMAN-uniprot.gaf` conversion.
- GO Cellular Component from a `HUMAN-uniprot.gaf` conversion.
- Reactome pathway GMT.
- RNAcentral/HGNC joined RNA gene-set GMT.

The files were copied from an older local interpretation-staging folder, but
the GMT files themselves are database-derived snapshots and are tracked here
directly. The public Step08 enrichment run uses the current Step06 seed021
component cores and the 21,788-gene modeled background.

Step08 records SHA256 checksums in:

```text
results/step08_annotation_enrichment/step08_wrapper_metadata.json
```
