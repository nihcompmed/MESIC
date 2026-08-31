# Step00: Gene Universe

Step00 defines the starting human gene-symbol universe used by the text
pipeline.

## Input

The provenance input is the GenePT-released NCBI summary JSON included in this
repository:

```text
data/external_reference_inputs/NCBI_summary_of_genes.json
```

In the local working tree this source file was:

```text
genePT_zenodo/GenePT_embedding_v2/NCBI_summary_of_genes.json
```

The JSON is a dictionary whose keys are gene symbols and whose values are the
GenePT-collected NCBI summary strings.

Expected SHA-256:

```text
3db721b7cfbc35795428c6a7ab4e8a9c59fb5f5ccb8c64af50dd3c97c2d4de2e
```

## Output

Step00 writes:

```text
results/step00_gene_universe/gene_universe_n33703_symbols.txt
results/step00_gene_universe/gene_universe_n33703_symbols.tsv
results/step00_gene_universe/step00_gene_universe_metadata.json
results/step00_gene_universe/step00_checksums.sha256
```

The output symbol order follows the insertion order in the GenePT JSON. That
order is intentionally preserved because later comparison tables were derived
from the same source universe.

## Run

From the repository root:

```bash
python pipeline/step00_gene_universe/scripts/build_gene_universe.py \
  --ncbi-summary-json data/external_reference_inputs/NCBI_summary_of_genes.json \
  --output-dir results/step00_gene_universe
```

The script fails if the parsed universe is not exactly 33,703 unique non-empty
symbols.
