# biowulf20260707_task004

Purpose: rerun the GenePT-style current NCBI summary scrape with a fixed parser
for the current NCBI Gene page layout.

Task003 completed structurally but returned zero summaries because the old
GenePT-style selector, `div.rprt-section.gene-summary`, no longer matches the
current NCBI HTML. Task004 first smoke-tests extraction on known genes, then
runs the same 1000-row chunked scrape if the smoke test passes.

Outputs go to:

```text
results/ncbi_rescrape_1000chunks_fixed_parser/
```

## Setup

```bash
cd /data/$USER/GeneSPAR/GeneSPARbiowulf/biowulf20260707_task004

unset TASK_DIR
unset GENESPAR_ROOT
unset PYTHON_BIN

source config.sh
export TASK_DIR=$(pwd)
export GENESPAR_ROOT=/data/$USER/GeneSPAR
export PYTHON_BIN=/data/$USER/venvs/geneembed/bin/python

$PYTHON_BIN check_inputs.py
```

## Reuse Mapping From Task003

```bash
mkdir -p results/ncbi_rescrape_1000chunks_fixed_parser

cp /data/$USER/GeneSPAR/GeneSPARbiowulf/biowulf20260707_task003/results/ncbi_rescrape_1000chunks/gene_to_ncbi_id_mapping.tsv \
  results/ncbi_rescrape_1000chunks_fixed_parser/gene_to_ncbi_id_mapping.tsv

cp /data/$USER/GeneSPAR/GeneSPARbiowulf/biowulf20260707_task003/results/ncbi_rescrape_1000chunks/gene_to_ncbi_id_mapping_summary.json \
  results/ncbi_rescrape_1000chunks_fixed_parser/gene_to_ncbi_id_mapping_summary.json
```

## Smoke Test

Run this before submitting swarm:

```bash
$PYTHON_BIN smoke_test_parser.py
cat results/ncbi_rescrape_1000chunks_fixed_parser/smoke_test_parser.json
```

Proceed only if several genes return `"summary_found": true` with real summary
text in `summary_preview`.

## Submit

```bash
$PYTHON_BIN make_fetch_swarm.py
mkdir -p logs

swarm -f task004_ncbi_rescrape_1000chunks_fixed_parser.swarm \
  -t 1 \
  -g 2 \
  --time=00:30:00 \
  --logdir logs
```

## Monitor

```bash
find results/ncbi_rescrape_1000chunks_fixed_parser/chunks -name 'chunk_*_of_1000.json' | wc -l
grep -R "Traceback\|Error\|error\|Exit status\|Killed\|TIMEOUT\|CANCELLED" logs | head -100
```

## Collect

```bash
$PYTHON_BIN collect_compare_ncbi.py
cat results/ncbi_rescrape_1000chunks_fixed_parser/summary/ncbi_current_vs_genept_released_summary.tsv
```

Copy back:

```text
results/ncbi_rescrape_1000chunks_fixed_parser/summary/
results/ncbi_rescrape_1000chunks_fixed_parser/gene_to_ncbi_id_mapping_summary.json
results/ncbi_rescrape_1000chunks_fixed_parser/smoke_test_parser.json
```
