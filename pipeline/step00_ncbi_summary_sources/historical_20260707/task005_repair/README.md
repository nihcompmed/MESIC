# biowulf20260707_task005

Purpose: targeted repair of task004 current-NCBI scrape rows that were either
symbol-only or polluted with NCBI UI/error text.

Task004 smoke-tested correctly, but the full high-parallel scrape produced some
HTTP 200 UI/error pages that looked like:

```text
Summary (text) Tabular ... Choose Destination ... An error has occured ...
```

Task005 uses a stricter parser that rejects those UI markers. It first creates a
repair-only mapping from task004, then prints before/after smoke-test previews
for eyeballing before swarm submission.

## Setup

```bash
cd /data/$USER/GeneSPAR/GeneSPARbiowulf/biowulf20260707_task005

unset TASK_DIR
unset GENESPAR_ROOT
unset PYTHON_BIN

source config.sh
export TASK_DIR=$(pwd)
export GENESPAR_ROOT=/data/$USER/GeneSPAR
export PYTHON_BIN=/data/$USER/venvs/geneembed/bin/python

$PYTHON_BIN check_inputs.py
```

## Identify Repair Genes

```bash
$PYTHON_BIN identify_repair_genes.py
cat results/ncbi_rescrape_task005_repair/repair_gene_summary.tsv
head -20 results/ncbi_rescrape_task005_repair/repair_gene_examples.tsv
```

## Smoke Test Before/After

This is the gate before swarm submission.

```bash
$PYTHON_BIN smoke_compare_repair.py
cat results/ncbi_rescrape_task005_repair/smoke_compare_repair.tsv
```

Eyeball `before_preview` versus `after_preview`. Good signs:

- `before_preview` may contain `Summary (text) Tabular...`
- `after_preview` should contain a real biological summary or be blank if no
  summary exists.
- `after_preview` should not contain UI markers.

## Submit Repair Swarm

Only submit after the smoke test looks good.

```bash
$PYTHON_BIN make_repair_swarm.py
mkdir -p logs

swarm -f task005_ncbi_repair_500chunks.swarm \
  -t 1 \
  -g 2 \
  --time=00:45:00 \
  --logdir logs
```

## Monitor

```bash
find results/ncbi_rescrape_task005_repair/chunks -name 'chunk_*_of_500.json' | wc -l
grep -R "Traceback\|Error\|error\|Exit status\|Killed\|TIMEOUT\|CANCELLED" logs | head -100
```

## Collect

```bash
$PYTHON_BIN collect_task005_repair.py
cat results/ncbi_rescrape_task005_repair/summary/ncbi_task005_repaired_current_vs_genept_released_summary.tsv
```

Copy back:

```text
results/ncbi_rescrape_task005_repair/repair_gene_summary.*
results/ncbi_rescrape_task005_repair/smoke_compare_repair.*
results/ncbi_rescrape_task005_repair/summary/
results/ncbi_rescrape_task005_repair/NCBI_summary_of_genes_current_rescrape_task005_repaired.json
```
