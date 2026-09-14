# biowulf20260707_task006

Purpose: rescue the 498 genes from task005 where the released GenePT JSON had
a functional NCBI summary but the task005 current-NCBI scrape ended as
symbol-only.

Diagnosis from task005: at least `ALG14` and `RNPC3` had correct NCBI Gene IDs
but received `status_code=500` during the chunked fetch, while browser checks
show their current NCBI pages do contain summaries. Therefore the task005
"current missing" count is not biologically interpretable until this rescue
pass is run.

This task:

1. Builds a rescue mapping from task005 all-gene comparison plus task005
   `gene_to_ncbi_id_mapping.tsv`.
2. Re-fetches only the rescue genes with more retries and retry-on-parse-miss.
3. Merges successful rescue rows into task005's repaired JSON.
4. Recomputes the released-vs-current summary.

Recommended Biowulf flow:

```bash
cd /data/$USER/GeneSPAR/GeneSPARbiowulf/biowulf20260707_task006
unset TASK_DIR GENESPAR_ROOT PYTHON_BIN
source config.sh
export TASK_DIR=$(pwd)
export GENESPAR_ROOT=/data/$USER/GeneSPAR
export PYTHON_BIN=/data/$USER/venvs/geneembed/bin/python

$PYTHON_BIN check_inputs.py
$PYTHON_BIN prepare_rescue_genes.py
$PYTHON_BIN smoke_rescue.py
```

If the smoke test recovers `ALG14` and `RNPC3`, submit:

```bash
$PYTHON_BIN make_rescue_swarm.py --n-chunks 80
mkdir -p logs
swarm -f task006_ncbi_rescue_80chunks.swarm \
  -t 1 \
  -g 2 \
  --time=01:00:00 \
  --logdir logs
```

Monitor:

```bash
find results/ncbi_rescrape_task006_rescue/chunks -name 'chunk_*_of_080.json' | wc -l
grep -R "Traceback\|Error\|error\|Exit status\|Killed\|TIMEOUT\|CANCELLED" logs | head -100
```

Collect:

```bash
$PYTHON_BIN collect_task006_rescue.py
cat results/ncbi_rescrape_task006_rescue/summary/ncbi_task006_rescued_current_vs_genept_released_summary.tsv
```

