# Step02: PubMedBERT Embedding

Step02 embeds the Step01 cleaned 21,788-gene NCBI summary table into the dense
PubMedBERT matrix `M`.

Step01 owns all summary-text cleaning, including the 43 NCBI Datasets
download-package repairs. Step02 should not change text content; it validates
the Step01 TSV, embeds the `embedding_text_summary_only` column, and merges
chunk outputs.

## Input

Run Step01 first so this generated local TSV exists:

```text
results/step01_ncbi_summary_texts/
  n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv
```

Expected input SHA-256:

```text
65fc3b5b4a7158835d6a75c15f2f1b841668148393e90b06574cfc48034c854a
```

## Embedding Configuration

```text
model_name = microsoft/BiomedNLP-PubMedBERT-base-uncased-abstract-fulltext
model_revision = e1354b7a3a09615f6aba48dfad4b7a613eef7062
pooling = attention-mask mean of final hidden states
max_length = 512
batch_size = 32
n_chunks = 20
stored_dtype = float32
historical Biowulf run used fp16 on CUDA for model inference
```

The model revision was recovered from the Biowulf HuggingFace cache on
2026-08-30. `refs/main` pointed to the single cached snapshot
`e1354b7a3a09615f6aba48dfad4b7a613eef7062`; the snapshot files were cached on
2026-07-05, before the historical Step02 embedding run on 2026-08-21.
The audit record is `biowulf_environment_20260830.txt`.

Historical Biowulf package versions:

```text
python = 3.9
transformers = 4.57.6
huggingface_hub = 0.36.2
torch = 2.8.0
numpy = 2.0.2
```

## Run On Biowulf

From the repository root:

```bash
source pipeline/step02_pubmedbert_embedding/step02_env.sh
bash pipeline/step02_pubmedbert_embedding/submit_pubmedbert_embedding.sh
```

This submits:

```text
pipeline/step02_pubmedbert_embedding/jobs/check_input.sbatch
pipeline/step02_pubmedbert_embedding/jobs/embed_pubmedbert_array.sbatch
pipeline/step02_pubmedbert_embedding/jobs/merge_pubmedbert_m.sbatch
```

Important environment overrides:

```text
PYTHON_BIN
HF_HOME
TRANSFORMERS_CACHE
PUBMEDBERT_MODEL_REVISION
N_CHUNKS
BATCH_SIZE
MAX_LENGTH
PUBMEDBERT_USE_FP16
OVERWRITE_CHUNKS
```

## Manual Commands

Validate the Step01 input:

```bash
python pipeline/step02_pubmedbert_embedding/scripts/check_step02_input.py
```

Run one chunk:

```bash
python pipeline/step02_pubmedbert_embedding/scripts/embed_pubmedbert_chunk.py \
  --chunk-index 0 \
  --n-chunks 20
```

After all chunks exist, merge and validate:

```bash
python pipeline/step02_pubmedbert_embedding/scripts/merge_pubmedbert_chunks.py
python pipeline/step02_pubmedbert_embedding/scripts/check_pubmedbert_m.py
```

## Output

Generated local output:

```text
results/step02_pubmedbert_embedding/
  genespar_2026_summary_only_external_download_cleaned_n21788_pubmedbert_dense.npz
  chunks/
  summary/
```

The merged NPZ stores:

```text
genes
embeddings
raw_embeddings
source_indices
token_lengths
```

Expected matrix content:

```text
n_genes = 21788
embedding_dim = 768
first_gene = LINC00115
last_gene = ZXDB
token_length_min = 6
token_length_median = 75
token_length_max = 512
```

These generated outputs may remain in the local working copy but are ignored by
Git. The tracked manifest in `results/step02_pubmedbert_embedding/` records the
observed current checksums and validation facts.
