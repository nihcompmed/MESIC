# File Policy

This repository is intended to be small enough for ordinary GitHub use while
still allowing readers to rerun the pipeline.

## Tracked

- source code and run wrappers under `pipeline/`;
- small frozen inputs needed for deterministic reruns;
- compact result tables, summaries, manifests, and checksums under `results/`;
- small figure-support files and static workflow assets;
- documentation that tells readers where to obtain external data.

## Not Tracked

- raw expression datasets;
- downloaded model caches;
- generated matrix files;
- full sweep outputs and scheduler logs;
- rendered figures that can be regenerated;
- scratch files, caches, and local notebooks.

## How Missing Files Are Recreated

If a step needs a file that is not present after cloning, check:

1. the step README under `pipeline/stepXX_*`;
2. the matching `results/stepXX_*/README.md`;
3. the matching `results/stepXX_*/expected_outputs.json`;
4. `external_artifacts/README.md` for datasets that must be downloaded
   separately.

Generated files should be written back into the same `results/stepXX_*` folder
used by the repository. That way, a local rerun has the same folder structure as
the GitHub checkout, with additional ignored outputs present locally.

Before committing, verify that no staged file is larger than 20 MB:

```bash
git diff --cached --name-only -z | while IFS= read -r -d '' f; do
  bytes=$(git cat-file -s ":$f")
  if [ "$bytes" -gt 20971520 ]; then
    printf '%s\t%s\n' "$bytes" "$f"
  fi
done
```

The command should print nothing.
