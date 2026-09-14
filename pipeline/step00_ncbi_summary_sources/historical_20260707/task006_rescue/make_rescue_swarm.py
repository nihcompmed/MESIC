#!/usr/bin/env python
import argparse
import os
from pathlib import Path


def main():
    task_dir = Path(os.environ.get("TASK_DIR", ".")).resolve()
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-chunks", type=int, default=80)
    ap.add_argument("--sleep", type=float, default=1.0)
    ap.add_argument("--timeout", type=float, default=45.0)
    ap.add_argument("--retries", type=int, default=8)
    args = ap.parse_args()
    swarm = task_dir / f"task006_ncbi_rescue_{args.n_chunks}chunks.swarm"
    lines = []
    for i in range(args.n_chunks):
        lines.append(
            f'"$PYTHON_BIN" fetch_ncbi_rescue_chunk.py '
            f'--chunk-index {i} --n-chunks {args.n_chunks} '
            f'--sleep {args.sleep} --timeout {args.timeout} --retries {args.retries}'
        )
    swarm.write_text("\n".join(lines) + "\n")
    print(f"wrote {swarm.name} with {args.n_chunks} rows")


if __name__ == "__main__":
    main()

