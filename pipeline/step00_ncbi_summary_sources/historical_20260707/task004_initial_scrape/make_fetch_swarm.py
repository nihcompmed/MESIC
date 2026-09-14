#!/usr/bin/env python
from pathlib import Path


N_CHUNKS = 1000
SLEEP_SECONDS = 0.05
OUT_BASE = "results/ncbi_rescrape_1000chunks_fixed_parser"


def main():
    lines = []
    for i in range(N_CHUNKS):
        lines.append(
            "bash run_fetch_one_chunk.sh "
            f"{i} {N_CHUNKS} {SLEEP_SECONDS} {OUT_BASE}"
        )
    path = Path("task004_ncbi_rescrape_1000chunks_fixed_parser.swarm")
    path.write_text("\n".join(lines) + "\n")
    print(f"wrote {path} with {len(lines)} rows")


if __name__ == "__main__":
    main()
