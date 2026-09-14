#!/usr/bin/env python
from pathlib import Path


N_CHUNKS = 500
SLEEP_SECONDS = 0.2
OUT_BASE = "results/ncbi_rescrape_task005_repair"


def main():
    lines = []
    for i in range(N_CHUNKS):
        lines.append(
            "bash run_fetch_one_chunk.sh "
            f"{i} {N_CHUNKS} {SLEEP_SECONDS} {OUT_BASE}"
        )
    path = Path("task005_ncbi_repair_500chunks.swarm")
    path.write_text("\n".join(lines) + "\n")
    print(f"wrote {path} with {len(lines)} rows")


if __name__ == "__main__":
    main()
