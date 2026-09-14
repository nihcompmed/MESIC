"""Record lightweight runtime provenance for Step12 generated artifacts.

Inputs:
    The current Python process, installed package metadata, and thread-related
    environment variables exported by ``step12_env.sh`` or by the calling shell.

Outputs:
    Small dictionaries that callers embed in generated metadata JSON/NPZ
    artifacts. This helper does not generate Leiden results by itself.

Role:
    Shared provenance utility for Step12 sweep, exact-ARI, and consensus
    generation scripts.
"""

from __future__ import annotations

import importlib.metadata as importlib_metadata
import os
import platform
import sys


THREAD_ENV_KEYS = [
    "SWARM_THREADS",
    "EXACT_SWARM_THREADS",
    "CONSENSUS_SWARM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "LOKY_MAX_CPU_COUNT",
]


def threading_report(stage: str) -> dict[str, object]:
    return {
        "stage": stage,
        "python_executable": sys.executable,
        "hostname": platform.node(),
        "thread_environment": {key: os.environ.get(key, "") for key in THREAD_ENV_KEYS},
    }


def package_versions(names: list[str]) -> dict[str, str]:
    versions: dict[str, str] = {"python": platform.python_version()}
    for name in names:
        try:
            versions[name] = importlib_metadata.version(name)
        except importlib_metadata.PackageNotFoundError:
            versions[name] = "not-installed"
    return versions
