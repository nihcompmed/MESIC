#!/usr/bin/env python
"""Record the local Python/JAX environment used for Step04.

The Step04 submit wrapper runs this before submitting the RossPCA sweep. It
does not fit models or validate scientific outputs. It records the Python
executable/version, platform, selected package versions, JAX backend, and JAX
devices to:

    results/step04_rosspca_sweep/step04_environment_audit.json

That JSON is generated local metadata and is ignored by Git unless a specific
release package decides to preserve one final environment audit.
"""
from __future__ import annotations

import importlib.metadata as metadata
import json
import platform
import sys
from pathlib import Path


def version(package: str) -> str:
    try:
        return metadata.version(package)
    except metadata.PackageNotFoundError:
        return "NOT_INSTALLED"


def main() -> None:
    repo_root = Path(__file__).resolve().parents[3]
    outdir = repo_root / "results" / "step04_rosspca_sweep"
    outdir.mkdir(parents=True, exist_ok=True)

    audit = {
        "python_executable": sys.executable,
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "packages": {
            "numpy": version("numpy"),
            "scipy": version("scipy"),
            "scikit-learn": version("scikit-learn"),
            "jax": version("jax"),
            "jaxlib": version("jaxlib"),
            "optax": version("optax"),
            "tqdm": version("tqdm"),
        },
    }

    try:
        import jax

        audit["jax_backend"] = jax.default_backend()
        audit["jax_devices"] = [str(device) for device in jax.devices()]
    except Exception as exc:
        audit["jax_error"] = repr(exc)

    text = json.dumps(audit, indent=2)
    (outdir / "step04_environment_audit.json").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
