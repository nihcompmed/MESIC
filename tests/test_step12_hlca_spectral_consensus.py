from __future__ import annotations

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
README = ROOT / "pipeline" / "step12_hlca_spectral_consensus" / "README.md"


def normalize(text: str) -> str:
    return " ".join(text.split())


def test_step12_spectral_consensus_provenance_is_documented() -> None:
    text = README.read_text()
    normalized = normalize(text)
    required = [
        "executable auxiliary spectral consensus branch used for Figure 5 panel B",
        "not on supplementary PDF prose",
        "n_neighbors = 30,40",
        "seeds = 1..1000",
        "total partitions = 2000",
        "pairwise ARI comparisons per setting = 499500",
        "numpy = 2.2.6",
        "scikit-learn = 1.7.2",
        "8a86bff0f56e5a283c04bbe0e8c74e483225c85bb4c5694bd910992ee57c03ce",
        "C5 -> C6",
        "zero mismatches",
        "submit_step12s_spectral_precompute.sh",
        "submit_step12s_spectral_assignment.sh",
        "submit_step12s_spectral_consensus.sh",
        "full 1,000-seed spectral rerun is computationally heavy",
    ]
    for snippet in required:
        assert normalize(snippet) in normalized
