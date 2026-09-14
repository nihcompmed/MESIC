from __future__ import annotations

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
COLLECTION_DIR = ROOT / "pipeline" / "step00_ncbi_summary_sources"


def test_step00_ncbi_summary_sources_code_bundle_is_present() -> None:
    required = [
        "README.md",
        "run_frozen_supplemental_step00.sh",
        "run_current_ncbi_ftp_summary_collection.sh",
        "run_current_ncbi_summary_collection.sh",
        "scripts/build_gene_universe.py",
        "scripts/build_ncbi_summary_comparison.py",
        "scripts/build_current_ncbi_ftp_summary_sources.py",
        "scripts/map_symbols_to_ncbi_gene_ids.py",
        "scripts/fetch_ncbi_summary_chunk.py",
        "scripts/collect_current_ncbi_summaries.py",
        "historical_20260707/task004_initial_scrape/prepare_gene_ids.py",
        "historical_20260707/task004_initial_scrape/fetch_ncbi_chunk.py",
        "historical_20260707/task004_initial_scrape/collect_compare_ncbi.py",
        "historical_20260707/task004_initial_scrape/make_fetch_swarm.py",
        "historical_20260707/task004_initial_scrape/run_fetch_one_chunk.sh",
        "historical_20260707/task005_repair/identify_repair_genes.py",
        "historical_20260707/task005_repair/fetch_ncbi_chunk.py",
        "historical_20260707/task005_repair/collect_task005_repair.py",
        "historical_20260707/task005_repair/make_repair_swarm.py",
        "historical_20260707/task006_rescue/prepare_rescue_genes.py",
        "historical_20260707/task006_rescue/fetch_ncbi_rescue_chunk.py",
        "historical_20260707/task006_rescue/collect_task006_rescue.py",
        "historical_20260707/task006_rescue/make_rescue_swarm.py",
        "historical_20260707/table_builders/make_gene_summary_comparison_table.py",
        "historical_20260707/table_builders/make_genespar_2026_summary_only_embedding_input.py",
        "historical_20260707/table_builders/make_clean_input.py",
    ]
    missing = [path for path in required if not (COLLECTION_DIR / path).exists()]
    assert not missing, f"Missing Step00 NCBI collection provenance scripts: {missing}"
