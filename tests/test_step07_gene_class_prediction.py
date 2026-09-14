from __future__ import annotations

import ast
import csv
import gzip
import hashlib
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
STEP07 = ROOT / "pipeline" / "step07_gene_class_prediction"
STEP07_RESULTS = ROOT / "results" / "step07_gene_class_prediction"
EXTERNAL_GENCODE_GTF = ROOT / "external_artifacts" / "gencode" / "gencode.v50.annotation.gtf.gz"
SUPPLEMENTAL_GENCODE_DIR = ROOT / "supplemental_data" / "gencode_v50_gene_type_labels"
RESULT_LABELS = (
    STEP07_RESULTS
    / "label_input"
    / "mesic_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv"
)
RESULT_COUNTS = (
    STEP07_RESULTS
    / "label_input"
    / "gencode_v50_ensembl116_gene_type_counts_for_mesic_n21788.tsv"
)
RESULT_PROVENANCE = (
    STEP07_RESULTS
    / "label_input"
    / "gencode_v50_gene_type_label_provenance.json"
)
STEP05_NPZ = (
    ROOT
    / "results"
    / "step05_selected_basis"
    / "genespar_clean_pubmedbert_k50_selected_rosspca_basis.npz"
)

EXPECTED_RAW_GENCODE_SHA = "83fba3e9b03f0b8c958f3595c6c350adc55f468abf8b0e47b6d5284cfe13a453"
EXPECTED_LABEL_SHA = "a4054e170c38d96691dfe155eaa74299e37783bbf737745962d5af7562d3d936"
EXPECTED_COUNT_SHA = "9005fcdb3333e8ad98ed3ecb5474482570eb44879708dffbed843159878727c6"
EXPECTED_FEATURES = ["M", "P"]
EXPECTED_CLASSIFIERS = ["LR", "RF", "XGB"]
EXPECTED_N_SPLITS = 5
EXPECTED_N_REPEATS = 5
EXPECTED_SEED = 20260717
EXPECTED_N_CLEAN_LABELED_GENES = 21674
EXPECTED_N_CLASSES = 13
EXPECTED_LABEL_COUNTS = {
    "protein_coding": 18482,
    "miRNA": 1838,
    "snoRNA": 396,
    "lncRNA": 278,
    "unprocessed_pseudogene": 254,
    "transcribed_unprocessed_pseudogene": 99,
    "IG_V_gene": 72,
    "TR_J_gene": 66,
    "TR_V_gene": 60,
    "snRNA": 49,
    "processed_pseudogene": 40,
    "rRNA": 20,
    "unitary_pseudogene": 20,
}
REQUIRED_RESULT_OUTPUTS = [
    "clean_gencode_v50_pubmedbert_gene_labels.tsv",
    "fold_assignments.tsv.gz",
    "fold_metrics.tsv",
    "label_counts.tsv",
    "metadata.json",
    "paired_m_vs_p_by_fold.tsv",
    "paired_m_vs_p_summary.tsv",
    "per_class_metrics.tsv",
    "predictions.tsv.gz",
    "repeat_pooled_metrics.tsv",
    "summary_by_condition_fold_mean.tsv",
    "summary_by_condition_repeat_pooled.tsv",
]


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def count_gzip_data_rows(path: Path) -> int:
    with gzip.open(path, "rt") as handle:
        return max(sum(1 for _ in handle) - 1, 0)


def module_docstring(path: Path) -> str | None:
    return ast.get_docstring(ast.parse(path.read_text()))


def generated_step07_outputs_present() -> bool:
    return all((STEP07_RESULTS / name).exists() for name in REQUIRED_RESULT_OUTPUTS)


def test_step07_contract_is_documented() -> None:
    readme = (STEP07 / "README.md").read_text()
    readme_flat = " ".join(readme.split())
    checker = (STEP07 / "scripts" / "check_gene_class_results.py").read_text()
    wrapper = (STEP07 / "run_gene_class_prediction.sh").read_text()

    assert "does not use Step06 core-gene tables" in readme_flat
    assert "external_artifacts/gencode/" in readme
    assert "GENCODE_GTF" in readme
    assert "results/step07_gene_class_prediction/label_input/" in readme
    assert "mesic_n21788_gencode_v50_ensembl116_gene_type_by_symbol.tsv" in readme
    assert "gencode.v50.annotation.gtf.gz" in readme
    assert "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz" in readme
    assert EXPECTED_RAW_GENCODE_SHA in readme
    assert "build_gencode_v50_gene_type_labels.py" in readme
    assert "feature == gene" in readme
    assert "21,674 genes across 13 classes" in readme_flat
    assert "RepeatedStratifiedKFold" in readme
    assert "n_splits = 5" in readme
    assert "n_repeats = 5" in readme
    assert "seed = 20260717" in readme
    assert "fold_metrics.tsv" in readme
    assert "predictions.tsv.gz" in readme
    assert "export_table1_gencode_gene_type_prediction_latex.py" in readme
    assert "table1_gencode_gene_type_prediction.tex" in readme
    assert "export_figure2_gene_type_confusion_matrices.py" in readme
    assert "figure2_gene_type_confusion_matrices_row_percent.tsv" in readme
    assert "does not read" in readme
    assert "expected_outputs.json" in readme
    assert "Tracked Step05 selected basis" not in readme
    assert "Tracked GENCODE" not in readme

    assert "expected_outputs.json" in checker
    assert "does not read `results/step07_gene_class_prediction/expected_outputs.json`" in checker
    assert "external_artifacts/gencode/gencode.v50.annotation.gtf.gz" in wrapper
    assert EXPECTED_RAW_GENCODE_SHA in wrapper
    assert "GENCODE_LABEL_OUTDIR" in wrapper
    assert "build_gencode_v50_gene_type_labels.py" in wrapper
    assert "export_table1_gencode_gene_type_prediction_latex.py" in wrapper


def test_step07_scripts_have_reviewer_docstrings() -> None:
    expected_phrases = {
        "build_gencode_v50_gene_type_labels.py": "raw GENCODE",
        "run_gene_class_cv.py": "repeated stratified",
        "run_one_gene_class_fold.py": "per-fold companion",
        "collect_gene_class_cv.py": "Collect optional per-fold",
        "make_gene_class_swarm.py": "optional per-fold swarm",
        "check_gene_class_results.py": "file-contract",
        "export_table1_gencode_gene_type_prediction_latex.py": "manuscript Table 1",
        "export_figure2_gene_type_confusion_matrices.py": "Figure 2 confusion-matrix",
    }
    for filename, phrase in expected_phrases.items():
        doc = module_docstring(STEP07 / "scripts" / filename)
        assert doc is not None, filename
        assert phrase in doc, filename


def test_step07_table1_bridge_renders_latex_from_summary(tmp_path: Path) -> None:
    summary = tmp_path / "summary_by_condition_fold_mean.tsv"
    output = tmp_path / "table1.tex"
    summary.write_text(
        "feature\tclassifier\taccuracy_mean\taccuracy_std\t"
        "balanced_accuracy_mean\tbalanced_accuracy_std\tmacro_f1_mean\tmacro_f1_std\n"
        "M\tLR\t0.9669004236239408\t0.001517499524374833\t"
        "0.5941536765482569\t0.015287684443012959\t"
        "0.5918603044292658\t0.01713964602481913\n"
        "M\tRF\t0.9666697729228774\t0.000991490578774135\t"
        "0.5522584256242999\t0.01655989051693994\t"
        "0.563528398946466\t0.020516181710427652\n"
        "M\tXGB\t0.9689120811331128\t0.0015603920855701578\t"
        "0.5685193023356488\t0.020896846142740184\t"
        "0.5802719709898124\t0.025837730736791666\n"
        "P\tLR\t0.9664021558567779\t0.001302701257557865\t"
        "0.5564492321633945\t0.011861183499609377\t"
        "0.5526648254070561\t0.017570150145004328\n"
        "P\tRF\t0.9663375866049887\t0.0010888305467565153\t"
        "0.549441420662173\t0.016793358897452235\t"
        "0.5602582431978064\t0.02055071451416471\n"
        "P\tXGB\t0.9688474948490756\t0.001411294093729827\t"
        "0.5693675995233204\t0.018788577085528252\t"
        "0.5832670374505143\t0.022624115870560315\n"
    )

    subprocess.run(
        [
            sys.executable,
            str(STEP07 / "scripts" / "export_table1_gencode_gene_type_prediction_latex.py"),
            "--summary-tsv",
            str(summary),
            "--output",
            str(output),
        ],
        check=True,
        capture_output=True,
        text=True,
    )

    text = output.read_text()
    assert "Source:" in text
    assert r"\label{tab:gencode_gene_type_prediction}" in text
    assert (
        r"\(\Mmat\) & Logistic regression & 768 & \(0.9669 \pm 0.0015\) "
        r"& \(0.5942 \pm 0.0153\) & \(0.5919 \pm 0.0171\) \\"
    ) in text
    assert (
        r"\(\Pmat\) & XGBoost & 50 & \(0.9688 \pm 0.0014\) "
        r"& \(0.5694 \pm 0.0188\) & \(0.5833 \pm 0.0226\) \\"
    ) in text
    assert text.index(r"\(\Pmat\) & Logistic regression") < text.index(r"\(\Mmat\) & Random forest")


def test_step07_gencode_is_documented_as_external_download_not_supplemental_data() -> None:
    root_readme = (ROOT / "README.md").read_text()
    external_readme = (ROOT / "external_artifacts" / "README.md").read_text()
    supplemental_readme = (ROOT / "supplemental_data" / "README.md").read_text()

    assert not SUPPLEMENTAL_GENCODE_DIR.exists()
    assert "GENCODE v50 is not included here" in supplemental_readme
    assert "external_artifacts/gencode/gencode.v50.annotation.gtf.gz" in root_readme
    assert "external_artifacts/gencode/gencode.v50.annotation.gtf.gz" in external_readme
    assert "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz" in external_readme
    assert EXPECTED_RAW_GENCODE_SHA in root_readme
    assert EXPECTED_RAW_GENCODE_SHA in external_readme
    assert "119 MiB" in external_readme
    if EXTERNAL_GENCODE_GTF.exists():
        assert sha256_file(EXTERNAL_GENCODE_GTF) == EXPECTED_RAW_GENCODE_SHA


def test_step07_generated_label_inputs_when_present() -> None:
    if not RESULT_LABELS.exists():
        pytest.skip("generated Step07 label input is absent; run the Step07 label builder first")

    assert RESULT_COUNTS.exists()
    assert RESULT_PROVENANCE.exists()
    assert sha256_file(RESULT_LABELS) == EXPECTED_LABEL_SHA
    assert sha256_file(RESULT_COUNTS) == EXPECTED_COUNT_SHA
    assert len(read_tsv(RESULT_LABELS)) == 21788
    assert len(read_tsv(RESULT_COUNTS)) == 27

    provenance = json.loads(RESULT_PROVENANCE.read_text())
    assert provenance["raw_external_source"]["url"].endswith("gencode.v50.annotation.gtf.gz")
    assert provenance["raw_external_source"]["sha256"] == EXPECTED_RAW_GENCODE_SHA
    assert provenance["derivation_script"] == (
        "pipeline/step07_gene_class_prediction/scripts/build_gencode_v50_gene_type_labels.py"
    )
    assert provenance["derived_outputs"]["label_table"]["sha256"] == EXPECTED_LABEL_SHA


def test_step07_label_table_matches_step05_gene_order_when_outputs_exist() -> None:
    if not STEP05_NPZ.exists():
        pytest.skip("generated Step05 canonical NPZ is absent; run Step05 first")
    np = pytest.importorskip("numpy")

    if not RESULT_LABELS.exists():
        pytest.skip("generated Step07 label input is absent; run the Step07 label builder first")

    label_genes = [row["gene"] for row in read_tsv(RESULT_LABELS)]
    with np.load(STEP05_NPZ, allow_pickle=False) as npz:
        basis_genes = np.asarray(npz["genes"]).astype(str).tolist()
    assert label_genes == basis_genes


def test_step07_generated_result_contract_when_outputs_exist() -> None:
    if not generated_step07_outputs_present():
        pytest.skip("generated Step07 outputs are absent; run Step07 first")

    metadata = json.loads((STEP07_RESULTS / "metadata.json").read_text())
    fold_metrics = read_tsv(STEP07_RESULTS / "fold_metrics.tsv")
    per_class = read_tsv(STEP07_RESULTS / "per_class_metrics.tsv")
    paired = read_tsv(STEP07_RESULTS / "paired_m_vs_p_by_fold.tsv")
    repeat_metrics = read_tsv(STEP07_RESULTS / "repeat_pooled_metrics.tsv")
    summary = read_tsv(STEP07_RESULTS / "summary_by_condition_fold_mean.tsv")
    clean_labels = read_tsv(STEP07_RESULTS / "clean_gencode_v50_pubmedbert_gene_labels.tsv")

    assert metadata["repository_step"] == "step07_gene_class_prediction"
    assert metadata["features"] == EXPECTED_FEATURES
    assert metadata["classifiers"] == EXPECTED_CLASSIFIERS
    assert metadata["n_splits"] == EXPECTED_N_SPLITS
    assert metadata["n_repeats"] == EXPECTED_N_REPEATS
    assert metadata["seed"] == EXPECTED_SEED
    assert metadata["n_clean_labeled_genes"] == EXPECTED_N_CLEAN_LABELED_GENES
    assert metadata["n_classes"] == EXPECTED_N_CLASSES

    assert len(fold_metrics) == 150
    assert len(per_class) == 1950
    assert len(paired) == 75
    assert len(repeat_metrics) == 30
    assert len(summary) == 6
    assert len(clean_labels) == EXPECTED_N_CLEAN_LABELED_GENES
    assert count_gzip_data_rows(STEP07_RESULTS / "fold_assignments.tsv.gz") == 541850
    assert count_gzip_data_rows(STEP07_RESULTS / "predictions.tsv.gz") == 650220


def test_step07_label_counts_match_expected_classes_when_outputs_exist() -> None:
    if not generated_step07_outputs_present():
        pytest.skip("generated Step07 outputs are absent; run Step07 first")

    observed = Counter()
    for row in read_tsv(STEP07_RESULTS / "label_counts.tsv"):
        observed[row["gene_type"]] = int(row["n_genes"])
    assert observed == Counter(EXPECTED_LABEL_COUNTS)
    assert sum(observed.values()) == EXPECTED_N_CLEAN_LABELED_GENES


def test_step07_generated_text_outputs_do_not_contain_old_paths() -> None:
    if not generated_step07_outputs_present():
        pytest.skip("generated Step07 outputs are absent; run Step07 first")

    forbidden = ["/data/", "/Users/", "GeneSPARbiowulf", "redopipeline", "seed077"]
    for name in REQUIRED_RESULT_OUTPUTS:
        path = STEP07_RESULTS / name
        if path.suffix in {".json", ".tsv", ".txt", ".md"}:
            text = path.read_text(errors="replace")
            assert not any(token in text for token in forbidden), path
