#!/usr/bin/env python
"""Audit Step08 component labels against recurring NCBI summary-text phrases.

Inputs:
  * the Step01 21,788-gene cleaned NCBI summary table
  * the Step06 long component-core gene table
  * Step08 component card-display and theme-summary tables

Outputs are written to `results/step08_annotation_enrichment/` by default:
  * `component_summary_text_phrase_enrichment.tsv`
  * `component_summary_text_phrase_audit.tsv`
  * `resolved_component_summary_text_phrase_classification.tsv`

This script is a sanity audit, not a second annotation method. It checks whether
the labels assigned from external gene-set enrichment are echoed by recurring
words/phrases in the source NCBI summaries, and it records a conservative manual
classification for resolved components whose strongest text signal is biological
content, boilerplate/name-template text, or a mixed case.
"""

from __future__ import annotations

import math
import os
import re
from collections import Counter
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
INPUT_TSV = Path(
    os.environ.get(
        "INPUT_TSV",
        ROOT
        / "results/step01_ncbi_summary_pubmedbert_input/n21788_geneSPAR-2026-current-summary-only_no-alias-rescue_citations-kept_external-download-cleaned.tsv",
    )
)
CORE_LONG_TSV = ROOT / "results/step06_component_core_genes/selected_component_core_genes_long.tsv"
ANNOTATION_DIR = Path(
    os.environ.get(
        "ANNOTATION_ENRICHMENT_OUTBASE",
        ROOT / "results/step08_annotation_enrichment",
    )
)
CARD_TSV = ANNOTATION_DIR / "component_card_display_table.tsv"
THEME_TSV = ANNOTATION_DIR / "component_theme_summary.tsv"

OUT_PHRASES = ANNOTATION_DIR / "component_summary_text_phrase_enrichment.tsv"
OUT_AUDIT = ANNOTATION_DIR / "component_summary_text_phrase_audit.tsv"
OUT_RESOLVED_CLASSIFICATION = (
    ANNOTATION_DIR / "resolved_component_summary_text_phrase_classification.tsv"
)

STOPWORDS = set(
    """
    a an the and or but if then else this that these those of to in on at by for
    from with without within into onto as is are was were be been being it its
    their his her they them than which who whose via using use used including
    include includes several more most less other each both all not no can may
    might must should would could there here under over after before during
    through per about
    """.split()
)

GENERIC_CONTENT_WORDS = set(
    """
    gene genes protein proteins predicted located active involved enables enable
    activity acts act upstream downstream within part cell cells homo sapiens
    human updated summary chromosome chromosomes locus loci record represents copy
    copies member members family families domain containing component components
    process regulation regulated several putative encoded encodes encoding
    """.split()
)


# Manual audit category for the current seed021 resolved components. These are
# intentionally conservative and can be edited after manual review.
RESOLVED_CLASSIFICATION = {
    2: ("real_bio_word", "cytochrome/lipid/retinal words dominate the core texts."),
    3: ("real_bio_word", "defense, innate immune, and Gram-negative/positive bacterium words dominate."),
    4: ("real_bio_word", "serine endopeptidase/proteolysis words dominate despite GO-style syntax."),
    5: ("boilerplate_or_name_template", "Alliance Genome Resources/date text dominates; GTPase term covers only 2/14 genes."),
    6: ("real_bio_word", "transport/transmembrane/plasma-membrane words match the component theme."),
    7: ("real_bio_word", "snRNP and splice-site words dominate."),
    8: ("real_bio_word", "long-chain fatty-acid words dominate."),
    9: ("real_bio_word", "glycosyltransferase and proteoglycan-synthesis words dominate."),
    11: ("real_bio_word", "store-operated calcium entry and channel words dominate."),
    13: ("mid_way", "real TCR/lens/antigen words are present, but the component is biologically mixed and theme coverage is weak."),
    14: ("boilerplate_or_name_template", "located-in localization text dominates; centriolar-satellite theme covers only 3/81 genes."),
    15: ("real_bio_word", "synapse, GABA, and acetylcholine-receptor regulator words dominate."),
    18: ("mid_way", "steroid term passes but covers only 2/11 genes; top repeated text is transmembrane topology."),
    19: ("real_bio_word", "DNA repair, double-strand break, and recombination words dominate."),
    20: ("real_bio_word", "sperm, sperm flagellum, and acrosomal words dominate."),
    21: ("real_bio_word", "T-cell receptor/antigen-recognition paragraph words dominate."),
    22: ("real_bio_word", "kinase, serine/threonine, and phosphate-metabolism words dominate."),
    23: ("boilerplate_or_name_template", "extracellular-region location text covers nearly all genes; feeding term covers only 2/43 genes."),
    24: ("boilerplate_or_name_template", "domain/repeat/name-template text dominates; ubiquitin-ligase term covers only 2/14 genes."),
    25: ("real_bio_word", "pre-miRNA/stem-loop/RISC words dominate almost identically across the core."),
    26: ("real_bio_word", "snoRNA, RNA processing, and nucleolus words dominate almost the whole core."),
    27: ("real_bio_word", "olfactory receptor and GPCR/odorant words dominate."),
    28: ("real_bio_word", "inositol phosphate/bisphosphate/phosphatase words dominate."),
    29: ("mid_way", "heat/mRNA terms pass, but top repeated words are generic role/function/unknown text."),
    30: ("real_bio_word", "respiratory-chain and mitochondrial electron-transport words dominate."),
    31: ("mid_way", "chromatin themes pass, but PubMed/et-al citation language is the strongest repeated text signal."),
    34: ("real_bio_word", "coatomer, coated-vesicle, and mitochondrial-membrane transport words dominate."),
    35: ("real_bio_word", "centrosome, centriolar, and microtubule words dominate."),
    36: ("real_bio_word", "methyltransferase and RNA-cap methylation words dominate."),
    37: ("boilerplate_or_name_template", "generic predicted-binding/ion-binding text dominates; retained themes are weak."),
    38: ("boilerplate_or_name_template", "membrane-location text covers the full core; choline-transporter term covers only 3/212 genes."),
    40: ("real_bio_word", "mitoribosome, subunit, and rRNA words dominate."),
    41: ("real_bio_word", "GTPase regulator and nucleotide-exchange words dominate."),
    42: ("real_bio_word", "histone/chromatin/nucleosome words dominate, with a secondary trafficking theme."),
    43: ("boilerplate_or_name_template", "localization text dominates a broad mixed core; retained themes cover small fractions."),
    44: ("boilerplate_or_name_template", "predicted-active/location text dominates; RNA-catabolic term covers only 2/25 genes."),
    45: ("real_bio_word", "microtubule, mitotic, and spindle words dominate."),
    46: ("real_bio_word", "DNA-binding transcription and RNAPII-specific words dominate."),
    47: ("real_bio_word", "homeobox, Notch, Drosophila, and segmentation words dominate."),
    48: ("mid_way", "specific glycosylation/tRNA words pass, but the component is small and biologically mixed."),
    49: ("real_bio_word", "cullin-RING/ubiquitin-ligase words dominate."),
    50: ("mid_way", "keratin/epidermis disease words are real, but the card mixes epidermis with basal-body anchoring."),
}


def tokens(text: str) -> list[str]:
    return re.findall(r"[a-z0-9]+(?:'[a-z0-9]+)?", str(text).lower())


def document_phrases(words: list[str], raw: bool) -> set[tuple[str, ...]]:
    out: set[tuple[str, ...]] = set()
    for n in range(1, 6):
        for i in range(0, len(words) - n + 1):
            phrase = tuple(words[i : i + n])
            if raw:
                if all(word in STOPWORDS for word in phrase):
                    continue
            else:
                if any(word in STOPWORDS or word in GENERIC_CONTENT_WORDS for word in phrase):
                    continue
                if n == 1 and len(phrase[0]) < 4:
                    continue
            out.add(phrase)
    return out


def hypergeom_tail(k: int, n: int, K: int, N: int) -> float:
    if k <= 0:
        return 1.0
    lower = max(k, n - (N - K))
    upper = min(K, n)
    if lower > upper:
        return 1.0
    denominator = math.lgamma(N + 1) - math.lgamma(n + 1) - math.lgamma(N - n + 1)
    terms = []
    for i in range(lower, upper + 1):
        terms.append(
            math.lgamma(K + 1)
            - math.lgamma(i + 1)
            - math.lgamma(K - i + 1)
            + math.lgamma(N - K + 1)
            - math.lgamma(n - i + 1)
            - math.lgamma(N - K - (n - i) + 1)
            - denominator
        )
    peak = max(terms)
    return min(1.0, math.exp(peak) * sum(math.exp(term - peak) for term in terms))


def build_document_phrase_index(texts: pd.DataFrame, raw: bool):
    docs: dict[str, set[tuple[str, ...]]] = {}
    background = Counter()
    for row in texts.itertuples(index=False):
        phrases = document_phrases(tokens(row.embedding_text_summary_only), raw=raw)
        docs[str(row.gene_name)] = phrases
        background.update(phrases)
    return docs, background


def top_phrases(
    genes: list[str],
    docs: dict[str, set[tuple[str, ...]]],
    background: Counter,
    n_background: int,
    n_top: int = 12,
) -> list[dict[str, object]]:
    n_core = len(genes)
    counts = Counter()
    for gene in genes:
        counts.update(docs.get(gene, set()))

    scored = []
    for phrase, core_count in counts.items():
        if core_count < 2:
            continue
        background_count = background[phrase]
        core_fraction = core_count / n_core
        if core_fraction < 0.08:
            continue
        odds_ratio = (
            (core_count + 0.5)
            / (n_core - core_count + 0.5)
            / (
                (background_count - core_count + 0.5)
                / (n_background - background_count - n_core + core_count + 0.5)
            )
        )
        pvalue = hypergeom_tail(core_count, n_core, background_count, n_background)
        scored.append(
            (
                pvalue,
                -math.log2(max(odds_ratio, 1e-300)),
                -len(phrase),
                -core_count,
                phrase,
                background_count,
                core_fraction,
                background_count / n_background,
                odds_ratio,
            )
        )
    scored.sort()

    selected: list[dict[str, object]] = []
    selected_phrases: list[str] = []
    for pvalue, neg_log_odds, neg_len, neg_count, phrase, background_count, core_fraction, background_fraction, odds_ratio in scored:
        phrase_text = " ".join(phrase)
        if any(f" {phrase_text} " in f" {selected_phrase} " for selected_phrase in selected_phrases):
            continue
        selected.append(
            {
                "phrase": phrase_text,
                "core_doc_count": -neg_count,
                "background_doc_count": background_count,
                "core_doc_fraction": core_fraction,
                "background_doc_fraction": background_fraction,
                "odds_ratio": odds_ratio,
                "pvalue": pvalue,
            }
        )
        selected_phrases.append(phrase_text)
        if len(selected) >= n_top:
            break
    return selected


def fraction_matching(genes: list[str], text_by_gene: dict[str, str], pattern: str) -> float:
    regex = re.compile(pattern, re.IGNORECASE)
    return sum(bool(regex.search(text_by_gene.get(gene, ""))) for gene in genes) / max(len(genes), 1)


def main() -> None:
    texts = pd.read_csv(INPUT_TSV, sep="\t", dtype=str).fillna("")
    core = pd.read_csv(CORE_LONG_TSV, sep="\t")
    card = pd.read_csv(CARD_TSV, sep="\t").fillna("")
    theme = pd.read_csv(THEME_TSV, sep="\t").fillna("")
    text_by_gene = dict(zip(texts["gene_name"].astype(str), texts["embedding_text_summary_only"].astype(str)))

    raw_docs, raw_background = build_document_phrase_index(texts, raw=True)
    content_docs, content_background = build_document_phrase_index(texts, raw=False)

    phrase_rows: list[dict[str, object]] = []
    audit_rows: list[dict[str, object]] = []
    classification_rows: list[dict[str, object]] = []
    n_background = len(texts)

    for component in range(1, 51):
        genes = (
            core.loc[core["component_1based"].astype(int) == component, "gene_symbol"]
            .astype(str)
            .tolist()
        )
        raw = top_phrases(genes, raw_docs, raw_background, n_background)
        content = top_phrases(genes, content_docs, content_background, n_background)
        for mode, items in [("raw", raw), ("content_filtered", content)]:
            for rank, item in enumerate(items, start=1):
                phrase_rows.append(
                    {
                        "component_code": f"C{component:02d}",
                        "component_1based": component,
                        "mode": mode,
                        "rank": rank,
                        **item,
                    }
                )

        card_row = card.loc[card["component_1based"].astype(int) == component].iloc[0]
        theme_rows = theme.loc[theme["component_1based"].astype(int) == component]
        max_theme_fraction = max(
            [float(value) for value in theme_rows["theme_fraction_of_core_genes"].tolist()] or [0.0]
        )
        audit_row = {
            "component_code": f"C{component:02d}",
            "component_1based": component,
            "status": card_row["status"],
            "core_gene_count": len(genes),
            "top_step08_themes": card_row["displayed_theme_labels"],
            "n_supported_themes": int(card_row["n_supported_themes"]),
            "max_theme_fraction": max_theme_fraction,
            "top_raw_phrases": " | ".join(
                f"{item['phrase']} ({item['core_doc_count']}/{len(genes)})" for item in raw[:5]
            ),
            "top_content_phrases": " | ".join(
                f"{item['phrase']} ({item['core_doc_count']}/{len(genes)})" for item in content[:5]
            ),
            "frac_predicted_to": fraction_matching(genes, text_by_gene, r"\bpredicted to\b"),
            "frac_located_in": fraction_matching(genes, text_by_gene, r"\blocated in\b"),
            "frac_act_upstream": fraction_matching(genes, text_by_gene, r"\bact upstream of or within\b"),
            "frac_domain_containing": fraction_matching(genes, text_by_gene, r"\bdomain containing\b"),
            "frac_open_reading_frame": fraction_matching(genes, text_by_gene, r"\bopen reading frame\b"),
            "frac_family_member": fraction_matching(genes, text_by_gene, r"\bfamily member\b"),
            "frac_pubmed_citation": fraction_matching(genes, text_by_gene, r"\bpubmed\b|et al\.?"),
        }
        audit_rows.append(audit_row)

        if str(card_row["status"]) != "Unresolved":
            category, rationale = RESOLVED_CLASSIFICATION[component]
            classification_rows.append(
                {
                    **audit_row,
                    "summary_text_signal_class": category,
                    "classification_rationale": rationale,
                }
            )

    pd.DataFrame(phrase_rows).to_csv(OUT_PHRASES, sep="\t", index=False)
    pd.DataFrame(audit_rows).to_csv(OUT_AUDIT, sep="\t", index=False)
    pd.DataFrame(classification_rows).to_csv(OUT_RESOLVED_CLASSIFICATION, sep="\t", index=False)

    counts = (
        pd.DataFrame(classification_rows)["summary_text_signal_class"]
        .value_counts()
        .sort_index()
        .to_dict()
    )
    print(
        {
            "status": "ok",
            "n_resolved_components": len(classification_rows),
            "classification_counts": counts,
            "phrase_enrichment_tsv": str(OUT_PHRASES),
            "audit_tsv": str(OUT_AUDIT),
            "resolved_classification_tsv": str(OUT_RESOLVED_CLASSIFICATION),
        }
    )


if __name__ == "__main__":
    main()
