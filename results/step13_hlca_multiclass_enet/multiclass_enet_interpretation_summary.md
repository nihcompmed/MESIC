# HLCA L1-L6 Multiclass Elastic-Net Logistic Interpretation

Date: 2026-08-24

This run fits an Enet-multinomial logistic regression model over the six
confident HLCA Leiden consensus labels. Coefficients are interpreted after
centering each component coefficient across classes, because only
class-relative logits are meaningful in a softmax model.

## Held-Out Performance

Test balanced accuracy = 0.9851; macro F1 = 0.9712; accuracy = 0.9794; nonzero coefficients in final all-cell fit = 114.

## Top Specific High-Score Drivers

- L1: C33 (0.391; unresolved) | C47 (0.226; segmentation + DNA-binding transcription repressor activity, RNA polymerase II-specific) | C15 (0.187; postsynaptic specialization + regulation of postsynaptic membrane neurotransmitter receptor levels) | C23 (0.162; regulation of feeding behavior) | C31 (0.0794; Chromatin organization + Epigenetic regulation of gene expression)
- L2: C26 (0.621; snoRNA genes) | C03 (0.586; regulation of innate immune response + defense response to Gram-negative bacterium) | C16 (0.359; unresolved) | C24 (0.286; ubiquitin protein ligase activity) | C11 (0.229; store-operated calcium entry + monoatomic cation channel activity) | C20 (0.041; sperm flagellum)
- L3: C44 (0.25; RNA catabolic process) | C18 (0.18; steroid metabolic process) | C06 (0.148; carboxylic acid transport + metal ion transmembrane transporter activity) | C49 (0.148; cullin-RING ubiquitin ligase complex) | C08 (0.124; fatty acid metabolic process) | C02 (0.0751; all-trans retinal binding)
- L4: C21 (1.01; immunoglobulin complex + peptide antigen binding) | C46 (0.862; DNA-binding transcription repressor activity, RNA polymerase II-specific + DNA-binding transcription activator activity, RNA polymerase II-specific) | C22 (0.819; protein serine/threonine kinase activity + phosphate-containing compound metabolic process) | C12 (0.686; unresolved) | C05 (0.427; GTPase activator activity) | C32 (0.0389; unresolved)
- L5: C09 (0.0318; hexosyltransferase activity) | C07 (0.0231; snRNA genes + 3'-5' exonuclease activity) | C41 (0.0142; GTPase regulator activity) | C45 (0.00708; mitotic cell cycle process + fibrillar center)
- L6: C40 (1.56; Mitochondrial ribosome-associated quality control + androgen biosynthetic process) | C14 (0.513; centriolar satellite) | C29 (0.475; nuclear-transcribed mRNA catabolic process + response to heat) | C37 (0.0702; phosphatidylinositol binding + phosphotyrosine residue binding) | C13 (0.0138; structural constituent of eye lens + peptide antigen binding)

## Top Strict Typical Model/Data Support

This uses the sign of the cluster-vs-global mean component deviation
and the pairwise margin to the nearest competing class. It is stricter
than coefficient size alone.

- L1: C43 (0.666; low_component_score_specific_support; keratin filament + GTPase activator activity) | C30 (0.406; low_component_score_specific_support; Respiratory electron transport) | C33 (0.354; high_component_score_specific_support; unresolved) | C19 (0.287; low_component_score_specific_support; DNA recombination + regulation of double-strand break repair via nonhomologous end joining) | C47 (0.209; high_component_score_specific_support; segmentation + DNA-binding transcription repressor activity, RNA polymerase II-specific) | C23 (0.13; high_component_score_specific_support; regulation of feeding behavior)
- L2: C26 (0.577; high_component_score_specific_support; snoRNA genes) | C47 (0.512; low_component_score_specific_support; segmentation + DNA-binding transcription repressor activity, RNA polymerase II-specific) | C18 (0.504; low_component_score_specific_support; steroid metabolic process) | C32 (0.503; low_component_score_specific_support; unresolved) | C23 (0.434; low_component_score_specific_support; regulation of feeding behavior) | C03 (0.327; high_component_score_specific_support; regulation of innate immune response + defense response to Gram-negative bacterium)
- L3: C15 (1.15; low_component_score_specific_support; postsynaptic specialization + regulation of postsynaptic membrane neurotransmitter receptor levels) | C35 (0.79; low_component_score_specific_support; microtubule polymerization or depolymerization + centriolar satellite) | C05 (0.675; low_component_score_specific_support; GTPase activator activity) | C18 (0.191; high_component_score_specific_support; steroid metabolic process) | C44 (0.137; high_component_score_specific_support; RNA catabolic process) | C24 (0.12; low_component_score_specific_support; ubiquitin protein ligase activity)
- L4: C46 (1.32; high_component_score_specific_support; DNA-binding transcription repressor activity, RNA polymerase II-specific + DNA-binding transcription activator activity, RNA polymerase II-specific) | C22 (1.09; high_component_score_specific_support; protein serine/threonine kinase activity + phosphate-containing compound metabolic process) | C21 (0.88; high_component_score_specific_support; immunoglobulin complex + peptide antigen binding) | C07 (0.824; low_component_score_specific_support; snRNA genes + 3'-5' exonuclease activity) | C12 (0.819; high_component_score_specific_support; unresolved) | C29 (0.448; low_component_score_specific_support; nuclear-transcribed mRNA catabolic process + response to heat)
- L5: C20 (12.5; low_component_score_specific_support; sperm flagellum) | C21 (0.737; low_component_score_specific_support; immunoglobulin complex + peptide antigen binding) | C50 (0.319; low_component_score_specific_support; structural constituent of skin epidermis + Anchoring of the basal body to the plasma membrane) | C07 (0.0413; high_component_score_specific_support; snRNA genes + 3'-5' exonuclease activity) | C09 (0.0214; high_component_score_specific_support; hexosyltransferase activity) | C41 (0.0184; high_component_score_specific_support; GTPase regulator activity)
- L6: C40 (3.23; high_component_score_specific_support; Mitochondrial ribosome-associated quality control + androgen biosynthetic process) | C03 (1.2; low_component_score_specific_support; regulation of innate immune response + defense response to Gram-negative bacterium) | C09 (1.18; low_component_score_specific_support; hexosyltransferase activity) | C14 (0.952; high_component_score_specific_support; centriolar satellite) | C29 (0.778; high_component_score_specific_support; nuclear-transcribed mRNA catabolic process + response to heat) | C42 (0.474; low_component_score_specific_support; structural constituent of chromatin + endoplasmic reticulum to Golgi vesicle-mediated transport)

## Caveat

This is a discriminative six-way model. It is more comprehensive than six
separate one-vs-rest fits, but coefficient interpretation is still not a
cell-state mechanism by itself. Components shared across related clusters
can be downweighted even when they are biologically real.

## Inputs

- Z NPZ: `results/step09_expression_projection/hlca_banovich_kropski/banovich_newP_corefiltered_for_leiden_precompute.npz`
- Obs TSV: `results/step12_hlca_leiden_consensus/consensus/final_labels/final_consensus_labels_threshold_0p95.tsv`
- Feature key: `X_leiden`
- Label column: `leiden_final_label`
- Class weight: `balanced`
