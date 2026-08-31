# Citation-Supported Interpretation of HLCA Multiclass Elastic-Net Components

Date: 2026-08-24

Input model: six-class Enet-multinomial logistic regression over GeneSPAR
components. The local run has held-out balanced accuracy 0.9851. The table
below interprets the strict support ranking, which combines the
class-vs-global component shift with the pairwise coefficient margin to the
nearest competing class.

Important sign note: "low component score support" means the cluster is driven
by the negative side of that GeneSPAR axis. This matters for L5: C20 is
annotated as sperm flagellum, and L5 cells are strongly negative on that axis,
so the multiclass model uses the negative cilia/flagellum orientation.

## Summary

| Cluster | Main multiclass support | Citation-supported interpretation | Strength |
|---|---|---|---|
| L1 | low C43, low C30, high C33/C47/C23 | Mostly a non-epithelial/myeloid contrast, not a clean macrophage program | Weak-to-moderate |
| L2 | high C26/C03, low C47/C18/C32/C23 | Mixed vascular/stromal/alveolar remains the best description; component story is diffuse | Weak |
| L3 | low C15/C35/C05, high C18/C44 | AT2/epithelial support through lipid/surfactant biology and exclusion of ciliary programs | Moderate |
| L4 | high C46/C22/C21/C12, low C07/C29 | Lymphoid support is strong: antigen handling plus kinase/transcriptional activation | Strong |
| L5 | low C20, low C50, smaller C07/C09/C41 | Multiciliated airway support is strong; C20/C50 are motile-cilia/basal-body axes | Strong |
| L6 | high C40/C14/C29, low C03/C09/C42 | Myeloid subtype support through mitochondrial metabolism, glycosylation, and immune state | Moderate-to-strong |

## L1

L1 is compositionally myeloid in the local HLCA metadata, but the multiclass
component support is not a clean macrophage signature. The strongest strict
drivers are low C43, labeled keratin filament/GTPase activator, and low C30,
respiratory electron transport, followed by high C33, high C47, and high C23.

The interpretable part is mostly negative: low keratin support is consistent
with separating myeloid cells from epithelial clusters, because keratins are
intermediate-filament proteins of epithelial cells and contribute to epithelial
polarity and tissue mechanics. The macrophage label itself is better supported
by the local cell-type composition and HLCA annotation than by these top
components. Alveolar macrophage biology is real and lung-specific, but this
multiclass model is not giving us a canonical macrophage marker axis.

Verdict: citeable as a non-epithelial/myeloid contrast, not as a direct
macrophage-mechanism result.

## L2

L2 is mixed in the local metadata: vascular, stromal, alveolar, lymphatic
endothelial, and smaller immune fractions. The strict support ranking is
correspondingly diffuse: high C26 snoRNA, high C03 innate immune response, and
low C18/C47/C32/C23. C11 calcium signaling appears in the high-score driver
ranking but not the strict top support list.

There is literature support for endothelial metabolism and calcium signaling in
angiogenesis and vascular behavior, but the L2 component set is not specifically
endothelial. High C03 also warns that this is not a pure vascular explanation.
The safest interpretation is that the multiclass model separates L2 as a mixed
vascular/stromal/alveolar compartment using broad RNA-processing, innate-immune,
and metabolic contrasts.

Verdict: weak. Do not present L2 as having a crisp GeneSPAR biological driver.

## L3

L3 is AT2-dominant alveolar epithelium in the local metadata. The strict support
list is partly negative: low C35 microtubule/centriolar satellite helps separate
L3 from the multiciliated L5 axis, and low C05/C15 also contribute. The more
biologically useful positive support is C18 steroid/lipid metabolism, with C08
fatty-acid metabolism also appearing in the high-score driver list.

That is consistent with AT2 biology. AT2 cells synthesize, package, secrete, and
recycle pulmonary surfactant through lamellar bodies, so lipid/metabolic and
trafficking axes are plausible. This is still not a marker-gene style AT2
interpretation; it is an epithelial lipid/transport contrast plus exclusion of
ciliary programs.

Verdict: moderate. The citation-supported story is AT2 lipid/surfactant biology
and separation from multiciliated/ciliary axes.

## L4

L4 has the cleanest non-L5 interpretation. The strict drivers include high C46
transcriptional regulation, high C22 serine/threonine kinase/phosphorylation,
and high C21 immunoglobulin/peptide antigen binding. These map well onto
lymphoid biology: T-cell activation depends on TCR-linked signaling cascades
with kinase/phosphorylation events, and adaptive immune responses depend on
antigen processing/presentation and peptide-MHC recognition. The C21 label also
fits B/plasma-cell and antigen-recognition components in this mixed lymphoid
cluster.

Verdict: strong. L4 can be described as a lymphoid cluster driven by antigen
recognition/presentation and activation-signaling axes, with broad
transcriptional regulation.

## L5

L5 remains the strongest case. The strict support is dominated by low C20 sperm
flagellum and low C50 basal-body anchoring/epithelial structural signal. The
sign is important: row-iterPR already showed that C20 and C50 are selected
almost entirely on the negative side for L5. Thus the model is not claiming
"sperm cells"; it is using the negative orientation of a motile
cilia/flagellum axis.

This is biologically well supported. Multiciliated airway epithelial cells are
post-mitotic epithelial cells with many motile cilia, and motile cilia share
axonemal, microtubule, basal-body, and dynein-associated machinery with sperm
flagella.

Verdict: strong. L5 is the cleanest citation-supported component interpretation.

## L6

L6 is a smaller myeloid cluster enriched for non-classical monocytes,
macrophages, and DC-like cells in the local metadata. The strict support list is
high C40 mitochondrial ribosome/quality-control, low C03 innate immune response,
low C09 hexosyltransferase, high C14 centriolar satellite, and high C29
RNA/stress response.

The strongest citeable support is C40: macrophage activation and immune
function are closely tied to mitochondrial metabolism. C09 is also plausible
because inflammation and monocyte/macrophage behavior are modulated by
glycosylation state, including glycosylated adhesion and immune-interaction
systems. But this is not a canonical macrophage marker panel. It is better
described as a myeloid metabolic/immune-state contrast, separating L6 from L1
and the other broad lineages.

Verdict: moderate-to-strong for a myeloid metabolic/immune-state interpretation,
not for a simple "macrophage marker" interpretation.

## Citations

- Sikkema et al. 2023, integrated Human Lung Cell Atlas: https://doi.org/10.1038/s41591-023-02327-2
- Hussell and Bell 2014, alveolar macrophage plasticity in lung context: https://doi.org/10.1038/nri3600
- Jacob et al. 2018, keratin intermediate filaments in epithelial cells: https://doi.org/10.1101/cshperspect.a018275
- Oriolo et al. 2007, intermediate filaments and epithelial polarity: https://doi.org/10.1016/j.yexcr.2007.02.030
- Eelen et al. 2018, endothelial cell metabolism: https://doi.org/10.1152/physrev.00001.2017
- Moccia et al. 2019, endothelial calcium signaling in angiogenesis/vasculogenesis: https://doi.org/10.3390/ijms20163962
- Andreeva et al. 2007, surfactant secretion in alveolar type II cells: https://doi.org/10.1152/ajplung.00112.2007
- Ebnet and Gerke 2022, Rho/Rab GTPases in epithelial polarity and trafficking: https://doi.org/10.3389/fcell.2022.948013
- Hwang et al. 2020, TCR signaling pathways in T-cell activation: https://doi.org/10.1038/s12276-020-0435-8
- Pishesha et al. 2022, antigen processing and presentation: https://doi.org/10.1038/s41577-022-00707-2
- Brooks and Wallingford 2014, multiciliated cells: https://doi.org/10.1016/j.cub.2014.08.047
- Nassef et al. 2021, mitochondrial metabolism in macrophages: https://doi.org/10.1152/ajpcell.00126.2021
- Radovani and Gudelj 2022, N-glycosylation and inflammation: https://doi.org/10.3389/fimmu.2022.893365
