# Step12h Results: HLCA Annotation-Level Agreement

This folder contains the compact output of:

```bash
bash pipeline/step12h_hlca_annlevel_agreement/run_step12h_annlevel_agreement.sh
```

The agreement table reports ARI, AMI, V-measure, homogeneity, and completeness
between final high-confidence Leiden consensus labels and `ann_level_1` through
`ann_level_5`.

The primary comparison treats missing annotation values as an explicit blank
category and uses the same 117,928 confident cells for all five levels.
