# DKD v4 progression, immune, MR and formula-demotion report

## Purpose

Version 4 relocates the manuscript's main argument from formula-target prediction to:

1. disease progression and independent external validation;
2. immune microenvironment remodeling;
3. preservation of endothelial-podocyte directional architecture;
4. exploratory genetic sensitivity analysis;
5. formula databases as a final, bounded annotation layer.

## Dataset status

- GSE30529 series matrix was downloaded to `data/GSE30529_series_matrix.txt.gz`, size 2,435,276 bytes, with a valid gzip header and complete GEO series-matrix content.
- GSE30529 contains 22 microdissected tubulointerstitial samples: 12 controls and 10 DKD samples. All 22 samples were classified and all 41 requested genes were detected.
- GSE30528 contains 22 samples: 13 controls and 9 DKD.
- GSE96804 contains 61 samples: 20 controls and 41 DKD.
- GSE142025 contains 36 samples: 9 controls, 6 early DKD and 21 advanced DKD.

GSE30529 is tubulointerstitial and was not pooled with the three glomerular cohorts.

## Single-cell-reference deconvolution

- Reference: GSE131882 Harmony/Leiden labels.
- Reference cell types: podocyte, endothelial, mesangial, proximal tubule, loop of Henle, distal tubule, collecting duct, fibroblast, myeloid, T/NK and B/plasma.
- Marker-constrained NNLS used 38 shared marker genes.
- A marker-score model without NNLS was run as an orthogonal sensitivity analysis.
- The analysis is reference-based deconvolution, not transcriptome-wide RCTD or cell2location.

### Four-cohort immune effects

| Signal | Pooled Hedges g (95% CI) | I² | Interpretation |
|---|---:|---:|---|
| B/plasma fraction | 1.14 (0.76 to 1.52) | 0 | Most reproducible immune signal |
| B/plasma marker score | 0.97 (0.60 to 1.34) | 0 | Sensitivity analysis concordant |
| Myeloid fraction | 0.58 (0.22 to 0.94) | 0 | Smaller but consistent |
| Myeloid marker score | 1.20 (0.22 to 2.19) | 0.83 | Supportive, heterogeneous |
| T/NK fraction | 0.14 (−0.29 to 0.58) | 0.29 | Not consistent |
| T/NK marker score | 0.20 (−0.45 to 0.86) | 0.68 | Not consistent |

## Progression-associated score

Features: VEGFA–KDR, EDN1–EDNRA, myeloid fraction, B/plasma fraction and T/NK fraction.

| Model | GSE142025 LOO | GSE30528 | GSE30529 | GSE96804 |
|---|---:|---:|---:|---:|
| Vascular-only | 0.97 | 0.94 | 0.61 | 0.86 |
| Immune-only | 0.76 | 0.82 | 0.91 | 0.75 |
| Combined deconvolution | 0.96 | 0.94 | 0.79 | 0.86 |

The combined score tracked GSE142025 stage (Spearman rho = 0.81, P = 2.7 × 10−9). VEGFA–KDR was the only coefficient with a bootstrap interval that excluded zero (median −1.35, 95% interval −1.68 to −0.89; 100% same-sign fits). The score is cross-sectional and progression-associated. It is not a time-to-event prognostic model.

Unlabeled transport sensitivity analyses gave external AUCs of 0.93, 0.75 and 0.86 after within-cohort z standardization and 0.94, 0.74 and 0.87 after rank normalization. Calibration was not assessed.

## Exploratory Mendelian randomization

- Exposure source: Sun et al. 2018 OpenGWAS `prot-a` pQTL subset.
- Instrument selection: P < 5 × 10−8.
- Pruning: approximate 1 Mb physical distance.
- Palindromic variants removed.
- Methods: Wald ratio for one instrument; random-effect IVW and weighted median for two or more; MR-Egger only when three or more instruments permitted estimation.
- Instrument counts: VEGFA 1, KDR 3, FGF1 2, FGFR3 2 and SEMA6A 3.

Selected estimates:

- VEGFA–CKD: β = −0.0010, P = 0.961.
- VEGFA–eGFR: β = 0.0007, P = 0.317.
- KDR–eGFR: β = −0.0021, P = 0.00018, but two instruments and I² = 0.88.
- SEMA6A–CKD: β = 0.0501, P = 0.021.
- SEMA6A–diabetic eGFR: β = −0.0076, P = 0.0032.
- FGF1–diabetic eGFR: β = −0.017, P = 0.0077, one instrument.

After Benjamini–Hochberg correction across all 15 exposure-outcome estimates:

- KDR–eGFR: q = 0.0027.
- SEMA6A–diabetic eGFR: q = 0.024.
- FGF1–diabetic eGFR: q = 0.038.
- SEMA6A–CKD: q = 0.077.

Interpretation: exploratory sensitivity/prioritization only. The analysis does not establish causality.

For one-instrument analyses, I² is not defined and is reported as not applicable.

## Formula demotion

- VEGFA was present in TCMSP, HERB and ETCM.
- KDR was present in TCMSP and ETCM.
- TGFB1 was present in TCMSP and HERB.
- EDN1, EDNRA, FGFR3, PLXNA2 and SEMA6A were not detected in the three formula databases.
- The two formula-focused figures and consensus table were moved to Extended Data.
- Main Figure 6 retains only one formula-presence panel beside three MR panels.

## Main figure order

1. Evidence architecture.
2. Progression trajectory and independent cohort validation.
3. Immune deconvolution and progression-associated score.
4. Spatial compatibility and direction.
5. Single-cell directional conservation.
6. Exploratory MR and formula-target triangulation.

## Main output

- `DKD_manuscript_paper_word_format_v4.docx`
- `DKD_manuscript_paper_word_format_v4.pdf`
- `DKD_manuscript_paper_word_format_v4_QA.md`
