# DKD manuscript first-reviewer report and correction record

## Review setup

- Input scope: full v1.0.1 manuscript, all six main figures, two Extended Data figures, Tables 1–3, Extended Data Table 1, processed result tables, source scripts and GitHub release.
- Assessment boundary: one reviewer using a combined methodology, domain and statistical lens. Mutual-blind multi-reviewer consensus was not simulated.
- Target standard: general biomedical SCI journal with Nature-style statistical and availability expectations.
- Working-tree snapshot reviewed before correction: v1.0.1.

## Initial recommendation

Major revision before correction. The central direction was scientifically coherent, but four findings could cause referee challenge: MR methods were mislabeled for one-instrument analyses, I² was shown where it is undefined, the cross-platform transport model lacked normalization sensitivity, and the myeloid deconvolution result concealed zero-boundary behavior.

After the corrections below, the manuscript is internally consistent and suitable for author-metadata completion and journal-specific formatting. The score remains explicitly non-prognostic and the MR remains explicitly exploratory.

## Strengths

1. The manuscript now focuses on disease progression and immune state rather than formula-target ranking.
2. Units of analysis are stated at cohort, donor, glomerulus and library levels rather than treating cells as patients.
3. Independent glomerular cohorts and a separate tubulointerstitial cohort are not incorrectly pooled.
4. Negative and imprecise results are generally retained rather than hidden.
5. Data and code availability routes are public and versioned.

## Major concerns and dispositions

| ID | Concern | Evidence anchor | Why it mattered | Correction applied |
|---|---|---|---|---|
| M1 | One-instrument analyses were called IVW and assigned I² = 0, although I² is undefined with one instrument | Table 3; Fig. 6 caption; MR Results | Overstated method validity and heterogeneity information | Single-instrument estimates are now labeled Wald ratios; I² is shown as not applicable; weighted median and MR-Egger are described as available only with ≥2 and ≥3 instruments |
| M2 | External score AUCs used the training scaler on different platforms without a normalization sensitivity analysis | Methods; Fig. 3; Results score paragraph | Transport could reflect platform scale rather than biological consistency | Added unlabeled within-cohort z and rank-normal transport analyses. AUCs remained 0.93/0.75/0.86 and 0.94/0.74/0.87 |
| M3 | Myeloid NNLS fractions were zero-bounded in several control cohorts, but the result was presented like the non-zero-bounded B/plasma result | Fig. 3b; Table 2; immune Results | Could overstate deconvolution accuracy | Added explicit zero-boundary caveat and downgraded myeloid to supportive evidence dependent on marker-score sensitivity |
| M4 | Fig. 1 marked pQTL MR as full support for disease progression even though MR tested CKD/eGFR rather than stage progression | Fig. 1b; Table 1 | Misrepresented what the genetic analysis could establish | Fig. 1 now marks progression and MR support as partial; caption explains the distinction |
| M5 | MR P values were selectively foregrounded without a defined multiplicity family | MR Results; Discussion | Invited a cherry-picking concern | Added Benjamini–Hochberg q values across all 15 estimates and clarified which estimates survived exploratory correction |

## Minor concerns and dispositions

| ID | Concern | Correction applied |
|---|---|---|
| m1 | “Revised design” and “revised analysis” referred to manuscript history rather than science | Replaced with “analysis design” and “this analysis” |
| m2 | The exact immune-cell subtype assignment and NNLS normalization were underdescribed | Added marker-score assignment, cohort standardization/scaling and coefficient normalization details |
| m3 | Table 3 did not state that only selected estimates were shown | Caption changed to “Selected”, with a note pointing to all 15 estimates in Fig. 6 and Source Data |
| m4 | MR β units were not fully specified | Added CKD log-OR and eGFR SD-unit interpretation |
| m5 | Data access dates and formula database routes were incomplete | Added 10 December 2026 access date and public TCMSP/HERB/ETCM query statement |
| m6 | Fig. 1 category labels were crowded | Rebuilt with shorter two-line labels and verified zero collisions |
| m7 | Author names, CRediT and funding remain placeholders | Retained as explicit author input fields; these cannot be invented |

## Forensic consistency audit

| Audit ID | Status | Check | Result |
|---|---|---|---|
| AUD-01 | confirmed error, corrected | MR method labels and I² for single-instrument rows | Wald ratio now used; I² marked not defined |
| AUD-02 | confirmed error, corrected | Fig. 1 pQTL capability versus actual endpoint | Progression changed from yes to partial |
| AUD-03 | confirmed gap, corrected | Cross-platform score transport provenance | Added cohort-normalized and rank-normal sensitivity |
| AUD-04 | confirmed ambiguity, corrected | Myeloid NNLS boundary values | Added zero-boundary limitation |
| AUD-05 | passed | GSE30529 sample and group counts | 22 total, 12 control, 10 DKD |
| AUD-06 | passed | Bulk VEGFA–KDR pooled effect and interval | −2.01, −3.15 to −0.88, I² = 0.87 |
| AUD-07 | passed | Immune pooled effects | B/plasma 1.14, myeloid 0.58, T/NK 0.14 |
| AUD-08 | passed | Progression-score external AUCs | 0.94, 0.79 and 0.86 |
| AUD-09 | passed | Spatial GSE261545 footprint | 345 spots, 82 glomeruli |
| AUD-10 | passed | Formula consensus targets | VEGFA in 3 databases; KDR and TGFB1 in 2 |

The final deterministic audit in `manuscript_key_claim_audit.json` covers 31 key sample-size, effect-size, model-performance, MR and formula claims. All 31 checks passed after correction.

## Final reviewer posture

The scientific argument is now defensible as a computational, hypothesis-generating study. Before journal submission, the remaining non-scientific requirements are the final author list, affiliations, CRediT statement, funding, and any journal-required ethics wording for reused public data.
