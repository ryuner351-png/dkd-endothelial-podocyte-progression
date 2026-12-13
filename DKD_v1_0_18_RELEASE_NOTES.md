# DKD v1.0.18 mixed-evidence synthesis

This release finalizes the mixed-evidence revision of the framework-first JTM Methodology manuscript. It supersedes `v1.0.17`; earlier releases and tags remain unchanged.

## Scientific decision

- The positive evidence is sufficient for a JTM Methodology article in the Disease Biomarkers section.
- It is not sufficient for a causal VEGFA-KDR target article, a disease-mechanism article or a compound-efficacy article.
- The manuscript therefore claims reproducible progression stratification, disease classification and decision gating, while keeping causal, directional and efficacy claims null or unresolved.

## Evidence and logic corrections

- Added Table 7 as a composite evidence-status matrix covering positive, null, unresolved and excluded claims.
- Corrected the GSE30529 model comparison with paired bootstrap estimates. Immune minus combined was `+0.08` (95% CI `-0.15` to `+0.33`; P `0.503`), whereas vascular minus combined was `-0.21` (`-0.40` to `-0.07`), favoring the combined model.
- Added stage- or disease-status-adjusted B/plasma correlations and interpreted the attenuation as disease-severity coupling.
- Described directional evidence as compatible but imprecise rather than preserved.
- Clarified that sparse MR nulls are inconclusive, not proof of no effect.
- Reframed KDR docking as assay-probe prioritization in a type II inhibitor-bound, DFG-out conformation with unresolved receptor direction.
- Added a separate page for Table 7 and placed Discussion on the following page.

## Additional files

- Additional file 1: Supplementary Figures S1-S3, 4 pages.
- Additional file 2: Supplementary Tables S1-S9, 6 pages.
- Additional file 3: Supplementary Protocol S1, 4 pages.
- Supplementary Table S8 reports all paired bootstrap AUC differences.
- Supplementary Table S9 reports stage-adjusted B/plasma partial correlations.

## Verification

- Main manuscript: 50 pages.
- Main PDF: US Letter, 1-inch margins, no header/footer text.
- Main PDF contains 52 displayed DOI strings and 11 embedded figure captions.
- Abstract: 311 words excluding title and keywords; 330 including keywords.
- Key-claim audit: 70/70 PASS.
- Reference verification: 52/52 VERIFIED.
- Exact `NaN` tokens: 0.
- Unicode replacement characters: 0.
- Stale `v1.0.17` strings in the main manuscript: 0.
- Table 7 begins on page 36 and is the only manuscript content on that page.
- Discussion begins on page 37.

## SHA-256

- Markdown: `5491770a3f87c8d00b4363d67e1401c08305c822a4fcb5dda5f11a31df3e948c`
- DOCX: `0ef03e3c02face5e992298a283a56c8bb3c325880c02819627b7a70d68397d9f`
- PDF: `b8d30d46f2bde18e02ed5473ebe35c35e5b1c7e6ac82be561ea2a81f64b7af96`
- Additional file 2 PDF: `5ad01723cbedd235bfddd718f480e389a93a18d588454dec926d455ec31a9950`

## Author-owned fields

Author names, affiliations, CRediT roles, funding and any journal-specific ethics wording remain marked for completion because those facts were not supplied. No author identity, institution, grant number or experimental result was fabricated.

## Release URL

https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.18
