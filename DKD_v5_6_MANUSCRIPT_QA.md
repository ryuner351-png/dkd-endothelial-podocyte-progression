# DKD v5.6 manuscript QA

## Automated checks

- Word pre-flight and numeric-integrity checks: passed.
- Key-claim audit: 70/70 checks passed, including progression-readout calibration, ordinal and decision-curve checks, model-comparison bootstrap tests and stage-adjusted B/plasma checks.
- Reference verification: 52/52 `VERIFIED`.
- Main PDF: 49 pages and 8 main figures; supplementary figures are separate.
- Additional file 1 PDF: 3 pages, containing Supplementary Figs. S1-S3.
- Additional file 2 PDF: 5 pages, containing Supplementary Tables S1-S9.
- Additional file 3 PDF: 4 pages and records release `v1.0.23`.
- Cover letter PDF: 1 page.
- Displayed DOI strings in the main PDF: 52.
- Exact `NaN` tokens: 0.
- Unicode replacement characters: 0.
- Stale `v1.0.17` through `v1.0.22` strings in the main manuscript: 0.
- The visible release URLs and clickable PDF annotations both point to `v1.0.23`.
- In-text citations use BMC/Vancouver square brackets.
- Reference journal titles use NLM abbreviations.

## Re-review-specific checks

- Figure 5a includes nine compartments, including Fibroblast.
- Displayed Figure 5a percentages are largest-remainder rounded to sum to 100.0% in every donor column.
- NNLS, direction and virtual perturbation all use `cell_type_marker_only`.
- Table 1 has GSE131882 and GSE195460 as Single-nucleus, and GSE209781 as Single-cell.
- Table 2 contains both EDN1-EDNRA sensitivity values.
- Primary and two-cohort glomerular meta-analyses now use the same analytic Hedges g variance.
- GSE131882 is recorded as Single-nucleus in Table 1 and Figure 1.
- Table 4 and Table 6 contain the needed compound and physicochemical fields.
- Figure 8d has strongest compounds at the top.
- SEMA6A is described as ABO-dependent for FDR significance, not direction.
- MR units are natural-log eGFR for eGFR outcomes and natural-log odds ratios for CKD.
- GSE307817 uses complete exact enumeration: 495 label assignments for complete metrics and 330 when one slice is missing. The VEGFA-KDR direction preference is P = 0.00404 and FDR = 0.027.
- The GSE142025 all-non-control sensitivity and single-cohort effect are reported.
- Figure 7d uses the four-gene leave-target-out module without VEGFA or KDR.
- Figure 7d plots the pair-specific module scores, not the generic five-gene module scores.
- FGFR3 is now described as statistically unsupported and inconclusive because of sparse instruments, not as proof of no effect.
- The first Figure 7 citation is the unified `Fig. 7a–d` after Fig. 6d; no premature standalone `Fig. 7a` or `Fig. 7b` citation remains.
- HGNC and LOO are defined at first body use; software versions, docking seeds and the GSE307817 percentile threshold are explicit.
- Data availability and Code availability display the complete `v1.0.23` URLs. The PDF contains working hyperlink annotations for the repository once and the release twice.
- The first-citation order in the rendered PDF is Fig. 5, Fig. 6a-c, Fig. 6d and then Fig. 7a-d.
- The title and narrative are framework-first rather than VEGFA-first.
- The progression readout uses nested leave-one-out Platt calibration; external probabilities saturated in GSE30528 and GSE30529 and are reported only as within-cohort rank transport.
- Calibration metrics are slope 1.03, intercept 0.05, Brier score 0.064 and expected calibration error 0.038.
- Decision-curve net benefit exceeds treat-all and treat-none across thresholds 0.05–0.80.
- GSE142025 ordinal validation uses Spearman ρ = 0.82 and a 20,000-permutation trend test.
- The leave-B/plasma-out analysis distinguishes positive glomerular B/plasma coupling from the near-zero unadjusted GSE30529 correlation. Stage/status adjustment gave `0.49`, `0.10`, `0.51` and `−0.26` in GSE142025, GSE30528, GSE96804 and GSE30529, respectively.
- Figure 3 and Supplementary Fig. S1 passed editable-text, 5-pt glyph-floor, panel-alignment and rendered-collision checks.
- Table 7 consolidates positive, null, unresolved and excluded evidence into one composite matrix and occupies page 39 alone. Discussion begins on page 40.
- The Abstract is 336 words including section labels but excluding title and keywords, below the JTM limit of 350. It opens with DKD progression heterogeneity and translational attrition, not network pharmacology.
- The title and Cover Letter position the paper as a JTM **Methodology** article in the Disease Biomarkers section.
- Extended Data terminology is absent from the main manuscript; the additional files are named Additional file 1 (Figs. S1–S3), Additional file 2 (Tables S1–S9) and Additional file 3 (Protocol S1).
- VEGFR2 is expanded at first use in the Introduction and abbreviated as KDR (VEGFR2) in Methods.

## Manual checks

- Main PDF pages containing Figures 1-8 and Tables 4-7 were rendered and inspected.
- Tables 5 and 6 were widened after Word generation; the final PDF was re-rendered and checked to prevent identifiers and digits from splitting across lines.
- Supplementary and cover-letter PDFs were generated from their DOCX sources.
- Additional file 1 is 3 pages, Additional file 2 is 5 pages and Additional file 3 is 4 pages; all were generated from their DOCX sources.
- Table 6 was inspected after Word export to confirm that compound names, MOL IDs and the execution order remain readable.
- Tables 5, 6 and 7 were inspected at full-page resolution after the final v1.0.23 Word export.
- Table 7 is isolated on its own page and is followed by a page break before Discussion.
- Paperword format audit: Letter page size, 1-inch margins, Times New Roman 12 pt body, 1.5 line spacing, 18 pt bold title, 14 pt bold first-level headings and no header/footer.
- Paperword writing audit: Abstract labels are bold while body text is normal; no sentence exceeds 30 words; P-value formatting has no violations.
- Supplementary first-citation order in the main text: S1, S2, S3, S4, S5, S6, S7, S8, S9.
- Supplementary figure order in the rendered file: S1 feature stability, S2 consensus and S3 formula mapping.
- The six affected multi-author references now render the first six authors followed by `et al.`.
- Calibration slope, intercept, Brier and ECE include 2,000-resample bootstrap intervals.
- The wide calibration intervals are explained by small-sample bootstrap separation at n = 36.
- GSE307817 values match Source Data to three decimal places.
- Additional file formatting uses en-dashes and one PDF format per upload.
- ITC is expanded at first use.
- *Scutellaria* italic-font check passed in the rendered PDF.

## Author-owned fields

Author names, affiliations, CRediT, funding, journal-specific ethics wording and any Zenodo DOI remain explicit submission-time fields and must be completed by the authors.

## Final artifact verification

- Main Markdown, DOCX and PDF are versioned as `v1.0.23`.
- Main PDF SHA-256: `ad21482b9e9d1d59bad125e3c812c93d4a1ecd5d3224f5653f2ff1b47ceb93bd`.
- Additional file 1 SHA-256: `73c2095623b5217a995bd5ed96b5d00b6e34e9f2854daa62958d9ac32c4b0361`.
- Additional file 2 SHA-256: `3a081807d0647dc534d91df23fc54b06ac0dd8bac46fcb7cb45dee2699f687b0`.
- Additional file 3 SHA-256: `175674977496d72511ac928f1749f05d98fdba4c79ad68399c49a35585717950`.
