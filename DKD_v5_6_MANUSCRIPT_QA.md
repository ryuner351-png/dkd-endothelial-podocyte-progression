# DKD v5.6 manuscript QA

## Automated checks

- Word pre-flight and numeric-integrity checks: passed.
- Key-claim audit: 55/55 checks passed after adding all-non-control meta-analysis, leave-target-out module and 27-metric GSE307817 checks.
- Reference verification: 50/50 `VERIFIED`.
- Main PDF: 47 pages and 10 embedded figures.
- Supplementary PDF: 4 pages.
- Cover letter PDF: 1 page.
- Displayed DOI strings in the main PDF: 50.
- Exact `NaN` tokens: 0.
- Unicode replacement characters: 0.
- Stale `v1.0.13` strings in the main manuscript: 0.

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
- Data availability and Code availability display the complete `v1.0.14` URLs. The PDF contains working hyperlink annotations for the repository once and the release twice.
- The first-citation order in the rendered PDF is Fig. 5, Fig. 6a-c, Fig. 6d and then Fig. 7a-d.

## Manual checks

- Main PDF pages containing Figures 1-8 and Tables 4-6 were rendered and inspected.
- Tables 5 and 6 were widened after Word generation; the final PDF was re-rendered and checked to prevent identifiers and digits from splitting across lines.
- Supplementary and cover-letter PDFs were generated from their DOCX sources.

## Author-owned fields

Author names, affiliations, CRediT, funding, journal-specific ethics wording and any Zenodo DOI remain explicit submission-time fields and must be completed by the authors.
