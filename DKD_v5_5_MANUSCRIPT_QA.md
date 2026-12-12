# DKD v5.5 manuscript QA

## Automated checks

- Word pre-flight and numeric-integrity checks: passed.
- Key-claim audit: 46/46 checks passed after updating the marker-only rerun constants.
- Reference verification: 50/50 `VERIFIED`.
- Main PDF: 41 pages and 10 embedded figures.
- Supplementary PDF: 4 pages.
- Cover letter PDF: 1 page.
- Displayed DOI strings in the main PDF: 50.
- Exact `NaN` tokens: 0.
- Unicode replacement characters: 0.

## Re-review-specific checks

- Figure 5a includes nine compartments, including Fibroblast.
- Displayed Figure 5a percentages are largest-remainder rounded to sum to 100.0% in every donor column.
- NNLS, direction and virtual perturbation all use `cell_type_marker_only`.
- Table 1 has GSE209781 as Single-cell and GSE195460 as Single-nucleus.
- Table 2 contains both EDN1-EDNRA sensitivity values.
- Table 4 and Table 6 contain the needed compound and physicochemical fields.
- Figure 8d has strongest compounds at the top.
- SEMA6A is described as ABO-dependent for FDR significance, not direction.

## Manual checks

- Main PDF pages containing Figures 1, 3, 5, 7 and 8 and Tables 4-6 were rendered and inspected.
- Table 6 was widened and set to 8.5 pt in Word so identifiers and digits are not split across lines.
- Supplementary and cover-letter PDFs were generated from their DOCX sources.

## Author-owned fields

Author names, affiliations, CRediT, funding, journal-specific ethics wording and any Zenodo DOI remain explicit submission-time fields and must be completed by the authors.
