# DKD v1.0.11 release notes

This release supersedes `v1.0.10` without altering the earlier archive.

## Major corrections

- Corrected eGFR MR units to natural-log eGFR throughout Methods, Figure 6 and Table 3.
- Removed target-module circularity from Figure 7d. The VEGFA-KDR module is now `PECAM1`, `EMCN`, `FLT1` and `EGFL7`, with VEGFA and KDR excluded.
- Replaced the old coupling estimate with Pearson r = 0.42 (P = 0.395) and Spearman rho = 0.43 (P = 0.417).
- Aligned the genetic priority gate across Methods and Table 5.
- Documented GSE307817 as a slice-level Monte Carlo analysis with 5,000 permutations and a 27-metric BH family.
- Added GSE142025 advanced-only single-cohort estimates and an all-non-control sensitivity.
- Added complete regression, RNA-scale, single-cell QC, clustering and stability-boundary parameters.

## Figure and table corrections

- Figure 7a collision removed; Figure 7b uses teal/violet target-pair colours; Figure 7c is titled as an unresolved baseline communication score.
- Figure 3c explicitly labels training performance as `LOO AUC`.
- Figure 5 cell names use standard spacing.
- Tables 4-6 were widened and inspected after Word rendering.
- Baicalein, PDB numbering, failed embeddings and campesterol stereochemistry were corrected.

## Verification

- Word pre-flight: passed.
- Reference verification: 50/50 `VERIFIED`.
- Key-claim audit: 55/55 `PASS`, 0 failures.
- Main manuscript PDF: 47 A4 pages.
- Supplementary PDF: 4 pages.
- Cover letter PDF: 1 page.
- No wet-lab result, author identity, funding statement, ethics approval or Zenodo DOI was fabricated.

## Remaining author-owned fields

Author names and affiliations, CRediT contributions, funding, journal-specific ethics wording and any Zenodo DOI must be completed by the authors before submission.
