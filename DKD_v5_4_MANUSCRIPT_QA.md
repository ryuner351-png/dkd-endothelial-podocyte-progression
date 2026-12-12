# DKD v5.4 manuscript QA

## Automated checks

- `md-to-word --validate-only`: passed with zero warnings.
- Word pre-flight and numeric-integrity checks: passed.
- Manuscript key-claim audit: 46/46 checks passed.
- Reference verification: 50/50 `VERIFIED` through Crossref/DataCite.
- Main PDF: 41 pages, 10 embedded figure images, 50 displayed DOI strings.
- Supplementary PDF: 4 pages. Cover-letter PDF: 1 page.
- Exact `NaN` tokens: 0.
- Unicode replacement characters: 0.
- Minimum extracted font size in the manuscript PDF: 8.04 pt; no text below 5 pt.
- Word manuscript: 7 tables and 10 inline figures.

## Figure-text checks

- Figure 2c retains gene-pair labels.
- Figure 3c displays all GSE142025 disease observations and uses a linear-predictor scale.
- Figure 5a reports all eight cell compartments with complete percentage labels.
- Figure 8d displays all six focused candidates as red markers.
- Tables 4-6 were inspected after Word PDF export to confirm that numeric values and identifiers are not split across lines.

## Citation checks

- Tables 1-6 are cited outside their captions.
- Extended Data Figures 1-2, Extended Data Table 1 and Extended Data Protocol 1 are cited in the main text.
- Figure 7 panels a and b are discussed in Results.

## Manual visual checks

- All manuscript pages and all submission-support PDFs were rendered and checked as page images.
- Figures are legible in the main PDF and preserve the intended panels and labels.
- Reference pages display author, title, journal, volume/page or article number, year and DOI.

## Open author-owned items

The manuscript intentionally does not invent author names, affiliations, CRediT roles, funding or a Zenodo DOI. These fields retain explicit placeholders and must be completed by the author before journal submission.
