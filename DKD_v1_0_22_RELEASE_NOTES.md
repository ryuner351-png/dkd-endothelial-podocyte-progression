# DKD v1.0.22 final source-data reconciliation

This release supersedes v1.0.21 and closes the remaining Figure 8 citation, GSE307817 precision, calibration-separation and Additional file layout issues.

## Corrections

- Fig. 8a now cites the 0.86 Å redocking and the 2 Å threshold.
- Fig. 8b now cites the GIG control affinity.
- Fig. 8c precedes Fig. 8d in the Results narrative.
- Fig. 8d is described as Top 15, with Top 20 in Supplementary Table S5 and the complete ranking in Source Data.
- GSE307817 values now come directly from Source Data: `-0.018`, `-0.295` to `+0.245`; `+0.447`, `+0.308` to `+0.571`; and `+0.529`, `+0.347` to `+0.741`.
- The calibration section explains that the wide slope and intercept upper bounds arise from small-sample bootstrap separation at n = 36.
- Abstract, Table 2 and Table 7 now state the same calibration limitation.
- GSE96804 immune-minus-combined is explicitly labelled a boundary difference.
- Table 4 note now lists baicalin polar contacts as ASN921 and ARG1049.
- Additional file 3 is listed only as a separately uploaded file; its protocol body has been removed from the main manuscript.
- Fig. 3f legend was moved to the lower-left to avoid touching the GSE96804 upper confidence limit.

## Verification

- Main manuscript: 49 pages.
- Additional file 1: 3 pages.
- Additional file 2: 5 pages.
- Additional file 3: 4 pages.
- Abstract: 336 words including section labels.
- Key-claim audit: 70/70 PASS.
- References: 52/52 VERIFIED.
- DOI strings: 52.
- Table S1-S9 first-citation order: continuous.
- Table 7 is isolated on page 39; Discussion begins on page 40.
- Fig. 3a and Supplementary Fig. S1b use the same GSE30529 CI lower bound of 0.61.
- Figure 8a-d citation order: a, b, c, d.
- `NaN` tokens: 0.
- Unicode replacement characters: 0.

## SHA-256

- Markdown: `bf5563c43d39bdc9b86d1018fdc29e210fc0c416de22865dada6473d6fa325e3`
- DOCX: `d9cd559f6c046ebbfe86e84d55488f70b53f2c9c0e983935f57258493efcd1d9`
- PDF: `cee730d1b91ce55d4ac04e2926cb99fe2693df2b92f3c3c89313200bbea12b45`
- Additional file 1 PDF: `73c2095623b5217a995bd5ed96b5d00b6e34e9f2854daa62958d9ac32c4b0361`
- Additional file 2 PDF: `3a081807d0647dc534d91df23fc54b06ac0dd8bac46fcb7cb45dee2699f687b0`
- Additional file 3 PDF: `baac85f5476ddb41b7deb9cb66965321db07dd9a03ede9e448b1df61c92afd09`

## Author-owned fields

Author names, affiliations, CRediT roles, funding and journal-specific ethics wording remain submission-time fields. No author identity, institution, grant number or experimental result was fabricated.

## Release URL

https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.22
