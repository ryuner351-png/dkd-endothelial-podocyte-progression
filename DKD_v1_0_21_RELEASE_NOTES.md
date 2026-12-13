# DKD v1.0.21 supplementary and figure integrity release

This release supersedes v1.0.20 and closes the supplementary numbering, figure consistency, reference truncation and preprocessing-disclosure issues.

## Supplementary files

- Additional file 2 is ordered by first citation in the main text.
- Table S1: BHD composition.
- Table S2: shared marker genes.
- Table S3: donor-level directional indices.
- Table S4: complete exploratory MR table.
- Table S5: top-20 KDR virtual screen.
- Table S6: compound tractability and assay priority.
- Table S7: three-database target consensus.
- Table S8: paired AUC differences.
- Table S9: stage-adjusted B/plasma correlations.
- Additional file 1 is ordered as Fig. S1 feature stability, Fig. S2 database consensus and Fig. S3 formula-component mapping.
- The main Additional files section lists every supplementary table and figure.

## Statistical and figure reconciliation

- External AUC bootstrap resampling is deterministic.
- Fig. 3a and Supplementary Fig. S1b now share the GSE30529 lower confidence bound of 0.61.
- Calibration slope, intercept, Brier score and ECE have 2,000-resample bootstrap confidence intervals.
- The wide calibration intervals and the 27/36 prevalence boundary of the decision curve are explicitly reported.
- GSE96804 immune-versus-combined is a boundary result (`-0.247` to `-0.001`; `P = 0.049`) and is not described as robust superiority.
- Fig. 5 is titled as directional compatibility.
- The formula evidence ladder reports `P→E compatible / Small sample; imprecise`.
- Panel citations now follow Fig. 3a before 3b and Fig. 8c before 8d.

## Methods and references

- NNLS input now specifies min-max mapping to [0,1] after gene-wise standardization.
- TruncatedSVD now specifies the top 2,000 non-mitochondrial, non-ribosomal variable genes.
- Logistic models now state that vascular features enter on their derived expression-score scale without cohort-level z standardization.
- Six references whose actual author lists exceed six names now render the first six authors followed by `et al.`.
- Citations remain BMC/Vancouver square brackets with NLM journal abbreviations.

## Verification

- Main manuscript: 50 pages.
- Additional file 1: 3 pages.
- Additional file 2: 5 pages.
- Additional file 3: 4 pages.
- Abstract: 326 words including section labels.
- Key-claim audit: 70/70 PASS.
- References: 52/52 VERIFIED.
- DOI strings: 52.
- Table first-citation order: S1-S9.
- Table 7 is isolated on page 38; Discussion begins on page 39.
- `NaN` tokens: 0.
- Unicode replacement characters: 0.

## SHA-256

- Markdown: `dae7962b7314c1da72d48166d1397a81d9391816b0b161841d61e3691872ead7`
- DOCX: `6ffcd9df2b095aa3ea933faa8c23af02637953a533ac1fc8a5fa570a0161173c`
- PDF: `a601f1945fe95a3403e2912dd2c960b74ecdc41c7d738f6f2584607c7fab652c`
- Additional file 1 PDF: `73c2095623b5217a995bd5ed96b5d00b6e34e9f2854daa62958d9ac32c4b0361`
- Additional file 2 PDF: `3a081807d0647dc534d91df23fc54b06ac0dd8bac46fcb7cb45dee2699f687b0`
- Additional file 3 PDF: `376935a488fecd3a85534113be34fe9f35152679e8ccb944156974de4795f96c`

## Author-owned fields

Author names, affiliations, CRediT roles, funding and journal-specific ethics wording remain submission-time fields. No author identity, institution, grant number or experimental result was fabricated.

## Release URL

https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.21
