# DKD v1.0.19 numerical and style reconciliation

This release applies the final editorial replacement pass to the v1.0.18 mixed-evidence synthesis. It preserves all prior releases and tags.

## Scientific corrections

- Corrected the B/plasma stage-adjustment direction. The leave-B/plasma-out partial correlations are `0.49`, `0.10`, `0.51` and `-0.26` in GSE142025, GSE30528, GSE96804 and GSE30529.
- Rejected the proposed wording that reversed GSE96804 and GSE30529 and made GSE30529 positive.
- Replaced the ambiguous `0.78-0.94` summary with primary rank-transport AUCs of `0.94`, `0.83` and `0.86`, plus the label-free sensitivity range `0.75-0.92`.
- Identified GSE142025 as a bulk kidney discovery cohort rather than a glomerular cohort.
- Stated that FGFR3 was non-significant both nominally and after correction (`all P >= 0.16`; `BH q >= 0.456`), while retaining the sparse-instrument caveat.
- Corrected direction and InChIKey wording so that compatibility is not described as preserved signalling and exact duplicate structures are distinguished from shared 2D connectivity.

## Editorial and format corrections

- Expanded MR, CKD, AUC, SD, HGNC, CETSA and SPR at first use where applicable.
- Corrected Table 1 BHD composition, Table 4 polar-contact ordering, Table 5 FGFR3 thresholds, Table 6 descriptor ordering and Table 7 evidence-boundary cells.
- Retained Additional Tables S1-S9. Tables S6 and S7 are present, and the manuscript uses S8 and S9, so renumbering to S1-S3 would break cross-references.
- Switched to BMC/Vancouver numeric square-bracket citations using the BioMed Central CSL style.
- Reapplied US Letter, one-inch margins, Times New Roman 12 pt, 1.5 spacing, three-line tables and no header/footer text.

## Verification

- Main manuscript: 50 pages.
- Additional file 2: 6 pages.
- Additional file 3: 4 pages.
- Abstract: 321 words including section labels, below the 350-word JTM limit.
- Key-claim audit: 70/70 PASS.
- References: 52/52 VERIFIED.
- Displayed DOI strings: 52.
- Main-narrative sentences over 30 words: 0.
- Table 7 is isolated on page 36; Discussion begins on page 37.
- `NaN` tokens: 0.
- Unicode replacement characters: 0.
- BMC-style bracket citations: present.

## SHA-256

- Markdown: `95f082d5ee3b3ef8f5b5af0457241a224414bc2a7cd39ce24abcb63f22d64d4e`
- DOCX: `03c87a85720cb1fc6bd00e80c7391bf79cca24993635a071f5ba82dba55e807e`
- PDF: `456263930252266681e12f467b7e31c760b70cd76ac1c74a1863717365553845`
- Additional file 2 PDF: `5ad01723cbedd235bfddd718f480e389a93a18d588454dec926d455ec31a9950`
- Additional file 3 PDF: `0ce89a76fa363040646a0b43adc80f968d2e8ed2dc88fb36f634fa41d4ba7b68`

## Author-owned fields

Author names, affiliations, CRediT roles, funding and journal-specific ethics wording remain submission-time fields. No author identity, institution, grant number or experimental result was fabricated.

## Release URL

https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.19
