# Paperword compliance audit

## Source specification

The audit used the supplied `paper word.docx` checklist. Later JTM-specific instructions take precedence where the two conflict.

## Format checks

| Item | Result | Final setting |
|---|---|---|
| Page size | PASS | US Letter, 8.5 × 11 in |
| Margins | PASS | 1 in on all sides |
| Body font and size | PASS | Times New Roman, 12 pt |
| Body spacing | PASS | 1.5 line spacing, justified |
| Title | PASS | Times New Roman, 18 pt, bold |
| First-level headings | PASS | Times New Roman, 14 pt, bold |
| Subheadings | PASS | Bold |
| Header and footer | PASS | Empty; page numbers removed |
| Abstract emphasis | PASS | Only Background/Methods/Results/Conclusions labels are bold |
| Keywords emphasis | PASS | Only the `Keywords:` label is bold |
| Citation style | PASS | BMC/Vancouver numeric square brackets with NLM journal abbreviations, generated with the BioMed Central CSL style |
| Table style | PASS | Three-line tables, with a separate header rule |
| Figure placement | PASS | Figures embedded with captions below |
| Technical-route file | PASS | Drawio technical-route file retained in the repository |

## Writing checks

| Item | Result | Evidence |
|---|---|---|
| Abstract structure | PASS | Background, Methods, Results and Conclusions are separated |
| Abstract length | PASS WITH JTM OVERRIDE | 326 words; JTM permits 350 words, overriding the checklist's 250-word limit |
| Keywords | PASS WITH JTM OVERRIDE | 8 keywords; JTM permits 3–10, overriding the checklist's maximum of 5 |
| Sentences longer than 30 words | PASS | 0 in the main narrative after audit |
| P-value format | PASS | No `P =` value below 0.001 and no `P ≥ 0.001` with incorrect precision |
| Data precision | PASS | Main narrative outcomes use two decimals; P values use three decimals or `P < 0.001`; small MR effects retain necessary precision |
| Defensive meta-language | PASS WITH METHODOLOGY OVERRIDE | Repetitive statements were reduced, while claim ceilings required for the JTM Methodology framework were retained |
| Discussion comparisons | PASS | Two direct comparisons with component-first network pharmacology and single-cohort DKD transcriptomic studies |
| Additional files | PASS | Additional files 1–3 use BMC/JTM nomenclature; S1–S9 and Figs. S1–S3 follow first-citation order |

## Visual checks

- All primary and supplementary figures have black or white text.
- Figure 3 uses six complementary panel types rather than repeated forest plots.
- Figure and table numbering is sequential.
- Figure 3 and Supplementary Fig. S1 passed static preflight, 5-pt glyph-floor, panel-alignment and rendered-collision audits.

## Author-owned information

Author names, affiliations, CRediT roles and funding details remain placeholders because the required information was not supplied. No identity, institution or grant number was fabricated.

## Residual non-journal preference

The figures were originally generated with Python/matplotlib. The checklist expressed a preference for R-generated figures, but JTM does not require a specific plotting language. The final vector files retain editable text and meet the applicable visual and integrity checks.
