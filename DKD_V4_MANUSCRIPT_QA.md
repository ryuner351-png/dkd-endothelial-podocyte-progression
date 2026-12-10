# DKD v4 manuscript QA

## Final files

- Word manuscript: `DKD_manuscript_paper_word_format_v4.docx`
- PDF rendering: `DKD_manuscript_paper_word_format_v4.pdf`
- Markdown source: `DKD_manuscript_paper_word_format_v4.md`
- Reference library: 54 records, all cited and matched to in-text keys
- Public GitHub repository: https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression
- Archived release linked in the manuscript: https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.2

## Word export

- Engine: `md-to-word 4.1.0`
- Format source: supplied `format.txt` derived from `paper word.docx`
- Page size: Letter
- Margins: 2.54 cm on all sides
- Body: Times New Roman 12 pt, 1.5 line spacing
- Title: Times New Roman 18 pt bold, centered
- Tables: three-line format
- Images: 15.8 cm, matching the content width of the supplied page layout
- Pre-flight: PASS
- Numeric integrity: PASS
- Format audit: PASS
- DOCX OOXML validation: PASS, 421 paragraphs
- PDF conversion: Microsoft Word 2016+

## Final document contents

- 26 pages
- 6 main figures
- 3 main tables
- 2 Extended Data figures
- 1 Extended Data table
- 54 references

## Render inspection

The final PDF was rendered page by page. The following pages were additionally checked at full size:

- title and abstract pages;
- Table 1 and Figure 1;
- Figure 2 and Figure 3;
- Table 2;
- Figure 4 and Figure 5;
- Figure 6;
- Table 3 and Discussion;
- declarations;
- Extended Data figures/table;
- references.

No missing figure, truncated table caption, blank final page or unresolved citation marker was found.
The Data availability and Code availability URLs were verified as clickable PDF hyperlinks.

The first-reviewer correction pass resolved MR method labeling, undefined I² display, cross-platform score transport sensitivity, myeloid zero-boundary disclosure, Fig. 1 capability mapping, and MR multiplicity reporting.

## Citation verification

- All in-text citation keys exist in the bibliography.
- All 54 bibliography records are cited.
- Six newly added references were checked against Crossref:
  - Woroniecka et al., Diabetes 2011;
  - Newman et al., Nature Methods 2015;
  - Burgess et al., Genetic Epidemiology 2013;
  - Bowden et al., International Journal of Epidemiology 2015;
  - Bowden et al., Genetic Epidemiology 2016;
  - Sun et al., Nature 2018.

## Claim boundaries

- GSE30529 is described as tubulointerstitial, not glomerular, validation.
- The progression score is described as cross-sectional and progression-associated, not prognostic or time-to-event validated.
- The dominant coefficient is reported as VEGFA–KDR rather than the immune fractions.
- B/plasma and myeloid changes are described as deconvolution signals, not histological proof.
- MR is described as exploratory, with 1–3 instruments and a Sun 2018 pQTL source.
- Formula databases are described as target annotation only, without efficacy, exposure or agonist/antagonist claims.
