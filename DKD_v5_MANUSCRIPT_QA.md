# DKD manuscript v5 QA

## Deliverables

- Markdown source: `DKD_manuscript_paper_word_format_v5.md`
- Word manuscript: `DKD_manuscript_paper_word_format_v5.docx`
- Rendered PDF proof: `DKD_manuscript_paper_word_format_v5.pdf`
- Bibliography: `DKD_v5_references.bib`
- Wet-lab protocol: `DKD_wet_lab_validation_protocol_v1.md`
- Reference audit: `DKD_v5_reference_verification.md`
- Statistical audit: `DKD_v5_statistical_QA.md`
- Algorithm improvement report: `DKD_v5_ALGORITHM_IMPROVEMENTS.md`
- Figure QA and contracts: `DKD_V5_FIGURE_QA.md`, `DKD_V5_FIGURE_CONTRACTS.md`

## Export gate

- Engine: `md-to-word 4.1.0`
- Preset: `en-nature`
- Citation style: `nature.csl`
- Pre-flight: PASS, 0 warnings
- Numeric-integrity gate: PASS
- Format audit: PASS
- DOCX ZIP/OOXML integrity: PASS
- DOCX tables: 5
- DOCX inline images: 10
- External hyperlinks: 2
- PDF pages: 35

## Content checks

- Files:
  - Markdown: 54,156 bytes
  - DOCX: 1,658,438 bytes
  - PDF: 1,691,082 bytes
  - BibTeX: 48,410 bytes
- Approximate Markdown body token count: 7,615 word-like units.
- Citation keys: 57 unique keys; 57 bibliography entries; no missing or uncited keys.
- Key-claim audit: 40/40 checks PASS.
- References: 57/57 verified through Crossref/DataCite DOI resolution and field comparison.
- Acronym check: advisory only; remaining flags are standard gene symbols, database names, reagent abbreviations, or symbols defined in the same section.

## Figure and table checks

- Main figures: 8.
- Extended Data figures: 2.
- Main tables: 4.
- Extended Data table: 1.
- Figure 7 static preflight: 21/21 PASS; glyph floor 5.8 pt; alignment PASS; collision audit PASS.
- Figure 8 static preflight: 21/21 PASS; glyph floor 5.6 pt; alignment PASS; collision audit PASS.
- Editable SVG/PDF/TIFF/PNG bundles are available for both new figures.

## Manual PDF inspection

Pages inspected: 1, 19–21, 23–24, 31–32 and 35.

- Title/abstract page: readable, no clipping.
- Figure 7: all panels and statistics legible at final size.
- Figure 8: contact labels, seed points and captions legible at final size.
- Table 3: MR estimates and 95% CIs fit without clipped cells.
- Table 4: docking ranks and candidate priorities fit on a dedicated page.
- Extended Data Protocol 1: fully rendered, not mislabelled as results.
- References: numbered, italic journal names preserved, DOI metadata aligned.

## Remaining limitations

- MR remains sparse and exploratory; no colocalization or UKB-PPP 2023 replication.
- Communication perturbation is a mass-action proxy with six donors.
- Docking used one receptor conformation; no MD/MM-PBSA.
- No wet-lab experiment was executed.

These limitations are stated in Methods, Results, Discussion and the Conclusion; they are not hidden in supplementary material.
