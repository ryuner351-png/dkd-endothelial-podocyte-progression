# DKD v4 figure QA

Backend: Python / matplotlib. The saved backend preference is Python, and all drawing, preview, SVG/PDF/TIFF export and visual QA were performed with the same backend.

Final physical width is 158 mm for placement in the supplied 2.54 cm-margin Word layout. This intentionally differs from the Nature-family 89/183 mm source defaults; source-preflight `FINAL-WIDTH` warnings are therefore expected and do not represent resizing after drawing.

## Automated gates

| Figure | Source preflight | Panel alignment | PDF glyph floor | Collision audit |
|---|---|---|---|---|
| Fig. 1 evidence architecture | PASS with expected 158 mm width note | PASS | PASS, 5.3 pt | PASS, 0 fail / 0 warn |
| Fig. 2 progression validation | PASS with expected width note; bootstrap-resampling warning reviewed | PASS | PASS, 5.8 pt | PASS, 0 fail / 0 warn |
| Fig. 3 immune and score | PASS with expected width note | PASS | PASS, 5.5 pt | PASS, 0 fail / 0 warn |
| Fig. 4 spatial direction | PASS with expected width note | PASS | PASS, 5.8 pt | PASS, 0 fail / 0 warn |
| Fig. 5 single-cell direction | PASS with expected width note | PASS | PASS, 5.4 pt | PASS, 0 fail / 0 warn |
| Fig. 6 exploratory triangulation | PASS with expected width note | PASS | PASS, 6.0 pt | PASS, 0 fail / 0 warn |
| Extended Data Fig. 1 | PASS with expected width note | PASS | PASS, 5.25 pt | PASS, 0 fail / 0 warn |
| Extended Data Fig. 2 | PASS with expected width note | PASS | PASS, 5.8 pt | PASS, 0 fail / 0 warn |

## False-positive review

- `FINAL-WIDTH` warnings: figures were deliberately rendered at the final 158 mm Word placement width, so text is not downscaled afterward.
- Figure 2 `DEMO-DATA` warning: `numpy.random.default_rng` and `RNG.choice` are used only for bootstrap resampling of observed empirical samples. No simulated biological values are plotted.

## Visual panel review

- Panel labels and axes remain legible at final Word size.
- Figure 1 now distinguishes pQTL support for kidney outcomes from stage progression and uses shortened two-line capability labels.
- Figure 3 was compressed vertically without reducing font size so its caption no longer splits across Word pages.
- Figure 6 uses separate linear axes for CKD, eGFR and diabetic eGFR instead of a shared scientific-notation axis.
- Gene symbols retain canonical HGNC capitalization.
- Extended Data Figure 1 omits redundant heatmap row labels and states row/bar order in the caption.

## Editable vector files

Every main and Extended Data figure includes:

- editable SVG with text nodes;
- vector PDF;
- 600-dpi TIFF;
- 300-dpi PNG for Word preview;
- alignment JSON/SVG;
- collision-audit JSON/PDF.
