# DKD v5.3 figure QA

## Automated checks

- All eight multi-panel alignment JSON files: `PASS`.
- All eight figure source scripts: no `FAIL`.
- Rendered collision audits: `PASS` for Figures 1–8, 0 text–text/text–stroke/page-clipping failures.
- PDF glyph floor: every audited figure has minimum rendered text ≥ 5.0 pt.
- Final exports include editable SVG, PDF, 600-dpi TIFF and PNG preview.

## Warnings reviewed

- Several figures use a 158 mm width rather than 183 mm. The manuscript page text width is 165 mm under the supplied 1-inch margins; 158 mm preserves a safe final size and remains readable. The target journal is not yet fixed.
- Figure 2 contains bootstrap resampling with `RNG.choice`. This is resampling of observed empirical cohorts to calculate confidence intervals, not simulated study data.
- Figure 8 contains expected seed-to-seed variability and explicitly displays the seed SD.

## Figure-specific corrections

- Figure 1 capability matrix removes spatial claims from single-nucleus cohorts and downgrades procurement-confounded GSE307817 spatial localization to partial.
- Figure 2c restores gene-pair labels.
- Figure 3c shows linear predictors, and AUC labels no longer collide with points.
- Figure 4 marks row scaling and non-significant spatial rows; the threshold annotation was removed to clear a rendered collision and is retained in the caption.
- Figure 5 includes all cell-type percentages and represents NM03 as undefined.
- Figure 6 displays random-effect IVW estimates and defines colour/sign semantics.
- Figure 7 removes the colliding legend, uses `diabetic eGFR`, and states exact-test resolution limits.
- Figure 8 uses the six-query compound set, ascending top-15 ordering and a consistent ATP-site contact map.

