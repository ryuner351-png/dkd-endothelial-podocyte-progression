# DKD v1.0.15 release notes

This release supersedes `v1.0.14` without changing earlier archives.

## Narrative repositioning

- Retitled the manuscript as an evidence-graded translational framework that separates reproducible progression signals from fragile target claims.
- Reoriented the Abstract, Introduction, Results and Discussion away from a molecule-first VEGFA story.
- Updated the cover letter for the **Disease Biomarkers** section of the *Journal of Translational Medicine*.

## Progression-associated readout

- Replaced the five-feature “score” presentation with a calibrated progression-associated readout.
- Added nested leave-one-out Platt calibration, calibration curve, Brier score, calibration slope/intercept and expected calibration error.
- Added decision-curve analysis over thresholds 0.05–0.80.
- Added ordinal validation across control, early and advanced GSE142025 stages.
- Added a leave-B/plasma-out model and within-cohort B/plasma association analysis.
- External probabilities saturated in two cohorts; external performance is therefore reported as within-cohort decision-score rank transport.

## Figures and wet-lab handoff

- Rebuilt Figure 3 as a six-panel readout figure.
- Added Extended Data Figure 3 for coefficient stability and B/plasma component dependence.
- Rewrote Table 6 as a wet-lab handoff matrix with an execution order.
- Rewrote Extended Data Protocol 1 as an executable wet-lab handoff package with Gates 1–4 and stop/go criteria.
- Added a standalone 4-page wet-lab handoff DOCX/PDF.

## Verification

- Key-claim audit: 64/64 PASS.
- Reference verification: 52/52 VERIFIED.
- Main manuscript PDF: 50 pages.
- Displayed DOI strings: 52.
- New Figure 3 and Extended Data Figure 3: editable text, zero rendered collisions, panel alignment PASS.
- Wet-lab handoff: 4 pages.
- No `NaN` or Unicode replacement characters.

## Release URL

https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.15
