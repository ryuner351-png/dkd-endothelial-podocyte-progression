# DKD v5 figure QA

## Figure 7 — evidence ladder

- Source: `DKD_main_figures/figure7_evidence_ladder_v5.py`
- Primary output: `DKD_main_figures/Figure7_evidence_ladder_v5.svg`
- Source data: `DKD_main_figures/Figure7_source_data/`
- Final physical width: 183 mm
- Backend: Python/matplotlib only
- Editable text: `svg.fonttype = none`; PDF font type 42
- Static preflight: 21/21 PASS
- Rendered PDF glyph floor: minimum 5.8 pt; 0 below 5 pt
- Panel alignment: PASS; saved in `Figure7_evidence_ladder_v5.alignment.json`
- Rendered collision audit: PASS; 0 FAIL, 0 WARN
- Panels:
  - a: evidence claim ceiling by layer
  - b: instrument-level MR Wald ratios
  - c: donor-level communication perturbation
  - d: donor-level module coupling
- Statistics: exact donor-label permutation for 3 vs 3; 10,000-permutation Pearson/Spearman; 95% CI shown for MR instruments; n and test definitions are stated.
- Boundary: communication score is a mass-action proxy, not a GRN knockout or measured signal flux.

## Figure 8 — docking prioritization

- Source: `DKD_main_figures/figure8_docking_prioritization_v5.py`
- Primary output: `DKD_main_figures/Figure8_docking_prioritization_v5.svg`
- Source data: `DKD_main_figures/Figure8_source_data/`
- Final physical width: 183 mm
- Backend: Python/matplotlib only
- Editable text: `svg.fonttype = none`; PDF font type 42
- Static preflight: 21/21 PASS
- Rendered PDF glyph floor: minimum 5.6 pt; 0 below 5 pt
- Panel alignment: PASS; saved in `Figure8_docking_prioritization_v5.alignment.json`
- Rendered collision audit: PASS; 0 FAIL, 0 WARN
- Panels:
  - a: GIG redocking RMSD against the 2 Å threshold
  - b: three-seed candidate affinities
  - c: KDR pocket contact map
  - d: top formula virtual screen
- Statistics: three independent Vina seeds; points show seeds, error bars show mean ± SD; contact map uses minimum heavy-atom distance; red dots mark N/O pairs ≤3.5 Å.
- Boundary: docking scores are not measured binding affinities and do not establish receptor modulation, selectivity, exposure or efficacy.

## Final-size visual checks

- Figure 7 was inspected at 183 mm width; all four panels remain readable and no labels are clipped.
- Figure 8 was inspected at 183 mm width; contact-map labels use compact compound abbreviations and all contact marks remain distinguishable.
- Both figures are available as editable SVG, PDF, TIFF (600 dpi) and PNG preview.
- `Source data are provided` is stated in each figure caption.
