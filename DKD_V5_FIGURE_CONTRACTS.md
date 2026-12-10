# DKD v5 figure contracts

## Figure 7

**Results-level question:** Does the evidence ladder support a mechanism claim for VEGFA–KDR?

**Figure-level claim:** Genetic, observational, communication and structural analyses prioritize KDR as a testable hypothesis, but the communication perturbation remains unresolved and the genetic signal is fragile.

**What could overturn the claim:** concordant KDR instruments, a reproducible donor-level communication effect, or direct KDR perturbation in endothelial cells.

**Decisive evidence:** instrument-level direction discordance for KDR–eGFR, exact P = 0.80 for the communication difference, and permutation P = 0.175 for module coupling.

**Archetype:** quantitative grid with a schematic-led claim ladder.

| Panel | Scientific question | Evidence role | Decisive comparison | Unique inference gain | Destination |
|---|---|---|---|---|---|
| a | Which layers support which claim? | setup / claim ceiling | layer-wise status | prevents cross-layer overclaim | main figure |
| b | Is the MR signal directionally stable? | orthogonal genetic check | instrument-level Wald ratios | shows KDR fragility and SEMA6A stability | main figure |
| c | Does communication perturbation change in disease? | perturbation proxy | control vs disease donor scores | shows the communication proxy is unresolved | main figure |
| d | Is communication coupled to endothelial identity? | mechanistic association | communication vs module score | bounds the possible cell-state interpretation | main figure |

## Figure 8

**Results-level question:** Does KDR docking identify credible first compounds for wet-lab testing?

**Figure-level claim:** The docking protocol recovers the 2OH4 control pose and prioritizes luteolin, quercetin and baicalein as structural candidates, without establishing binding or efficacy.

**What could overturn the claim:** failed redocking, unstable seed scores, no ATP-site contacts, or a non-selective/non-bindable profile in cells.

**Decisive evidence:** 0.86 Å GIG redocking RMSD, stable three-seed affinity for the three candidates, and recurrent KDR ATP-site contacts.

**Archetype:** mixed validation and prioritization grid.

| Panel | Scientific question | Evidence role | Decisive comparison | Unique inference gain | Destination |
|---|---|---|---|---|---|
| a | Is the docking protocol working on this receptor? | positive control | GIG redocking RMSD vs 2 Å | establishes protocol recovery | main figure |
| b | Are scores stable across search seeds? | robustness | three seeds against GIG control | distinguishes stable ranking from a single seed | main figure |
| c | Do candidates occupy the KDR pocket? | structural mechanism | contact residues and polar pairs | connects scores to a specific site | main figure |
| d | Which formula components survive screening? | prioritization | top quick-screen scores | identifies experimental shortlist | main figure |

## Shared export contract

- Backend: Python/matplotlib exclusively.
- Width: 183 mm, double-column Nature-family-style display width.
- Text: Arial/DejaVu Sans fallback, editable SVG text, PDF TrueType text.
- Format: SVG primary, PDF, TIFF 600 dpi, PNG preview.
- Statistics: n, replicate unit, spread definition and test appear in the legend or panel label.
- Source data: separate CSV bundles beside each figure.
- QA: static preflight, panel alignment, PDF glyph floor, collision audit and final-size visual inspection.
