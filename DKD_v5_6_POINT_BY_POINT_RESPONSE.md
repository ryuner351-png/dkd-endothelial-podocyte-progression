# Point-by-point response to Reviewer #3

We thank the reviewer for the independent variance audit, image inspection and data-source review. We corrected the statistical implementation rather than changing only the text.

## 1. Standard-error consistency in vascular meta-analysis

The reviewer was correct that the script used bootstrap-CI-derived standard errors for vascular-pair pooling while the Methods stated analytic Hedges g variance. We changed the implementation so that:

- primary discovery-plus-glomerular pooling uses analytic Hedges g variance for every cohort;
- the two-cohort GSE30528 + GSE96804 sensitivity analysis uses the same analytic variance;
- individual-cohort bootstrap intervals remain display intervals and are no longer used to construct meta-analytic weights.

Updated estimates:

- primary VEGFA-KDR: `-1.98` (95% CI `-3.00` to `-0.96`; I2 `0.75`);
- primary EDN1-EDNRA: `+1.21` (`0.79` to `1.63`; I2 `0`);
- two-cohort VEGFA-KDR: `-1.63` (`-2.69` to `-0.57`; I2 `0.68`);
- two-cohort EDN1-EDNRA: `+1.19` (`0.70` to `1.68`; I2 `0`).

Methods, Results and Table 2 were updated.

## 2. GSE131882 technology label

GSE131882 is restored to Single-nucleus in Table 1 and Figure 1, and the Discussion now calls it the marker-only single-nucleus reference.

## 3. Figure overlaps

- Figure 5b: the legend was moved above the plotting area, and the data points are no longer covered.
- Figure 7c: the y-axis upper limit was increased to `2.7`, and the exact permutation annotation was moved above the data region.

## 4. Remaining annotation-dependent results

The marker-only annotation is used consistently for NNLS, direction and perturbation. Table 2's four-cohort and three-cohort immune sensitivities were regenerated from that reference.

The primary GSE261545 marker-program support analysis never used GSE131882 NNLS weights, which explains why its primary spatial estimates are unchanged. The separate distance-aware NNLS sensitivity does use the GSE131882 marker-only reference and was rerun; its new VEGFA-KDR index is `0.040` (spatial-permutation FDR `0.062`; Kruskal FDR `0.018`). Methods and Results now state this distinction.

## 5. GSE131882 donor decimals and Figure 5a

The donor values are now shown to six decimals:

- controls: `0.998821`, `1.000000`, `0.984384`;
- DKD: `0.994867`, `0.995591`, `1.000000`.

The difference remains `+0.0024` because it is calculated from the unrounded values. Figure 5a now includes Fibroblast and uses row-wise largest-remainder rounding; all six displayed donor columns sum to exactly `100.0%`. The Methods distinguishes the unrounded immune range (`3.9%-11.2%`) from the displayed one-decimal range (`4.0%-11.2%`).

## 6. Figure 8c and Table 4

We re-read the raw residue-distance table. All 60 cells in the ten-residue Figure 8c matrix are below `4.0 Å`; no `>4.0` cell is hidden in the current plot. The plotting code now masks finite values above `4.0` and labels them `>4.0`, and missing residue matches are labelled `–`.

All six recurrent contacts listed in Table 4 were verified below `4.0 Å` for every candidate. The complete residue-distance matrix remains in Source Data. The figure caption now states that the displayed scale covers all 60 current cells.

## 7. Text and formatting

- Table 5 uses the header `Formula/structure`, consistent with its note.
- The Results now mentions the compositional constraint on both T/NK and Myeloid multivariable coefficients.
- `or` was corrected to `and`; `95% interval` was changed to `95% CI`.
- Sentence-internal compound names are lowercase; table labels retain title case.
- Plant Latin names, including *Scutellaria*, are italicized.
- Redundant Vina citation text was removed from the software-source sentence.
- Diabetes and JCI DOI capitalization is internally consistent.

## Remaining boundaries

Author names, affiliations, CRediT, funding, journal-specific ethics wording and any Zenodo DOI remain author-owned fields. No wet-lab result was fabricated.
