# Point-by-point response to the second re-review

## 1. GSE131882 marker-only annotation consistency

We confirmed that the previous NNLS and virtual-perturbation scripts still read the rescue annotation field even though the direction analysis had moved to marker-only labels. We corrected both scripts so NNLS deconvolution, direction indices and donor pseudobulk perturbation all use `cell_type_marker_only`.

The affected NNLS and risk outputs were rerun. The primary immune estimates are now B/plasma g = 1.15 (0.77 to 1.52), myeloid g = 0.56 (0.20 to 0.92) and T/NK g = 0.12 (-0.31 to 0.56). The VEGFA-KDR communication difference is -0.21 (95% CI -1.50 to 1.27), and the endothelial-module Pearson correlation is 0.60.

Figure 5a now includes Fibroblast as a ninth compartment. The missing D2 fraction was Fibroblast rather than an unassigned cluster. Displayed percentages use largest-remainder rounding so each donor column sums to 100.0%. The text now reports relative immune labels of 3.9%-11.2% and does not call the reference low-immune.

## 2. SEMA6A ABO wording

The direction of the cis and trans SEMA6A instruments is concordant. The ABO trans variant is required for retained FDR significance, not for the direction itself. The Abstract, Results and Discussion now state that q = 0.049 becomes q = 0.168 after omitting rs8176743. The old Discussion phrase that SEMA6A had more stable instrument behavior was removed.

## 3. GSE30529 SEMA6A-PLXNA2

The Results now separate four concordant axes from SEMA6A-PLXNA2, which showed a strong tubulointerstitial-specific decrease (-2.38, -3.93 to -1.61) despite near-null glomerular estimates.

## 4. Single-cell versus single-nucleus labels

Table 1 now labels GSE209781 as Single-cell and GSE195460 as Single-nucleus. GSE131882 is labelled Single-cell consistently with the marker-only reference and Figure 1.

## 5. Table 6 physicochemical descriptors

Table 6 again contains a compact `MW/TPSA/HBD/RotB` column. The footnote now correctly points to Table 4 and Source Data only for CYS917 polar contacts and the complete residue-distance matrix.

## 6. Numerical and display corrections

- Table 2 now includes the EDN1-EDNRA two-cohort sensitivity estimate and the analytic Hedges g SE source.
- Table 4 states that Vina means use two decimals and seed SDs use three.
- Baicalin polar contacts to ARG1049 and ASN921 are explicitly described as complete-matrix contacts outside the ten-residue Figure 8c display.
- Figure 8c has a 2.0-4.0 A scale with a `>4.0` cell convention; Figure 8d orders strongest compounds at the top.
- Figure 5b uses blue/red group colors for both KDR circles and FLT1 squares and includes a legend.
- Figure 4a uses `Colors`.
- The Results and Table 3 use uniform precision for CKD/eGFR coefficients.
- The GSE131882 donor indices are shown at four decimal places, with the difference explicitly stated to use unrounded values.

## 7. Results, abstract and cross-references

The Abstract now lists luteolin, quercetin and baicalein because these are the primary assay panel. The immune/model Results paragraph includes `(Table 2)`. CKDGen outcome GWAS is marked partial for MR support in Figure 1b and its caption.

## 8. References

The final set remains 50 references. Crossref/DataCite verification returned 50/50 `VERIFIED`. DOI casing was aligned for the publisher-style examples identified in the review.
