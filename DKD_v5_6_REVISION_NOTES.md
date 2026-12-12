# DKD manuscript v5.6 revision notes

## Version boundary

- Retained source: `DKD_manuscript_paper_word_format_v5_5.*` and GitHub release `v1.0.8`.
- New source: `DKD_manuscript_paper_word_format_v5_6.md`.
- New deliverables: matching v5.6 DOCX, PDF, supplementary tables, cover letter, figures and reference-verification reports.
- GitHub release target: `v1.0.10`; `v1.0.9` remains unchanged.

## Core re-review corrections

### GSE131882 annotation synchronization

- The marker-only Harmony-Leiden labels are now the single primary reference for NNLS deconvolution, direction analysis and donor pseudobulk perturbation.
- The deconvolution reference no longer reads `cell_type_with_rescue`; NNLS now uses `cell_type_marker_only`, with marker-score immune subtyping.
- Figure 5a now includes Fibroblast as a ninth compartment. Displayed percentages are adjusted by largest remainder so each donor column sums to 100.0%.
- The text no longer calls the reference low-immune. The observed relative immune fraction is stated as 3.9% to 11.2%, with no claim about absolute immune prevalence.

### Cell-program and spatial audit

- Added the complete podocyte and endothelial program marker lists to Methods.
- Partial correlations and GSE261545/GSE307817 marker-program direction analyses use pair-specific leave-target-out programs.
- Added the 32-gene spatial NNLS signature and identified the six bulk markers absent from it.
- Clarified that the primary GSE261545 spatial support score is marker-program based, whereas the distance-aware NNLS analysis is a separate sensitivity.
- The updated GSE261545 primary support is +0.217 (95% CI +0.049 to +0.437); GSE307817 direction preference is +0.447 (95% CI +0.308 to +0.571).

### SEMA6A interpretation

- The Abstract and Results now state that SEMA6A-eGFR retained FDR significance only when the ABO trans variant was included (`q = 0.049`; cis-only `q = 0.168`).
- The Discussion no longer says that SEMA6A has more stable instrument behavior.

### GSE30529 compartment interpretation

- The Results now state that the first four axes were directionally concordant, while SEMA6A-PLXNA2 showed a strong tubulointerstitial-specific decrease.

### Technology labels

- GSE209781 is now labelled Single-cell.
- GSE195460 is now labelled Single-nucleus.
- GSE131882 is labelled Single-nucleus consistently with its frozen-cortex snRNA-seq source, Table 1 and Figure 1.

### Table and figure closure

- Table 2 includes the EDN1-EDNRA two-glomerular-cohort sensitivity estimate and states that analytic Hedges g standard errors were used.
- Primary three-cohort and two-cohort glomerular sensitivity analyses now both use analytic Hedges g variance; individual-cohort bootstrap intervals are display-only.
- Table 4 reports mean Vina scores to two decimals and seed SDs to three, and separates common from polar contacts.
- Table 6 restores a compact MW/TPSA/HBD/RotB column; the footnote no longer points to a nonexistent Table 4 descriptor column.
- Figure 8c has a 2.0-4.0 Å color scale and displays values above 4.0 Å explicitly.
- Figure 8d orders components from strongest to weakest.
- Figure 5b uses group colors for both KDR circles and FLT1 squares and adds a compact legend.
- Figure 5b legend moved above the plotting area; Figure 7c annotation moved above the data region.
- Figure 4a uses the American spelling `Colors`.

### Statistical values updated after rerun

- B/plasma pooled Hedges g: `1.1454` (95% CI `0.7661` to `1.5248`).
- Myeloid pooled Hedges g: `0.5580` (95% CI `0.1978` to `0.9183`).
- T/NK pooled Hedges g: `0.1239` (95% CI `-0.3129` to `0.5606`).
- Primary three-cohort VEGFA-KDR: `-1.9788` (95% CI `-3.0014` to `-0.9562`; I2 `0.749`).
- Primary three-cohort EDN1-EDNRA: `1.2083` (95% CI `0.7855` to `1.6311`; I2 `0`).
- Analytic-variance two-glomerular-cohort VEGFA-KDR: `-1.6256` (95% CI `-2.6850` to `-0.5661`; I2 `0.676`).
- Analytic-variance two-glomerular-cohort EDN1-EDNRA: `1.1871` (95% CI `0.6987` to `1.6756`; I2 `0`).
- Combined external AUCs: `0.94`, `0.78`, `0.86`.
- VEGFA-KDR communication difference: `-0.2061` (95% CI `-1.4979` to `1.2680`; exact P `0.800`).
- VEGFA-KDR endothelial-module Pearson correlation: `0.596` (permutation P `0.214`); Spearman rho `0.429` (P `0.417`).
## References

- Final reference set: 50 entries.
- Crossref/DataCite verification: 50/50 `VERIFIED`.
- DOI case is polished to publisher style for the named recent references.
- DOI paths will be displayed in the final PDF.

## Remaining author-owned fields

- Author names and affiliations.
- CRediT contributions.
- Funding statement.
- Journal-specific ethics wording.
- Zenodo DOI, if the authors choose to create one.

No author identity, ethics approval, wet-lab result or Zenodo identifier was fabricated.
