# DKD v1.0.6 release notes

This release applies the full Reviewer #1 correction set to manuscript v5.3.

## Scientific changes

- Replaced the fixed-effect calculation previously labelled random-effect IVW with DerSimonian–Laird random-effect IVW as the primary estimator.
- Recomputed all 15 BH q values. KDR–eGFR is no longer significant under random effects (P = 0.349, q = 0.585). SEMA6A–diabetic eGFR remains exploratory (q = 0.049).
- Corrected cis/trans Wald-ratio ordering and added outcome GWAS provenance and sample sizes.
- Changed GSE209781 NM03 from an invalid zero direction index to `NA` and excluded it from group summaries.
- Unified the six KDR formula candidates and corrected Figure 8d top-15 ordering.
- Added a direct discussion of the KDR ATP-site/DFG-out pharmacology paradox.
- Named Buyang Huanwu Decoction and documented all seven herbs, OB/DL filters and TCMSP coverage.

## Reporting changes

- Corrected the EDN1–EDNRA trajectory description, GSE30529 cohort terminology and GSE307817 pair-abundance/direction-preference mismatch.
- Repaired Figure 3 probability saturation by plotting the linear predictor.
- Added direction-index and spatial-preference formulas, endothelial-module scoring, progression-score labels, partial-correlation methods, platform preprocessing, the 38-gene deconvolution list, candidate-selection rules and PDB residue numbering.
- Added all table and Extended Data citations.
- Exported DOI-bearing references; 50/50 metadata checks pass.
- Rebuilt Word, PDF, supplementary tables and cover letter in the supplied paper-word format.

## Version boundary

The v1.0.5 tag and assets remain untouched. Manuscript source v5.2 remains in the repository as a historical version.

