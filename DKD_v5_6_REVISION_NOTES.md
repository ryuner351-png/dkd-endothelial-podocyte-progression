# DKD manuscript v5.6 revision notes

## Version boundary

- Prior archived release: `v1.0.22`.
- New source: `DKD_manuscript_paper_word_format_v5_6_v1_0_23.md`.
- New deliverables: matching v5.6 DOCX, PDF, supplementary tables, cover letter, figures and reference-verification reports.
- GitHub release target: `v1.0.23`; earlier releases remain unchanged.

## v1.0.23 final editorial consistency

- Expanded ITC at first use in the Additional files section.
- Replaced legacy `extended analyses` and `progression-score model` with `supplementary analyses` and `progression-associated readout`.
- Added the calibration-separation limitation to the Discussion.
- Defined the pair-mean expression scale entering the logistic models.
- Added Additional file 2: Table S4 to MR source-data statements.
- Changed `|beta|` to `|β|`.
- Ordered Fig. 3a before Fig. 3b in first-citation order.
- Changed Additional file labels to en-dashes and a single PDF upload format.
- Programmatically verified that *Scutellaria* renders in italic.

## v1.0.22 final source-data reconciliation

- Corrected Figure 8 panel references to 8a for RMSD, 8b for GIG affinity, 8c for contacts and 8d for the Top 15 ranking.
- Distinguished the Top 15 figure from the Top 20 supplementary table and complete Source Data ranking.
- Restored GSE307817 values from source data: `-0.018`, `+0.447` and `+0.529` with their exact intervals.
- Explained the calibration slope and intercept tail behavior as small-sample bootstrap separation at n = 36.
- Added the same calibration limitation to the Abstract, Table 2 and Table 7.
- Labelled GSE96804 immune-minus-combined as a boundary difference.
- Ordered baicalin polar contacts as ASN921 and ARG1049 in the Table 4 note.
- Replaced the embedded Additional file 3 protocol text with a compact file manifest in the main manuscript.
- Moved the Fig. 3f legend to the lower-left.

## v1.0.21 supplementary, figure and reference integrity

- Reordered Additional file 2 as Table S1-S9 by first citation in the main text.
- Reordered Additional file 1 as Fig. S1 (feature stability), Fig. S2 (database consensus) and Fig. S3 (formula-component mapping).
- Replaced the main manuscript's embedded supplementary material with a complete Additional file manifest.
- Added main-text citations for every Supplementary Table S1-S9.
- Fixed six references whose actual author lists exceed six names so that they render the first six authors followed by `et al.`.
- Made model bootstrap resampling deterministic. Main Fig. 3a and Supplementary Fig. S1b now use the same GSE30529 CI lower bound of 0.61.
- Added 2,000-resample bootstrap CIs for calibration slope, intercept, Brier score and ECE.
- Documented the wide calibration intervals, the 27/36 observed prevalence and the DCA treat-all zero crossing at 0.75.
- Changed Fig. 3 panel order wording so Fig. 3a is cited before Fig. 3b, and Fig. 8c before Fig. 8d.
- Changed Fig. 5 from directional conservation to directional compatibility and replaced the Supplementary Fig. S3d row `P→E preserved / Not reversal` with `P→E compatible / Small sample; imprecise`.
- Corrected component, Hedges' g, spatial-localization and MR-axis unit labels in the figure scripts.
- Added NNLS min-max non-negative mapping, top 2,000-gene TruncatedSVD input and raw feature-scale details for the logistic models.

## v1.0.20 final reference formatting

- Converted in-text citations to BMC/Vancouver numeric square brackets with the BioMed Central CSL style.
- Replaced all 64 journal fields in the reference library with NLM title abbreviations.
- Moved the final reference library to `DKD_v5_6_references_v1_0_20.bib`.
- Updated Additional file 3 to release `v1.0.20`.
- No statistical estimate or evidence grade changed in this pass.

## v1.0.19 editorial and numerical consistency pass

- Corrected the B/plasma stage-adjustment interpretation. The leave-B/plasma-out partial correlations are `0.49`, `0.10`, `0.51` and `-0.26` in GSE142025, GSE30528, GSE96804 and GSE30529, respectively.
- Removed the incorrect statement that GSE96804 reversed sign and GSE30529 became positive after adjustment.
- Replaced the ambiguous `0.78-0.94` summary with the primary external rank-transport AUCs (`0.94`, `0.83`, `0.86`) and the prespecified label-free sensitivity range (`0.75-0.92`).
- Added the label-free transport sensitivity results to Results and Table 7.
- Corrected `GSE142025` from a glomerular cohort to the bulk kidney discovery cohort.
- Corrected FGFR3 wording to show that it was not significant either nominally or after correction (`all P >= 0.16`; `BH q >= 0.456`).
- Corrected the InChIKey statement to distinguish exact duplicate structures from shared 2D connectivity with different stereochemistry.
- Expanded MR, CKD, AUC, SD and HGNC at first use and removed the premature Fig. 4c citation from Methods.
- Corrected Table 1 BHD composition, Table 4 polar-contact ordering, Table 6 descriptor ordering and the CETSA/SPR abbreviation handling in Additional file 3.
- Switched in-text citations to BMC/Vancouver numeric square brackets using the BioMed Central CSL style.
- Verified 70/70 key claims, 52/52 references, 52 DOI strings, a 50-page PDF and zero sentences over 30 words in the main narrative.

## v1.0.18 mixed-evidence synthesis

- Added a consolidated evidence ledger that states the positive evidence is sufficient for a JTM Methodology framework but insufficient for a causal-target, mechanism or drug-efficacy article.
- Retained Table 7 as the manuscript-level composite matrix of positive, null, unresolved and excluded findings.
- Replaced the prior immune-only superiority statement with paired bootstrap differences. In GSE30529, immune minus combined was `+0.08` (95% CI `-0.15` to `+0.33`; bootstrap P `0.503`), whereas vascular minus combined was `-0.21` (`-0.40` to `-0.07`), favoring combined.
- Added stage- or disease-status-adjusted B/plasma rank partial correlations. The leave-B/plasma-out readout partial rho was `0.49`, `0.10`, `-0.26` and `0.51` in GSE142025, GSE30528, GSE30529 and GSE96804, respectively.
- Described directional evidence as compatible but imprecise and explicitly unable to distinguish preservation, reversal and no effect.
- Reframed docking as assay-probe prioritization in a type II inhibitor-bound, DFG-out KDR conformation. No activation or efficacy claim is permitted.
- Added Supplementary Tables S8 and S9 for paired AUC differences and stage-adjusted B/plasma correlations.
- Added a separate Discussion page after the standalone Table 7 page.
- Verified 70/70 key-claim checks, 52/52 reference checks, 52 displayed DOI strings and a 50-page main PDF.

## v1.0.17 Paperword formatting and language audit

- Converted the manuscript to US Letter with 1-inch margins.
- Removed header/footer page numbers.
- Verified Times New Roman 12 pt body text, 1.5 spacing, 18 pt bold title and 14 pt bold first-level headings.
- Restricted Abstract and Keywords bolding to their labels.
- Reapplied three-line table borders.
- Reduced main-narrative sentences over 30 words from 19 to 0.
- Corrected P-value precision and rounded principal readout metrics to the checklist convention.
- Added two direct Discussion comparisons with prior network-pharmacology and single-cohort DKD transcriptomic studies.
- Moved the long marker-gene lists and BHD composition into Additional file 2: Tables S6–S7.
- Added Table 7 to separate positive, null, unresolved and excluded evidence.
- Corrected the GSE30529 immune-versus-combined comparison after paired bootstrap testing.
- Added stage-adjusted B/plasma partial correlations, which showed substantial attenuation.
- Reworded directional claims as compatible but imprecise.
- Reframed docking outputs as assay probes with unresolved receptor direction.

## v1.0.16 JTM formatting and editorial positioning

- Retitled the manuscript as “An evidence-graded framework for translational target de-risking in heterogeneous diabetic kidney disease progression.”
- Rewrote the Abstract to 319 words, opening with DKD progression heterogeneity and translational attrition rather than network pharmacology.
- Added the cross-cohort 0.78–0.94 transport range, MR audit, conformational boundary analysis and multi-component formula benchmark.
- Added Translational Target Prioritization, Biomarker Stratification, Mendelian Randomization and Preclinical Attrition to the keywords.
- Recast the paper as a Journal of Translational Medicine Methodology article in the Disease Biomarkers section.
- Added a two-sentence early-development value statement before Limitations.
- Moved the full VEGFR2 expansion to the Introduction and used KDR (VEGFR2) in Methods.

## v1.0.16 additional-file conversion

- Replaced all Extended Data naming with Additional file 1: Supplementary Figs. S1–S3, Additional file 2: Supplementary Tables S1–S9 and Additional file 3: Supplementary Protocol S1.
- Rebuilt the supplementary table file so the database consensus table is S1 and the prior tables become S2–S5.
- Created separate Word and PDF packages for the three additional files.

## v1.0.15 narrative and readout revision

- Replaced the molecule-first title with “An evidence-graded translational framework separating reproducible progression signals from fragile target claims in diabetic kidney disease.”
- Repositioned the Abstract, Introduction, Results and Discussion around cohort reproducibility, ordinal progression, calibration and claim ceilings rather than VEGFA attenuation.
- Replaced the five-feature score narrative with a cross-sectional progression-associated readout. The underlying model retained the same five prespecified features.
- Added nested leave-one-out Platt calibration: inner leave-one-out fits the calibrator within each outer training fold, and the calibrator is applied to the held-out sample.
- Added calibration intercept/slope, Brier score, expected calibration error, a three-bin calibration curve and decision-curve analysis over thresholds 0.05–0.80.
- Added ordinal validation across control, early and advanced GSE142025 samples (Spearman ρ = 0.82; 20,000-permutation trend P < 0.001).
- Added a leave-B/plasma-out readout. B/plasma association persisted in GSE142025, GSE30528 and GSE96804 but not in tubulointerstitial GSE30529.
- Rebuilt Figure 3 as a six-panel readout figure and added Extended Data Figure 3 for coefficient stability and component dependence.
- Repositioned the cover letter for the Disease Biomarkers section of the Journal of Translational Medicine.

## v1.0.15 wet-lab handoff

- Rewrote Table 6 as a handoff matrix with an execution order.
- Rewrote Extended Data Protocol 1 as an executable handoff containing cell-system requirements, Gates 1–4, endpoint hierarchy and stop/go rules.
- Added a standalone wet-lab handoff file in Markdown, Word and PDF.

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

- GSE209781 is now labeled Single-cell.
- GSE195460 is now labeled Single-nucleus.
- GSE131882 is labeled Single-nucleus consistently with its frozen-cortex snRNA-seq source, Table 1 and Figure 1.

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
- VEGFA-KDR endothelial-module Pearson correlation after leave-target-out recalculation: `0.416` (permutation P `0.395`); Spearman rho `0.429` (P `0.417`).

## Final Reviewer #4 corrections

- MR outcome units were corrected to natural-log eGFR and the natural-log odds ratio for CKD. Figure 6 and Table 3 use the same units.
- The VEGFA-KDR endothelial coupling module was changed to `PECAM1`, `EMCN`, `FLT1` and `EGFL7`, removing both ligand `VEGFA` and receptor `KDR`. Figure 7d now reports Pearson r = 0.42 (P = 0.395) and Spearman rho = 0.43 (P = 0.417).
- The priority rule uses the same genetic gate in Methods and Table 5: at least two instruments, at least one cis instrument, concordant effects, stable leave-one-out direction, I2 < 0.5, BH q < 0.05 and no ABO-dependent trans instrument.
- GSE307817 is analysed at the slice level with complete exact label enumeration. The 27-metric BH family is stated as five pairs x five metrics plus two programs.
- Added the GSE142025 advanced-versus-control single-cohort effect and an all-non-control three-cohort sensitivity. The latter gives VEGFA-KDR `-1.77` (95% CI `-2.52` to `-1.01`) and EDN1-EDNRA `+1.02` (`0.58` to `1.45`).
- Added the L2 logistic model (`C = 0.5`, `liblinear`), GSE142025 log2 expression handling, single-cell QC thresholds, 15-nearest-neighbour graph, primary Leiden resolution 1.0 and the prespecified 25% leave-one-glomerulus stability boundary.
- Added the three failed 3D-embedding molecule IDs (`MOL001351`, `MOL007014`, `MOL007012`) and documented the distinct stereochemical InChIKeys of campesterol and campest-5-en-3beta-ol.
- Corrected baicalein to `B-ring-unhydroxylated flavone` and made the 2OH4-to-UniProt P35968 numbering offset explicitly `+2`.
- Figure 7a text collisions were removed; Figure 7b uses teal/violet target-pair colors; Figure 7c is titled as an unresolved donor-level communication score; Figure 3c labels training performance as `LOO AUC`.
- Tables 4-6 were widened after Word generation. Table 5 and Table 6 were inspected at full-page resolution to prevent identifier and decimal splitting.
## References

- Final reference set: 52 entries.
- Crossref/DataCite verification: 52/52 `VERIFIED`.
- DOI case is polished to publisher style for the named recent references.
- DOI paths will be displayed in the final PDF.

## Remaining author-owned fields

- Author names and affiliations.
- CRediT contributions.
- Funding statement.
- Journal-specific ethics wording.
- Zenodo DOI, if the authors choose to create one.

No author identity, ethics approval, wet-lab result or Zenodo identifier was fabricated.

## Final exact-enumeration and figure-data corrections

- GSE307817 now uses exact two-sided enumeration of every unique 4-of-12 slice-label assignment, rather than 5,000 Monte Carlo permutations. Complete metrics use all 495 assignments; metrics missing in one slice use 330 assignments.
- The exact two-sided P value is twice the smaller tail divided by all assignments, capped at 1. This gives P = 0.00404 for the VEGFA-KDR direction preference and FDR = 0.027 across the 27-metric family. The endothelial-program result is also P = 0.00404 and FDR = 0.027.
- Figure 7d now plots the actual pair-specific VEGFA-KDR module score after removing both ligand VEGFA and receptor KDR. The underlying module is `PECAM1`, `EMCN`, `FLT1` and `EGFL7`; plotted points, fitted line, Pearson r = 0.42 (P = 0.395) and Spearman rho = 0.43 (P = 0.417) now come from one data object.
- FGFR3 is described as statistically unsupported but inconclusive because only one to two instruments were matched; this is not evidence of no effect.
- Subfigure anchors were corrected to Fig. 3b for deconvolution, Fig. 3a for model transport and Fig. 7c,d for communication.
- Spelling is standardized to American English. GEO and KEGG are not re-expanded after first definition.

## Citation-anchor and Methods closure

- Removed premature standalone citations of Fig. 7a and Fig. 7b. The first Figure 7 citation is now the unified `Fig. 7a–d` in the communication-perturbation section after Fig. 6d.
- Rewrote FGFR3 as statistically unsupported but inconclusive because of sparse instruments, not as evidence of no effect.
- Expanded HGNC and LOO at first body use.
- Added exact Python/package versions, docking seeds and the GSE307817 98.8th-percentile threshold.

## Technical-review closure for v1.0.14

- Data availability and Code availability now display the complete `v1.0.23` release URLs, and the same URLs are embedded as clickable PDF hyperlinks.
- The first Figure 7 body citation is now `Fig. 7a–d`. No standalone `(Fig. 7a)` or `(Fig. 7b)` appears before Fig. 6d, and the first-citation order is Fig. 5, Fig. 6a–c, Fig. 6d, Fig. 7a–d.
- The visible URL text and PDF annotations were both checked after Word export; line wrapping in the PDF does not remove the displayed address.
