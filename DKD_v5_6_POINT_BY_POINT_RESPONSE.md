# Point-by-point response to the latest re-review

We thank the reviewer for the independent statistical, figure-level and chemical audit. All actionable points were corrected in the implementation and propagated to the manuscript, figures and tables.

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

The primary GSE261545 marker-program support analysis never used GSE131882 NNLS weights; it was rerun with pair-specific leave-target-out programs. The separate distance-aware NNLS sensitivity uses the GSE131882 marker-only reference and was also rerun; its VEGFA-KDR index is `0.040` (spatial-permutation FDR `0.062`; Kruskal FDR `0.018`). Methods and Results now state this distinction.

## 5. GSE131882 donor decimals and Figure 5a

The donor values are now shown to six decimals:

- controls: `0.998821`, `1.000000`, `0.984384`;
- DKD: `0.994867`, `0.995591`, `1.000000`.

The difference remains `+0.0024` because it is calculated from the unrounded values. Figure 5a now includes Fibroblast and uses row-wise largest-remainder rounding; all six displayed donor columns sum to exactly `100.0%`. The Methods distinguishes the unrounded immune range (`3.9%-11.2%`) from the displayed one-decimal range (`4.0%-11.2%`).

## 6. Figure 8c and Table 4

We re-read the raw residue-distance table. All 60 cells in the ten-residue Figure 8c matrix are below `4.0 Å`; no `>4.0` cell is hidden in the current plot. The plotting code now masks finite values above `4.0` and labels them `>4.0`, and missing residue matches are labeled `–`.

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

## Final reconciliation for the latest re-review

### 1. MR outcome units

The Methods, Figure 6 and Table 3 now use natural-log eGFR units rather than SD units. CKD remains on the natural-log odds-ratio scale.

### 2. Endothelial-module circularity

The VEGFA-KDR coupling module now contains `PECAM1`, `EMCN`, `FLT1` and `EGFL7`, with both VEGFA and KDR removed. The revised donor-level estimates are Pearson r = 0.42 (permutation P = 0.395) and Spearman rho = 0.43 (P = 0.417). Figure 7d, Methods, Results and the key-claim audit agree.

### 3. Priority-rule consistency

Methods and Table 5 now share one genetic gate: at least two instruments, at least one cis instrument, concordant effects, stable leave-one-out direction, I2 < 0.5, BH q < 0.05 and no ABO-dependent trans instrument. SEMA6A is recorded as partial/downgraded and KDR fails genetic stability.

### 4. GSE307817 analysis unit and test

The analysis unit is the slice. Complete exact enumeration evaluates all 495 unique 4-of-12 label assignments; metrics missing in one slice evaluate all 330 assignments. Two-sided P values use twice the smaller tail divided by all assignments. BH correction uses 27 prespecified metrics: five pairs x five metrics plus two programs.

### 5. GSE142025 grouping

The advanced-only vascular analysis is retained for staging because the cohort explicitly separates early and advanced disease. The single-cohort Hedges g is now reported, and the all-non-control sensitivity is included. The three-cohort all-non-control synthesis remains directionally consistent.

### 6. Reproducibility details

The manuscript now specifies the L2 logistic model (`C = 0.5`, `liblinear`), the use of archived log2 expression values, single-cell QC thresholds, normalization, the 15-nearest-neighbour graph, primary Leiden resolution 1.0, the 25% leave-one-glomerulus stability boundary and the complete GitHub release URL.

### 7. Chemical and structural corrections

Baicalein is described as a `B-ring-unhydroxylated flavone`. The strict PDB 2OH4-to-UniProt P35968 `+2` numbering offset is stated. The failed embedding molecules are listed, and the distinct campesterol/campest-5-en-3beta-ol InChIKeys are reported.

### 8. Figure and table corrections

Figure 7a no longer contains overlapping text. Figure 7b uses target-specific teal/violet colors, and Figure 7c is titled as a baseline donor-level communication result rather than a restoration result. Figure 3c uses `LOO AUC`. Tables 4-6 were widened in Word and inspected in the rendered PDF.

### 9. Complete enumeration for GSE307817

The slice-level test is no longer Monte Carlo. We enumerated every unique assignment of four DKD labels among 12 slices (495 assignments), or among 11 evaluable slices (330 assignments) when a metric was missing. The two-sided exact P value is twice the smaller tail divided by all assignments. VEGFA-KDR direction preference is P = 0.00404 and FDR = 0.027.

### 10. Figure 7d data consistency

Figure 7d now plots the VEGFA-KDR-specific four-gene module `PECAM1`, `EMCN`, `FLT1` and `EGFL7`, with VEGFA and KDR removed. The displayed donor points and fitted line use the same values as the reported Pearson r = 0.42 (P = 0.395) and Spearman rho = 0.43 (P = 0.417).

### 11. FGFR3, figure anchors and language

FGFR3 is now described as statistically unsupported but inconclusive because only one to two instruments were matched; this is not evidence of no effect. Deconvolution and model-transport sentences point to Fig. 3b and Fig. 3a, respectively. American spelling is used consistently, and GEO and KEGG are not expanded again after first definition.

### 12. Final citation and Methods pass

The premature standalone citations of Fig. 7a and Fig. 7b were removed. Figure 7 is now first cited as `Fig. 7a–d` in the communication-perturbation section after Fig. 6d, so the first-citation order is Fig. 5, Fig. 6a-c, Fig. 6d and then Fig. 7a-d. FGFR3 is stated as statistically unsupported but inconclusive because the matched instrument set is sparse; this is explicitly not evidence of no effect. HGNC and LOO are expanded at first body use, and Methods now reports exact software versions, integration and clustering package versions, docking seeds and the GSE307817 per-slice 98.8th-percentile definition.

### 13. Technical-review links and figure ordering

Data availability and Code availability now show the complete `v1.0.14` release URL rather than a hidden Markdown target. The same addresses are embedded as clickable PDF hyperlinks. The standalone Fig. 7a and Fig. 7b citations before Fig. 6d were removed, and Figure 7 is first cited as `Fig. 7a–d` in the next results section. This closes the two remaining technical-review items without changing any scientific estimate.

## 14. Framework-first narrative

We agree that the paper should sell the evidence-graded translational framework rather than a VEGFA attenuation result. The title is now “An evidence-graded translational framework separating reproducible progression signals from fragile target claims in diabetic kidney disease.” The Abstract, Introduction, Results headings and Discussion now prioritize cohort reproducibility, ordinal progression, a calibrated readout and explicit claim ceilings. VEGFA–KDR is retained as one reproducible interface component and as the anchor for a bounded experimental program, not as the primary claim. The cover letter has been repositioned for the **Disease Biomarkers** section of the *Journal of Translational Medicine*.

## 15. Progression-associated readout

We converted the five-feature score into a cross-sectional progression-associated readout. The underlying five prespecified features are unchanged, but the analysis now includes nested leave-one-out Platt calibration, calibration intercept and slope, Brier score, expected calibration error, calibration curves, decision-curve analysis over thresholds 0.05–0.80 and ordinal validation across control, early and advanced GSE142025 stage. The readout achieved LOO AUC 0.97 and external rank AUC 0.94/0.83/0.86. Calibration showed slope 1.03, intercept 0.05, Brier score 0.064 and expected calibration error 0.038; ordinal Spearman ρ was 0.82 with a 20,000-permutation trend P < 0.001. Because absolute probabilities saturated externally, external results are named rank transport and are not described as calibrated clinical risk.

The B/plasma relationship was also made non-circular. The full readout correlates with B/plasma because the component is included. We therefore fitted a leave-B/plasma-out readout. Its correlation with B/plasma persisted in GSE142025, GSE30528 and GSE96804 but not in tubulointerstitial GSE30529. The manuscript now states this compartment difference explicitly.

## 16. Executable wet-lab handoff

Table 6 is now a wet-lab handoff matrix with an assay-execution order. Additional file 3: Supplementary Protocol S1 is an executable handoff package with recipient/status information, cell-system criteria, perturbation and co-culture steps, Gates 1–4, endpoint hierarchy, statistical rules and stop/go criteria. Markdown, Word and PDF versions are provided for the receiving laboratory. The manuscript states clearly that no experiment has been performed and that a negative result is not evidence of clinical inefficacy.

## 17. JTM first-screen positioning

The title is now “An evidence-graded framework for translational target de-risking in heterogeneous diabetic kidney disease progression.” The Abstract has been reduced to 319 words and opens with DKD progression heterogeneity and preclinical attrition. Network pharmacology no longer occupies the opening position. The multi-component formula is described as a real-world benchmark for applying the framework, not as an efficacy claim.

The Cover Letter identifies the article type as **Methodology** and requests consideration in the Disease Biomarkers section of the *Journal of Translational Medicine*. It emphasizes reduction of early-development risk before expensive primary-cell and animal work.

## 18. BMC/JTM additional-file conversion

All Nature-style Extended Data labels were removed. Additional file 1 contains Supplementary Figs. S1–S3; Additional file 2 contains Supplementary Tables S1–S9; Additional file 3 contains Supplementary Protocol S1. The prior supplementary tables were renumbered so that the database consensus table is S1 and the remaining six tables are S2–S7.

## 19. Acronym and clinical-translation polishing

The Abstract no longer includes the docking RMSD. VEGFR2 is expanded in Introduction paragraph 2 and Methods uses KDR (VEGFR2). Four translational keywords were added: Translational Target Prioritization, Biomarker Stratification, Mendelian Randomization and Preclinical Attrition. A two-sentence early-development value statement was added immediately before Limitations.

## 20. Paperword compliance audit

The manuscript was converted to US Letter with 1-inch margins. Header/footer page numbers were removed. Body text uses Times New Roman 12 pt with 1.5 spacing; the title is 18 pt bold and first-level headings are 14 pt bold. Abstract and Keywords labels are bold while their body text is normal. All tables were reapplied as three-line tables.

Long sentences were reduced from 19 to 0 in the main narrative. P-value formatting violations were reduced to 0. Principal readout metrics were rounded to the checklist convention, and long gene lists and BHD composition were moved to Additional file 2: Tables S6–S7. Two direct Discussion comparisons with prior network-pharmacology and single-cohort transcriptomic studies were added.

## 21. Mixed-evidence and negative-result synthesis

The revision now separates framework-level positive evidence from target-level null or unresolved evidence. Table 7 summarizes positive, null, unresolved and excluded claims in one matrix. Paired bootstrap analysis replaced the prior statement that immune-only discrimination exceeded the combined model in GSE30529; that difference was not statistically resolved. B/plasma correlations were also adjusted for stage or disease status and attenuated substantially, showing partial severity confounding. Directional evidence is now described as compatible but imprecise, and docked compounds are assay probes rather than therapeutic candidates.

## 22. Positive sufficiency and remaining logical boundaries

We now state the evidence threshold explicitly. The study has sufficient positive evidence for a JTM Methodology article whose contribution is reproducible progression stratification and a target de-risking framework. It does not have sufficient target-level evidence for a causal VEGFA-KDR mechanism or a compound-efficacy article.

The remaining boundaries are reported rather than hidden: the outcome is cross-sectional; ordinal validation is internal to GSE142025; external cohorts provide binary disease labels; B/plasma signal is stage-coupled; MR uses sparse instruments without colocalization; three-versus-three perturbation tests are low-powered; direction indices do not measure physical signalling; docking used one inhibitor-bound conformation; and no target-engagement or wet-lab efficacy result exists.

Supplementary Table S8 provides all paired AUC differences. Supplementary Table S9 provides stage-adjusted B/plasma correlations. Table 7 maps each positive, null, unresolved and excluded domain to its permitted conclusion. The final Conclusion limits positive claims to progression association, disease classification and decision gating.

## 23. v1.0.19 numerical and style reconciliation

The editorial replacement list was checked against the analysis output before application. One proposed wording reversed the GSE96804 and GSE30529 results and was therefore not adopted. The actual leave-B/plasma-out partial correlations are `0.49` in GSE142025, `0.10` in GSE30528, `0.51` in GSE96804 and `-0.26` in GSE30529.

The Abstract now reports the primary external AUCs (`0.94`, `0.83`, `0.86`) and the label-free sensitivity range (`0.75-0.92`) without conflating them. GSE142025 is described as the bulk kidney discovery cohort. FGFR3 is stated to be non-significant both nominally and after correction. Additional file 3 now reports release `v1.0.19` and expands CETSA and SPR at first use.

In-text citations were converted to BMC/Vancouver numeric square brackets with the BioMed Central CSL style. Additional file 2 remains organized as Supplementary Tables S1-S9 because S6 and S7 are present and the manuscript uses S8 and S9; renumbering to S1-S3 would break existing cross-references.

## 24. Final reference formatting

The reference library used in v1.0.20 applies NLM journal abbreviations to all 64 journal fields. In-text citations remain numeric BMC/Vancouver square brackets. This pass does not alter any estimate, model, table value or permitted conclusion.

## 25. Supplementary integrity, bootstrap and figure-text reconciliation

The supplementary files are now numbered by first main-text citation. Additional file 2 runs continuously as Table S1-S9: BHD composition, shared markers, donor direction indices, complete MR table, top-20 docking screen, compound tractability, database consensus, paired AUC differences and stage-adjusted B/plasma correlations. Additional file 1 runs as Fig. S1 feature stability, Fig. S2 database consensus and Fig. S3 formula-component mapping. The main Additional files section lists all nine tables, and the duplicate embedded Table S1 has been removed.

Six references whose actual author lists exceed six names now show the first six authors followed by `et al.`. A deterministic bootstrap seed now gives the same GSE30529 lower confidence bound in Fig. 3a and Supplementary Fig. S1b. Calibration slope, intercept, Brier score and ECE now have 2,000-resample bootstrap intervals. The intervals are wide and are reported without suggesting clinical precision. The GSE96804 immune-versus-combined result is labelled a boundary finding because its interval nearly touches zero.

Figure 5 now describes directional compatibility rather than conservation. The formula evidence ladder now shows `P→E compatible / Small sample; imprecise`. The panels cite Fig. 3a before 3b, Fig. 8c before 8d, and the methods now disclose NNLS min-max mapping, the 2,000-gene TruncatedSVD input and the unstandardized feature scale entering the logistic training folds.

## 26. Final source-data and panel-level closure

Figure 8 references now match the rendered panels: RMSD and the 2 Å threshold cite Fig. 8a, GIG affinity cites Fig. 8b, pocket contacts cite Fig. 8c and the Top 15 ranking cites Fig. 8d. The text distinguishes Top 15 from Top 20 and from the complete Source Data ranking.

GSE307817 is restored to source precision: `-0.018` (`-0.295` to `+0.245`), `+0.447` (`+0.308` to `+0.571`) and `+0.529` (`+0.347` to `+0.741`). The calibration section now explains that the extreme slope and intercept upper tails arise from small-sample bootstrap separation at n = 36. Abstract, Table 2 and Table 7 state the same limitation. GSE96804 is explicitly labelled an immune-minus-combined boundary result. Additional file 3 is now listed only as a separately uploaded file, and its protocol body has been removed from the main manuscript.

## 27. Final terminology and submission-format pass

ITC is expanded at first use. The old terms `extended analyses` and `progression-score model` have been replaced with `supplementary analyses` and `progression-associated readout`. The Discussion now repeats the calibration-separation limitation. The logistic input is defined as a derived pair-mean expression scale using platform-distributed gene values without cohort-level z standardization. MR source-data statements point to Additional file 2: Table S4. `|beta|` was corrected to `|β|`, Fig. 3a precedes Fig. 3b, and the Additional files section uses en-dashes and one PDF format per upload. The rendered *Scutellaria* text was verified as italic.
