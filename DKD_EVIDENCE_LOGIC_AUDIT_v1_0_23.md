# Evidence and logic audit for v1.0.23

## Decision

The current evidence is sufficient for a **Journal of Translational Medicine Methodology** article in the **Disease Biomarkers** section. It is not sufficient for a conventional causal-target, mechanism-of-action or drug-efficacy article.

The strongest positive result is reproducible, stage-associated disease stratification together with a reusable target de-risking framework. Genetic causality, communication perturbation, receptor direction and compound efficacy remain null, unresolved or untested. The manuscript therefore sells a framework that separates these evidence classes; it does not sell VEGFA as a validated therapeutic target.

## v1.0.19-v1.0.20 reconciliation

The editorial replacement list was checked against the analysis output before it was applied. One proposed sentence had reversed the GSE96804 and GSE30529 results and was rejected. The actual leave-B/plasma-out partial correlations are `0.49`, `0.10`, `0.51` and `-0.26` in GSE142025, GSE30528, GSE96804 and GSE30529, respectively. The manuscript therefore states that adjustment attenuated the positive glomerular correlations and shifted the near-zero GSE30529 correlation to `-0.26`.

The Abstract now distinguishes primary external rank-transport AUCs (`0.94`, `0.83`, `0.86`) from label-free sensitivity results (`0.75-0.92`). GSE142025 is identified as a bulk kidney cohort. FGFR3 is described as non-significant both nominally and after correction. Additional file 3 now carries release `v1.0.20` metadata and expands CETSA and SPR at first use.

The v1.0.20 pass changes reference formatting only: citations use BMC/Vancouver square brackets, and the 64 journal fields in the reference library use NLM title abbreviations. No statistical estimate, evidence grade or permitted conclusion changed.

## v1.0.21 supplementary integrity and figure reconciliation

The supplementary files now use continuous first-citation order. Main-text first citations proceed through Table S1-S9 without gaps, and Supplementary Figs. S1-S3 are ordered as feature stability, cross-database consensus and formula-component mapping. The main manuscript lists every table and no longer embeds a duplicate Table S1.

Deterministic bootstrap resampling now supplies the same GSE30529 confidence interval to the main and supplementary readout figures (lower bound 0.61). Calibration slope, intercept, Brier score and ECE have 2,000-resample bootstrap intervals. These intervals are wide, especially for slope and intercept, and are reported as such.

The GSE96804 immune-versus-combined bootstrap interval nearly touches zero (`-0.247` to `-0.001`; `P = 0.049`) and is treated as a boundary result, not robust superiority. Six reference entries that genuinely have more than six authors now render with the first six authors followed by `et al.`.

## v1.0.22 final source-data and figure-reference closure

Figure 8 citations now match the rendered panels: RMSD and the 2 Å threshold cite panel a, GIG affinity cites panel b, KDR contacts cite panel c, and the Top 15 ranking cites panel d. The Top 15 panel is explicitly distinguished from the Top 20 supplementary table and complete Source Data ranking.

GSE307817 values were restored from `GSE307817_group_summary.csv`: pair-score difference `-0.0184` (`-0.2951` to `0.2451`), direction preference `0.4468` (`0.3075` to `0.5709`) and endothelial-program difference `0.5291` (`0.3471` to `0.7406`). Displaying them to three decimals now reflects the source data rather than appending zeros to two-decimal estimates.

The calibration section now explains that the extreme slope and intercept upper bounds arise from small-sample bootstrap separation at n = 36. Abstract, Table 2 and Table 7 are aligned with that limitation. Additional file 3 is listed only as a separately uploaded file and its full protocol body has been removed from the main manuscript.

## v1.0.23 final editorial consistency

The final pass expands ITC at first use, replaces legacy `extended analyses` and `progression-score model` wording with `supplementary analyses` and `progression-associated readout`, adds the calibration-separation limitation to the Discussion, and defines the derived pair-mean expression scale entering the logistic models. All MR source-data references now include Additional file 2: Table S4. Figure 3a now precedes Fig. 3b in first-citation order. Additional files are described with en-dashes and a single PDF format for submission.

## Is the positive evidence enough?

Yes for the framework-level claim, no for a target-level claim.

| Submission frame | Evidence sufficiency | Reason |
|---|---|---|
| JTM Methodology / Disease Biomarkers | Sufficient | Positive progression association, ordinal gradient, cross-cohort disease discrimination and a transparent evidence hierarchy are the contribution |
| Traditional biomarker prediction paper | Insufficient without revision | The available outcome is a cross-sectional disease-stage label, not incident eGFR decline, albuminuria progression or kidney failure |
| Mechanism paper centred on VEGFA-KDR | Insufficient | Directional and communication analyses are imprecise, and MR does not provide a robust causal anchor |
| Drug-discovery paper centred on BHD compounds | Insufficient | Docking used an inhibitor-bound conformation and no target engagement, exposure, safety or efficacy experiment was performed |

## Composite evidence status

| Domain | Status | Permitted claim |
|---|---|---|
| Cross-cohort VEGFA-KDR joint transcript abundance | Positive | Reproducible disease-progression association |
| B/plasma signal | Positive but stage-coupled | Compartment-dependent immune context; not a stage-independent mechanism |
| Five-feature progression readout | Positive for disease classification | Cross-sectional progression-associated readout with internal ordinal validation |
| Calibration and decision curves | Exploratory positive | Behaviour of the readout under the observed case-control label, not clinical utility |
| KDR MR | Null / heterogeneous | No robust causal anchor |
| SEMA6A MR | ABO-dependent | Fragile exploratory genetic lead |
| Communication perturbation | Null / unresolved | No perturbation-effect claim |
| Endothelial coupling | Null / unresolved | No coupling claim |
| KDR docking | Structural search positive | Assay-probe prioritization only |
| Compound efficacy | Not tested | No efficacy, safety, exposure or receptor-direction claim |

## Logic defects corrected in this version

1. External AUCs are explicitly disease-classification and rank-transport metrics, not incident-progression prediction.
2. Decision-curve utility is qualified by the observed case-control prevalence.
3. The previous suggestion that immune-only discrimination exceeded the combined model in GSE30529 was removed. Paired bootstrap did not resolve the difference.
4. B/plasma correlations were adjusted for stage or disease status. Their attenuation is reported as evidence of disease-severity coupling.
5. Directional results are described as compatible but imprecise, not preserved.
6. Docking is described as defining assay probes with unresolved receptor direction, not therapeutic candidates.
7. Sparse MR nulls are described as inconclusive where instrument counts are too small to exclude an effect.
8. Table 7 now consolidates positive, null, unresolved and excluded claims in one matrix.
9. The Conclusion states directly that causal, communicative, directional and efficacy claims remain null or unresolved.

## Remaining non-fatal logic boundaries

1. **Cross-sectional outcome.** The readout is validated against disease stage, not incident progression. Its calibration and decision curve belong to the observed case-control label.
2. **Internal ordinal validation.** Control, early and advanced stages are available only in GSE142025. External cohorts provide binary disease labels and cannot independently validate ordinal ordering.
3. **Annotation dependence.** The single-nucleus reference and marker-only deconvolution influence the immune features. The result requires external annotation or pseudobulk validation.
4. **Stage coupling.** B/plasma signal is not independent of disease severity, so it is contextual rather than an established mediator.
5. **Weak genetic anchor.** The MR analyses use one to three instruments, approximate pruning, a predominantly European pQTL source and no colocalization. They support auditing, not causality.
6. **Direction is not signalling flux.** Co-expression compatibility and donor direction indices cannot distinguish preserved, reversed or absent physical signalling.
7. **Low-power perturbation.** A three-versus-three exact test cannot reach P < 0.05; non-significance is not proof of no effect.
8. **Static structural model.** PDB 2OH4 is an inhibitor-bound, DFG-out conformation. Docking cannot establish affinity, selectivity, activation, inhibition or exposure.
9. **Formula specificity.** TCMSP mappings do not establish botanical identity, quality control, compound content or tissue exposure.
10. **No wet-lab evidence.** Receptor engagement, pathway direction, barrier function, safety and efficacy remain future experiments.

## Highest-value strengthening, in priority order

1. Add a longitudinal cohort with eGFR decline, albuminuria progression or kidney failure. Report time-to-event discrimination, calibration and decision curves with incident outcomes.
2. Repeat the progression readout in an outcome cohort using prespecified thresholds and TRIPOD-compliant reporting without re-optimizing cutoffs.
3. Add independent cell-type annotation or pseudobulk validation for endothelial, podocyte and B/plasma signals.
4. Add UKB-PPP pQTL MR and Bayesian colocalization for KDR and SEMA6A.
5. Resolve the KDR direction paradox with ligand-stimulated pKDR-Y1175 in the presence and absence of each compound.
6. Add CETSA or SPR target engagement, followed by KDR CRISPRi/rescue, AKT/eNOS and barrier endpoints.
7. Benchmark deconvolution against an independently published kidney signature and report bias, calibration and confidence intervals.
8. Test whether B/plasma context explains progression signal independently of disease stage with mediation or pathway analysis.

## Claims that require new data

- Do not claim that VEGFA-KDR activation is restored.
- Do not call the compounds renoprotective.
- Do not call the readout a prognostic or clinical prediction model.
- Do not treat a docking score as affinity, selectivity or target engagement.
- Do not treat the framework-level positive result as proof of target efficacy.
