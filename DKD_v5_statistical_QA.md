# DKD v5 statistical reporting QA

## Scope

Audited: manuscript v5 Methods, Results, Figures 7–8 and their captions.

Boundary: this is a reporting audit of supplied analyses, not a re-analysis of raw clinical records. No patient-level or participant-level data were available.

## Independent unit and replication

- Bulk cohorts: sample/patient-level analysis; cells and spots were not treated as independent patients.
- Single-cell discovery and replication: donor-level analysis. GSE209781 has 3 control and 3 disease donors; GSE195460 has 1 control and 2 disease libraries and is explicitly descriptive.
- Communication perturbation: donor pseudobulk, 3 vs 3 donors; 10,000 bootstrap resamples and exact donor-label permutation.
- Module coupling: 6 donor-level observations; Pearson and Spearman permutation tests use 10,000 permutations.
- MR: genetic instrument as the within-analysis unit; outcomes are CKD, eGFR and diabetic eGFR. Instrument counts are 1–3.
- Docking: 91 formula structures; 88 completed the quick screen; focused compounds were run with 3 independent Vina seeds. Seeds measure search stability, not biological replication.

## Major checks

### P0 issues

None identified after correction.

- No cell, spot, technical replicate or docking seed is treated as an independent patient or biological donor.
- KDR–eGFR is no longer described as robust causal evidence; opposite instrument directions and I² = 0.88 are disclosed.
- Communication perturbation is labelled a mass-action proxy and reported as unresolved.
- Docking is not described as binding affinity, target engagement, receptor modulation or efficacy.

### P1 issues

1. MR remains sparse and exploratory.
   - Affected claim: prioritization of KDR and SEMA6A.
   - Boundary: 1–3 instruments, approximate pruning, no UKB-PPP 2023 replication, no colocalization or conditional analysis.
   - Current reporting: q, I², cis/trans status, instrument-level Wald ratios and leave-one-out direction are shown.

2. GSE209781 and GSE195460 are small external datasets.
   - Affected claim: single-cell directional replication.
   - Current reporting: donor counts, absent podocytes in one control donor, exact permutation result and descriptive-only status for GSE195460 are stated.

3. Docking does not establish cellular exposure or occupancy.
   - Affected claim: candidate prioritization.
   - Current reporting: redocking RMSD, seed variability and contact map are shown; binding, selectivity, exposure and efficacy are explicitly excluded.

4. No wet-lab result exists.
   - Affected claim: mechanistic validation.
   - Current reporting: the wet-lab section is labelled a planned protocol and no result is reported.

### P2 issues

- Figure 7 uses exact donor-label permutation tests with 3 vs 3 donors. This is intentionally descriptive; the manuscript does not promote it to confirmatory evidence.
- Figure 8 uses docking score as a search quantity. The caption states that points are seeds, bars are mean ± SD, and the score is not an experimental affinity.
- Some tables show effect sizes at different decimal precision because quantities and scales differ. This is not evidence that the same quantity was reported inconsistently.

## Statistical reporting retained in v5

- Effect size and 95% confidence interval are reported for pooled bulk, immune and MR estimates where available.
- Exact P values are reported for permutation analyses.
- BH q values are reported for the MR family.
- Figure captions define `n`, centre, spread, test and source-data availability.
- Negative and imprecise results remain visible.

## Reviewer-risk note

A statistical reviewer is most likely to challenge the sparse MR instruments, the six-donor perturbation pilot and the single-conformer docking setup. The manuscript now treats these as exploratory prioritization layers and does not use them to support causal or clinical efficacy claims.
