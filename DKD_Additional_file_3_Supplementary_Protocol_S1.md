%% Title Additional file 3: Supplementary Protocol S1

**Project:** Evidence-graded translational framework for diabetic kidney disease progression and the VEGFA–KDR axis  
**Handoff status:** ready for experimental planning; no experiment has been executed  
**Receiving team:** glomerular endothelial cell, podocyte and target-engagement laboratory  
**Source manuscript:** DKD manuscript v5.6 / release v1.0.21

# 1. Decision objective

Test whether the prioritized formula-derived compounds engage KDR and produce a reproducible endothelial or barrier response that depends on KDR. The handoff is designed to reject unsupported compounds early. A negative result is not evidence of clinical inefficacy.

# 2. Candidate order

| Handoff order | Compound | Primary role | First experiment | Stop/go rule |
|---:|---|---|---|---|
| 1 | Luteolin | Primary chemical probe; B-ring catechol | Viability, CETSA/SPR and dose–response pKDR-Y1175 | Advance only after non-cytotoxic target engagement in at least two donors |
| 2 | Quercetin | Primary flavonol comparator | Same as luteolin | Same as luteolin |
| 3 | Baicalein | B-ring-unhydroxylated flavone | Same as luteolin | Same as luteolin |
| 4 | Kaempferol | Reserve quercetin analog | Run when positions 1–2 are discordant or supply fails | Advance only with reproducible target engagement |
| 5 | Paeoniflorigenone | Tetracyclic scaffold comparator | Target engagement and selectivity counterscreen | Retain only if scaffold-specific engagement is reproducible |
| 6 | Baicalin | Glycoside and exposure comparator | Solubility, exposure and target engagement | Retain only if cellular exposure and engagement are both measurable |

The order is not an efficacy ranking. Luteolin, quercetin and baicalein form the minimal chemical-contrast panel. Paeoniflorigenone and baicalin are higher-scoring but less tractable comparators.

CETSA, cellular thermal shift assay; SPR, surface plasmon resonance.

# 3. Cell system

- Human glomerular microvascular endothelial cells and human podocytes with traceable donor and ethics records.
- Endothelial identity: PECAM1, CDH5, KDR and VWF.
- Podocyte identity: NPHS1, NPHS2, WT1 and SYNPO.
- Minimum three biological donors. Technical replicates are summarized within donor.
- Record donor, passage, differentiation status, batch, compound lot, purity and assay date.

# 4. Perturbation and co-culture

1. Reduce KDR with two independent CRISPRi sgRNAs and two independent siRNAs against non-targeting controls.
2. Rescue with an sgRNA/siRNA-resistant KDR construct.
3. Reduce podocyte VEGFA with siRNA or a neutralizing antibody.
4. Use conditioned medium, Transwell or microfluidic co-culture.
5. Measure pKDR-Y1175 in basal and exogenous VEGFA-stimulated states so that inhibition and direct activation are distinguishable.

# 5. Assay sequence

## Gate 1 — identity and tractability

- Confirm cell identity and barrier formation.
- Test 0.3–30 µM compound concentrations for viability.
- Select non-cytotoxic concentrations for all subsequent assays.

## Gate 2 — direct target engagement

- Cellular thermal shift assay (CETSA), surface plasmon resonance (SPR) or isothermal titration calorimetry (ITC) across independent protein or cell preparations.
- Include a known KDR inhibitor as positive control.
- Include VEGFR-family counterscreens.
- Use NanoBRET where available.

## Gate 3 — KDR dependence

- Repeat the compound response after CRISPRi/siRNA KDR reduction.
- Require rescue to restore the response.
- A response that persists without KDR is not assigned to KDR.

## Gate 4 — cellular and barrier response

Endothelial endpoints:

- pKDR-Y1175, pAKT-S473 and p-eNOS-S1177.
- VE-cadherin localization, TEER and 70 kDa dextran permeability.

Podocyte endpoints:

- NPHS1, NPHS2, cleaved caspase-3, reactive oxygen species and cytoskeletal integrity.

Inflammatory endpoints:

- ICAM1, VCAM1, CCL2 and IL6.

# 6. Statistics and advancement criteria

- Use linear mixed-effects models with donor and batch random intercepts.
- Prespecify contrasts and apply Benjamini–Hochberg correction.
- A compound advances only when at least two donors show concordant target engagement and a concordant pathway or barrier response.
- Orthogonal KDR perturbation must confirm dependency.
- Report donor-level data and concentration–response curves, not only pooled P values.

# 7. Final handoff record

The receiving team should return:

- raw instrument files;
- the analysis script and software versions;
- donor-level source tables;
- concentration–response curves;
- CETSA/SPR/ITC traces;
- a signed decision log for Gates 1–4.

## Interpretation boundary

Docking scores and formula-database annotations are prioritization evidence only. They are not measured binding affinities, receptor modulation, tissue exposure, efficacy or safety.
