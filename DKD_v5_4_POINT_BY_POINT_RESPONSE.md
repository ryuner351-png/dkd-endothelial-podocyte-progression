# Point-by-point response to Reviewer #1

Thank you for the detailed audit. We agree that several reported estimates, figure labels and references were inconsistent. We corrected the analysis, regenerated all affected figures and tables, and revised the manuscript to distinguish association, exploratory genetics, structural docking and unexecuted experiments.

## 1. MR estimator, instrument direction and GWAS sources

The label "random-effects IVW" was not consistent with the fixed-effect calculation used in the previous table. We reran the two-or-more-instrument analyses with prespecified DerSimonian-Laird additive random-effects IVW.

For KDR-eGFR, the corrected primary estimate is beta `-0.0016` (95% CI `-0.0050` to `+0.0018`; `P = 0.349`; BH `q = 0.585`). The fixed-effect estimate remains `-0.0021` (95% CI `-0.0032` to `-0.0010`; `P < 0.001`) only as a heterogeneity-sensitive sensitivity analysis. Multiplicative random effects gave `P = 0.200`.

The cis/trans order is corrected: cis rs34231037 is `+0.00017`; trans rs635634 is `-0.0033`. Both trans instruments associated with ABO are now identified. Weighted median and MR-Egger are not used to define significance because one to three variants cannot support reliable pleiotropy-robust inference. CKDGen outcome sources, sample sizes and ancestry limits are now in Methods.

## 2. Figure 8 compound set and ranking

The old panels mixed candidate sets. All panels and tables now use the same six compounds: paeoniflorigenone, baicalin, luteolin, quercetin, kaempferol and baicalein.

Figure 8c now has a distance color bar and separate definitions for common contacts and polar N/O contacts. Figure 8d now uses the corrected ascending quick-screen order and displays all six focused candidates. Table 4 reports three-seed mean +/- SD without splitting the decimal values, and Table 6 reports herb, MOL_ID, OB/DL, Vina score and assay role.

## 3. VEGFA-KDR attenuation and KDR inhibitor-bound docking

We added an explicit pharmacological-direction caveat. PDB 2OH4 is a DFG-out type II inhibitor-bound KDR conformation. ATP-site occupancy by the flavonoids is compatible with kinase inhibition and cannot establish receptor activation. We therefore frame the docking output as an inhibitor-compatible target-engagement hypothesis, not a "restore VEGFA signaling" treatment claim. The experimental protocol measures pKDR-Y1175 in both basal and exogenous VEGFA-stimulated states.

## 4. Formula identity

The formula is now named Buyang Huanwu Decoction/Buyang Huanwu Tang in the Abstract, Introduction, Methods and Extended Data. The seven herbs are listed with Latin names and medicinal parts. The OB >= 30% and DL >= 0.18 filters are stated. Six herbs have TCMSP records; Dilong has none and was not imputed.

## 5. Single-cell statistics

GSE209781 donor NM03 had no podocytes, so the direction index is undefined and excluded. It is no longer plotted or analyzed as zero. The five evaluable donor values and descriptive difference `0.230` are reported without an unstable inferential interval.

We also state that a three-versus-three two-sided exact donor-label test cannot attain `P < 0.05`; its minimum attainable value is `0.10`. GSE131882 uses marker-only labels as the primary analysis and podocyte rescue as a sensitivity analysis.

## 6. Missing definitions and cohort descriptions

We added the direction-index formula, undefined-value rule, spatial direction-preference formula, endothelial identity module, GSE142025 binary label, partial-correlation method, scaling and transport rules, the 38 shared deconvolution genes, clustering resolutions and docking criteria.

GSE30529 is consistently described as tubulointerstitial and compartment-complementary. Vascular pooling excludes it; a two-glomerular-cohort sensitivity result is reported separately.

## 7. Numerical consistency

The following inconsistencies were corrected:

- EDN1-EDNRA is described as early-low and late-high rather than monotonically increasing.
- Figure 4d is discussed using direction preference, matching the plotted quantity.
- Figure 6 and Table 5 now agree on KDR/FGFR3 instrument counts.
- FGF1 is described as ETCM-supported but lacking consensus/docking support.
- Luteolin/seed decimal precision is unified.
- Resolution 1.2 and its ARI comparison are reported.
- The myeloid coefficient sign reversal is explained by compositional collinearity.

## 8. Figures, tables and citations

Tables 1-6 and all Extended Data figures, tables and protocol are cited from the main text. Missing panel citations were added. Figure 2c labels, Figure 3c observations, Figure 5a cell rows, Figure 7 abbreviations/color semantics and Figure 8 candidate annotations were corrected.

## 9. Terminology, abbreviations and gene symbols

The manuscript uses DKD consistently in the main disease narrative and preserves source labels only when necessary. Gene symbols are italicized and protein names are roman. TCMSP, HERB 2.0, ETCM 2.0, BH, CRISPRi, RNAi, CETSA and SPR are defined at first use. The podocyte marker list now uses NPHS1 (nephrin), NPHS2 (podocin), WT1 and SYNPO.

## 10. Data, code and references

The manuscript links to GitHub release `v1.0.7` for code, derived tables, figure source data, docking outputs and editable figures. No private or proprietary raw data are redistributed.

The final reference list contains 50 entries. Crossref/DataCite verification returned 50/50 `VERIFIED`, and all journal references display DOIs. Citation placements for HGNC, KEGG, MR, bootstrap and formula databases were corrected; unrelated sources were removed from the spatial-limitation and formula-mapping sentences.

## Remaining boundaries

Final author names, affiliations, CRediT roles, funding and any journal-specific ethics wording require author input. No wet-lab experiment, molecular dynamics or MM/PBSA analysis was performed, and the manuscript does not claim otherwise.
