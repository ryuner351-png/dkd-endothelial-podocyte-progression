# DKD endothelial-podocyte progression analysis

This repository contains the reproducible analysis materials for:

> An evidence-graded framework for translational target de-risking in heterogeneous diabetic kidney disease progression

Repository URL: https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression

Archived manuscript release: https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.23

## Study scope

The project integrates:

- four bulk kidney cohorts, including the independent tubulointerstitial GSE30529 cohort;
- glomerular spatial transcriptomic resources;
- single-cell and single-nucleus directional analysis;
- single-cell-reference deconvolution;
- cross-cohort validation of a calibrated, cross-sectional progression-associated readout with ordinal and decision-curve analysis;
- a JTM/BMC-compatible Additional file package (Supplementary Figs. S1–S3, Tables S1–S9 and Protocol S1);
- exploratory plasma-protein Mendelian randomization;
- instrument-level MR robustness auditing;
- communication-level virtual perturbation;
- AutoDock Vina docking of formula components to KDR;
- exploratory TCMSP/HERB/ETCM formula-target annotation;
- a pre-specified, not-yet-executed Supplementary Protocol S1 with assay order, gates and stop/go rules.
- a hierarchical priority rule that assigns targets and compounds to evidence tracks without cross-gate weighting.
- a composite evidence-status matrix that separates positive, null, unresolved and excluded claims.
- a `paper word` formatted manuscript, Supplementary Materials Word file, cover letter and drawio graphical-abstract package.

The positive claim is sufficient for a JTM Methodology framework: reproducible progression stratification, disease classification and target de-risking. It is not sufficient for a causal-target, mechanism-of-action or drug-efficacy article. Genetic, communication-perturbation and docking results are prioritization layers, not causal or efficacy evidence.

## Repository contents

```text
code/       Analysis and figure-generation scripts
figures/    Main and Extended Data figures as SVG, PDF, PNG and audit metadata
results/    Processed result tables, source data and JSON summaries
*.docx      Word manuscript
*.pdf       Rendered manuscript
*.md        Markdown manuscript, QA reports and availability notes
*.bib       Reference library
```

The repository includes manuscript-ready SVG/PDF figures once. High-resolution TIFF files and public GEO raw data are not redistributed because they are large or can be downloaded from the original archives.

## Key results

- VEGFA-KDR abundance decreases along the GSE142025 progression trajectory and reproduces in independent glomerular cohorts.
- GSE30529 provides compartment-complementary tubulointerstitial support and is not pooled with glomerular cohorts.
- B/plasma-cell signal increases across four cohorts (pooled Hedges g = 1.15, 95% CI 0.77 to 1.52, I2 = 0).
- Myeloid signal increases more modestly (g = 0.56, 0.20 to 0.92), while T/NK changes are inconsistent.
- The five-feature progression readout reaches LOO AUC 0.97 and external rank AUCs of 0.94, 0.83 and 0.86. Its development-cohort calibration slope is 1.03 and ordinal Spearman rho is 0.82. It is cross-sectional and is not a time-to-event model.
- External probabilities saturate on two platforms, so external performance is reported only as within-cohort rank transport.
- Paired bootstrap analysis did not resolve immune-only versus combined discrimination. In GSE30529, immune minus combined was +0.08 (95% CI -0.15 to +0.33), whereas vascular minus combined was -0.21 (-0.40 to -0.07), favoring combined.
- Removing B/plasma from the readout preserves its association with B/plasma in GSE142025, GSE30528 and GSE96804 but not in tubulointerstitial GSE30529.
- Stage- or disease-status-adjusted leave-B/plasma partial correlations are 0.49, 0.10, 0.51 and -0.26 in GSE142025, GSE30528, GSE96804 and GSE30529, respectively.
- MR results are exploratory: 1–3 instruments were available. The fixed-effect KDR–eGFR estimate was heterogeneous and not robust under DerSimonian–Laird random effects (P = 0.349, q = 0.585). SEMA6A–diabetic eGFR retained FDR significance only when the ABO trans instrument was included (q = 0.049; cis-only q = 0.168).
- GSE131882 is treated as a frozen-cortex single-nucleus reference; marker-only labels are used consistently for deconvolution, direction and perturbation.
- Communication-level perturbation did not resolve a disease difference (VEGFA–KDR exact P = 0.80).
- Leave-target-out endothelial coupling was also unresolved (Pearson r = 0.42, P = 0.395; Spearman rho = 0.43, P = 0.417).
- The GSE307817 boundary analysis uses complete exact enumeration of all 495 slice-label assignments, not Monte Carlo resampling.
- KDR co-crystal redocking recovered the 2OH4 GIG pose at 0.86 Å RMSD; luteolin, quercetin and baicalein were prioritized for wet-lab testing.
- No docking score is treated as binding affinity, receptor modulation or efficacy.

## Public data

No new patient-level data were generated. The study reuses public GEO and OpenGWAS resources. See `DATA_SOURCES.tsv` for accessions and `REPRODUCIBILITY.md` for expected local directory placement.

## Reproduction

```bash
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
```

The analysis scripts expect the raw public datasets under `data/` using the paths documented in `REPRODUCIBILITY.md`. Processed results sufficient to inspect the reported figures are already present in `results/`.

## Figure map

| Figure | File stem | Main source tables |
|---|---|---|
| Fig. 1 | `Figure1_evidence_design` | `results/bulk_immune_risk_summary.json` |
| Fig. 2 | `Figure2_progression_validation` | `results/external_bulk_validation.csv`, `results/GSE142025_stage_results.csv` |
| Fig. 3 | `Figure3_progression_readout_v6` | `results/algorithm_upgrade_v2/progression_readout/`, `results/algorithm_upgrade_v2/bulk_immune_disease_random_effects.csv` |
| Fig. 4 | `Figure4_spatial_validation_v4` | `results/GSE261545_*`, `results/GSE307817_sample_metrics.csv` |
| Fig. 5 | `Figure5_singlecell_direction_v4` | `results/GSE131882_*`, `results/GSE209781_*`, `results/GSE195460_*` |
| Fig. 6 | `Figure6_exploratory_triangulation` | `results/D9_exploratory_MR_results.csv`, `results/TCM_three_database_target_consensus.csv` |
| Fig. 7 | `Figure7_evidence_ladder_v5_3` | `results/algorithm_upgrade_v2/D9_MR_instrument_level.csv`, `results/algorithm_upgrade_v2/virtual_perturbation_*`, `results/integrated_evidence_ladder/` |
| Fig. 8 | `Figure8_docking_prioritization_v5_3` | `results/docking/validation/`, `results/docking/seed_replicates/`, `results/docking/formula_screen/` |

## Availability boundaries

- GSE30529 is tubulointerstitial and not a glomerular replication cohort.
- The progression readout is cross-sectional and progression-associated, not a validated clinical prediction model or calibrated incident-outcome risk tool.
- Deconvolution is marker-constrained NNLS, not histological quantification.
- MR uses the Sun et al. 2018 OpenGWAS pQTL source and approximate physical-distance pruning.
- Formula-target presence does not establish activation, exposure, efficacy or safety.
- Docking uses a single DFG-out, type II inhibitor-bound 2OH4 conformation. ATP-site occupancy cannot establish KDR activation, binding, selectivity, cellular exposure or efficacy.
- No wet-lab experiment has been executed; the protocol is a future validation plan.
- KDR and SEMA6A are assigned to different evidence tracks; no single global target ranking is claimed.
- Causal, directional, communication-perturbation and compound-efficacy conclusions remain null or unresolved.
- In-text citations use BMC/Vancouver numeric square brackets with NLM journal abbreviations and the BioMed Central CSL style.
- Additional Tables S1-S9 and Supplementary Figs. S1-S3 follow first-citation order.
- External model bootstrap CIs are deterministic, and calibration metrics include 2,000-resample bootstrap intervals.

## Licensing

No license has been selected yet for this repository. Public visibility allows inspection and peer review; reuse terms are reserved pending the authors' decision. Public source datasets remain governed by their original repository terms.
