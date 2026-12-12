# DKD endothelial-podocyte progression analysis

This repository contains the reproducible analysis materials for:

> Cross-cohort progression-associated VEGFA attenuation, immune remodeling and evidence-ladder prioritization of a VEGFA–KDR axis in diabetic kidney disease

Repository URL: https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression

Archived manuscript release: https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.12

## Study scope

The project integrates:

- four bulk kidney cohorts, including the independent tubulointerstitial GSE30529 cohort;
- glomerular spatial transcriptomic resources;
- single-cell and single-nucleus directional analysis;
- single-cell-reference deconvolution;
- cross-cohort validation of a progression-associated composite score;
- exploratory plasma-protein Mendelian randomization;
- instrument-level MR robustness auditing;
- communication-level virtual perturbation;
- AutoDock Vina docking of formula components to KDR;
- exploratory TCMSP/HERB/ETCM formula-target annotation;
- a pre-specified, not-yet-executed wet-lab validation protocol.
- a hierarchical priority rule that assigns targets and compounds to evidence tracks without cross-gate weighting.
- a `paper word` formatted manuscript, Supplementary Materials Word file, cover letter and drawio graphical-abstract package.

The main claim concerns disease progression and immune remodeling at the glomerular endothelial-podocyte interface. Genetic, communication-perturbation and docking results are prioritization layers, not causal or efficacy evidence.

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
- The combined progression-associated score reaches external AUCs of 0.94, 0.78 and 0.86, but VEGFA-KDR remains its stable coefficient. It is not a time-to-event prognostic model.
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
| Fig. 3 | `Figure3_immune_progression_risk` | `results/bulk_immune_risk_summary.json`, `results/bulk_immune_disease_random_effects.csv` |
| Fig. 4 | `Figure4_spatial_validation_v4` | `results/GSE261545_*`, `results/GSE307817_sample_metrics.csv` |
| Fig. 5 | `Figure5_singlecell_direction_v4` | `results/GSE131882_*`, `results/GSE209781_*`, `results/GSE195460_*` |
| Fig. 6 | `Figure6_exploratory_triangulation` | `results/D9_exploratory_MR_results.csv`, `results/TCM_three_database_target_consensus.csv` |
| Fig. 7 | `Figure7_evidence_ladder_v5_3` | `results/algorithm_upgrade_v2/D9_MR_instrument_level.csv`, `results/algorithm_upgrade_v2/virtual_perturbation_*`, `results/integrated_evidence_ladder/` |
| Fig. 8 | `Figure8_docking_prioritization_v5_3` | `results/docking/validation/`, `results/docking/seed_replicates/`, `results/docking/formula_screen/` |

## Availability boundaries

- GSE30529 is tubulointerstitial and not a glomerular replication cohort.
- The progression score is cross-sectional and progression-associated, not a validated clinical prediction model.
- Deconvolution is marker-constrained NNLS, not histological quantification.
- MR uses the Sun et al. 2018 OpenGWAS pQTL source and approximate physical-distance pruning.
- Formula-target presence does not establish activation, exposure, efficacy or safety.
- Docking uses a single DFG-out, type II inhibitor-bound 2OH4 conformation. ATP-site occupancy cannot establish KDR activation, binding, selectivity, cellular exposure or efficacy.
- No wet-lab experiment has been executed; the protocol is a future validation plan.
- KDR and SEMA6A are assigned to different evidence tracks; no single global target ranking is claimed.

## Licensing

No license has been selected yet for this repository. Public visibility allows inspection and peer review; reuse terms are reserved pending the authors' decision. Public source datasets remain governed by their original repository terms.
