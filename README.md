# DKD endothelial-podocyte progression analysis

This repository contains the reproducible analysis materials for:

> Cross-cohort progression-associated VEGFA attenuation and immune remodeling at the endothelial-podocyte interface in diabetic nephropathy

Repository URL: https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression

Archived manuscript release: https://github.com/ryuner351-png/dkd-endothelial-podocyte-progression/releases/tag/v1.0.2

## Study scope

The project integrates:

- four bulk kidney cohorts, including the independent tubulointerstitial GSE30529 cohort;
- glomerular spatial transcriptomic resources;
- single-cell and single-nucleus directional analysis;
- single-cell-reference deconvolution;
- cross-cohort validation of a progression-associated composite score;
- exploratory plasma-protein Mendelian randomization;
- exploratory TCMSP/HERB/ETCM formula-target annotation.

The main claim concerns disease progression and immune remodeling at the glomerular endothelial-podocyte interface. Formula-target mapping is an exploratory annotation layer, not evidence of efficacy or receptor modulation.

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
- B/plasma-cell signal increases across four cohorts (pooled Hedges g = 1.14, 95% CI 0.76 to 1.52, I2 = 0).
- Myeloid signal increases more modestly (g = 0.58, 0.22 to 0.94), while T/NK changes are inconsistent.
- The combined progression-associated score reaches external AUCs of 0.94, 0.79 and 0.86, but VEGFA-KDR remains its stable coefficient. It is not a time-to-event prognostic model.
- MR results are exploratory: 1-3 instruments were available, VEGFA did not show a robust causal effect, and one-instrument estimates are Wald ratios rather than IVW.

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

## Availability boundaries

- GSE30529 is tubulointerstitial and not a glomerular replication cohort.
- The progression score is cross-sectional and progression-associated, not a validated clinical prediction model.
- Deconvolution is marker-constrained NNLS, not histological quantification.
- MR uses the Sun et al. 2018 OpenGWAS pQTL source and approximate physical-distance pruning.
- Formula-target presence does not establish activation, exposure, efficacy or safety.

## Licensing

No license has been selected yet for this repository. Public visibility allows inspection and peer review; reuse terms are reserved pending the authors' decision. Public source datasets remain governed by their original repository terms.
