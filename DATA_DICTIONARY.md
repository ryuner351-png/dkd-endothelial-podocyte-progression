# Data dictionary

## Deconvolution outputs

`results/bulk_deconvolution_fractions.csv`

- `dataset`: GEO or analysis cohort identifier.
- `sample`: sample identifier.
- `group`: control or disease/stage annotation.
- `fraction_*`: estimated cell-compartment weights from marker-constrained NNLS.

`results/bulk_progression_risk_features.csv`

- `VEGFA_KDR`: mean VEGFA and KDR expression.
- `EDN1_EDNRA`: mean EDN1 and EDNRA expression.
- `fraction_*`: deconvolution weights.
- `marker_*`: cohort-standardized marker-score sensitivity features.
- `z_*`: within-cohort standardized model inputs.
- `risk_score`: combined cross-sectional progression-associated score.

`results/bulk_progression_risk_performance.csv`

- `model`: vascular-only, immune-only, combined deconvolution, or marker-score model.
- `dataset`: training or external cohort.
- `validation`: leave-one-out or external.
- `auc`, `ci_low`, `ci_high`: discrimination and bootstrap interval.
- `stage_spearman`, `stage_p`: GSE142025 stage association for the combined model.

`results/bulk_immune_disease_random_effects.csv`

- `fraction`: immune deconvolution or marker-score signal.
- `pooled_effect`, `ci_low`, `ci_high`: DerSimonian-Laird random-effects Hedges g.
- `tau2`, `i2`: between-cohort heterogeneity.

## Direction outputs

`results/GSE131882_Harmony_Leiden_marker_only_direction_indices.csv`

- donor-level sender-to-receiver direction indices for candidate ligand-receptor pairs.

`results/GSE261545_distance_aware_NNLS_direction.csv`

- glomerular spatial pair scores, direction preference, permutation P values and FDR.

## MR outputs

`results/D9_exploratory_MR_results.csv`

- `exposure`: plasma protein.
- `outcome`: CKD, eGFR or diabetic eGFR.
- `n_instruments`: number of pQTL instruments.
- `ivw_beta`, `ivw_ci_low`, `ivw_ci_high`, `ivw_p`: inverse-variance-weighted estimate.
- `ivw_i2`: heterogeneity.
- weighted-median and MR-Egger fields are included when estimable.

## Formula outputs

`results/TCM_three_database_target_consensus.csv`

- `*_supported`: target present in TCMSP, HERB or ETCM.
- `*_edges`: ingredient-target edges in each database.
- `database_support_count`: number of supporting databases.
- `consensus_tier`: three-database, two-database, single-database or not detected.
