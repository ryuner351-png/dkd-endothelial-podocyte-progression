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
- `risk_score`: probability-scale output from the original five-feature model. The manuscript treats the calibrated output as a cross-sectional progression-associated readout, not an outcome model.

`results/algorithm_upgrade_v2/progression_readout/progression_readout_predictions.csv`

- `model`: five-feature or leave-B/plasma-out readout.
- `base_probability`: base-model probability before Platt calibration.
- `calibrated_probability`: nested leave-one-out Platt-calibrated probability in GSE142025; missing for external cohorts.
- `decision_score`: continuous model score used for external within-cohort rank transport.
- `within_cohort_percentile`: within-cohort percentile of the decision score.
- `fraction_B_Plasma`: marker-constrained B/plasma fraction from NNLS.

`results/algorithm_upgrade_v2/progression_readout/progression_readout_summary.json`

- `models.five_feature`: LOO AUC, calibration metrics, ordinal validation, decision-curve range and external rank AUC.
- `models.leave_B_plasma_out`: sensitivity readout without the B/plasma component.
- `B_plasma_association`: within-cohort Spearman correlations for the full and leave-B/plasma-out readouts.
- `probability_scale`: nested leave-one-out Platt calibration definition.
- `external_probability_policy`: explains why external probabilities are not interpreted as calibrated absolute risk.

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
- `ivw_beta`, `ivw_ci_low`, `ivw_ci_high`, `ivw_p`: primary DerSimonian–Laird additive random-effects inverse-variance-weighted estimate. Single-instrument rows use the Wald ratio.
- `ivw_i2`: heterogeneity.
- `fixed_ivw_*`: fixed-effect sensitivity estimate.
- `multiplicative_re_*`: multiplicative random-effects sensitivity estimate.
- `tau2_dl`: DerSimonian–Laird between-instrument variance.
- weighted-median and MR-Egger fields are not interpreted because the available instrument counts are too small.

`results/D9_MR_instrument_level.csv`

- `instrument_class`: cis or trans annotation using a ±1 Mb GRCh37 window.
- `distance_to_gene_bp`: distance from the instrument to the gene-window midpoint.
- `wald_ratio`, `wald_ratio_se`: instrument-level causal ratio.
- `ivw_weight`: inverse-variance weight.

`results/D9_MR_leave_one_out.csv`

- `omitted_SNP`: instrument removed in each sensitivity fit.
- `loo_ivw_beta`, `loo_ivw_se`, `loo_ivw_p`: leave-one-out IVW result.
- `same_sign_as_full`: directional stability relative to the full model.

`results/D9_MR_robustness_audit.csv`

- `n_cis`, `n_trans`: instrument class counts.
- `all_wald_ratios_same_direction`: concordance of instrument-level estimates.
- `robustness_classification`: exploratory robustness category.

## Virtual perturbation outputs

`results/virtual_perturbation_communication_group_tests.csv`

- `difference_disease_minus_control`: donor-level mean communication difference.
- `bootstrap_ci_low`, `bootstrap_ci_high`: 10,000-resample donor bootstrap interval.
- `exact_permutation_p`: exact donor-label permutation P value.

`results/virtual_perturbation_module_coupling.csv`

- `pearson_r`, `pearson_permutation_p`: donor-level communication-to-module correlation.
- `spearman_rho`, `spearman_permutation_p`: rank correlation sensitivity.

`results/virtual_perturbation_pair_specific_module_scores.csv`

- `pair`, `receiver_module`: the ligand-receptor pair and its leave-target-out receiver module.
- `module_genes`: module genes after removing both ligand and receptor.
- `module_score`: the donor-level standardized mean used in the corresponding coupling plot.

`results/virtual_perturbation_rescue_summary.csv`

- `communication_restoration_proxy`: score after resetting disease inputs to control means.
- `gap_closure_fraction`: descriptive fraction of the observed group gap.
- The term “restoration proxy” does not denote overexpression or measured signalling rescue.

## Docking outputs

`results/docking/formula_screen/KDR_formula_virtual_screen.csv`

- `MOL_ID`, `molecule_name`: TCMSP structure identifiers.
- `affinity_kcal_mol`: best Vina search score.
- `status`: docked, embed failure or docking failure.

`results/docking/seed_replicates/KDR_seed_replicate_summary.csv`

- `mean`, `std`, `min`, `max`: three-seed Vina score distribution.

`results/docking/validation/KDR_redocking_validation.json`

- `heavy_atom_symmetry_corrected_rmsd_angstrom`: co-crystal redocking RMSD.
- `pass_threshold_2_angstrom`: prespecified protocol-recovery gate.

`results/docking/validation/KDR_pose_residue_contacts.csv`

- `minimum_distance_angstrom`: closest ligand-protein heavy-atom distance.
- `n_polar_pairs_le_3_5A`: ligand-protein N/O pairs within 3.5 Å.

## Integrated evidence

`results/integrated_evidence_ladder/computational_evidence_ladder.csv`

- `layer`: genetic, transcriptomic, perturbation, structural or wet-lab layer.
- `estimate`, `uncertainty`, `n`: reported quantity and its design boundary.
- `claim_ceiling`: maximum statement permitted by that layer.

## Priority decision rule

`results/priority_decision_rule/target_priority_rule.csv`

- `disease_progression`, `cell_context`, `genetic_stability`, `formula_structural`: gate states.
- `assigned_track`: translational, genetic or secondary track.
- `claim_ceiling`: maximum inference allowed for each target.

`results/priority_decision_rule/compound_priority_rule.csv`

- `mean_vina_kcal_mol`, `seed_sd_kcal_mol`: three-seed docking summary.
- `molecular_weight`, `TPSA`, `HBD`, `rotatable_bonds`: tractability descriptors.
- `cys917_polar_contact`: recurrent polar contact flag.
- `assigned_use`: primary assay panel, reserve analogue or structural comparator.

## Formula outputs

`results/TCM_three_database_target_consensus.csv`

- `*_supported`: target present in TCMSP, HERB or ETCM.
- `*_edges`: ingredient-target edges in each database.
- `database_support_count`: number of supporting databases.
- `consensus_tier`: three-database, two-database, single-database or not detected.
