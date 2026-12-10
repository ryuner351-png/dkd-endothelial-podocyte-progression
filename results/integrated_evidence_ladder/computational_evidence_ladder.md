# Computational evidence ladder

This ladder separates genetic prioritization, observational coupling, computational perturbation, structure-based screening and untested wet-lab hypotheses. A lower layer cannot be promoted to a higher causal claim without new data.

| Layer | Hypothesis | Estimate | Status | Claim ceiling |
|---|---|---:|---|---|
| genetic_anchor | KDR -> eGFR | -0.0020901307589829077 | fragile_exploratory | Exploratory genetic prioritization only; not confirmatory causal evidence and not a substitute for colocalization. |
| genetic_anchor | SEMA6A -> eGFR_diabetes | -0.007627213476409128 | directionally_robust_exploratory | Exploratory genetic prioritization only; not confirmatory causal evidence and not a substitute for colocalization. |
| bulk_transcriptomic_coupling | VEGFA-KDR coupling is lower in diabetic kidney disease | -2.013426393563267 | consistent direction with high cross-cohort heterogeneity | Cross-sectional association only; the pooled score is not a measured flux. |
| single_cell_direction_discovery | Podocyte-to-endothelial VEGFA-KDR direction increases in disease | 4.712324077527086e-05 | no convincing internal difference | Hypothesis-generating directionality only. |
| single_cell_direction_replication | Podocyte-to-endothelial VEGFA-KDR direction increases in disease | 0.4867063890969556 | directionally consistent but not significant under the exact test | External hypothesis support only; no confirmatory effect-size claim. |
| communication_perturbation | Restoring control-level VEGFA and KDR expression changes communication | -0.18049566412527085 | pilot only; no statistically resolved disease difference | Counterfactual communication proxy; not a GRN knockout, overexpression experiment or measured signalling response. |
| module_coupling | VEGFA-KDR communication tracks endothelial identity | 0.6277957660946581 | exploratory and not significant | Association-level inference only; n=6 cannot support a mechanistic claim. |
| structure_validation | The docking protocol recovers the 2OH4 crystal ligand pose | 0.8592409440896077 | passed | Protocol validation only; it does not validate candidate activity. |
| candidate_prioritization | luteolin may occupy the KDR ATP-site region | -9.603666666666667 | stable docking score across seeds | Structural prioritization only; docking cannot establish binding, agonism, antagonism, selectivity, exposure or efficacy. |
| candidate_prioritization | quercetin may occupy the KDR ATP-site region | -9.517666666666667 | stable docking score across seeds | Structural prioritization only; docking cannot establish binding, agonism, antagonism, selectivity, exposure or efficacy. |
| candidate_prioritization | baicalein may occupy the KDR ATP-site region | -9.347 | stable docking score across seeds | Structural prioritization only; docking cannot establish binding, agonism, antagonism, selectivity, exposure or efficacy. |
| cross_cohort_risk_and_immune_context | fraction_B_Plasma is associated with progression state | 1.1441332462928544 | consistent cross-cohort association | Marker-constrained cell-fraction association; it does not establish immune causation or a therapeutic target. |
| cross_cohort_risk_and_immune_context | fraction_Myeloid is associated with progression state | 0.5819907296413847 | consistent cross-cohort association | Marker-constrained cell-fraction association; it does not establish immune causation or a therapeutic target. |
| wet_lab_validation | KDR perturbation and candidate compounds alter the VEGFA-KDR axis | not executed | protocol_only | No wet-lab claim is permitted until experiments are performed, blinded where applicable, and independently replicated. |
