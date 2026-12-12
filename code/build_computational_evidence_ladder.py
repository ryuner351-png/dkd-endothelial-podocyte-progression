from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
V2 = RESULTS / "algorithm_upgrade_v2"
DOCKING = RESULTS / "docking"
OUT = V2 / "integrated_evidence_ladder"


def exact_permutation_difference(
    control: np.ndarray,
    disease: np.ndarray,
) -> float:
    pooled = np.concatenate([control, disease])
    observed = abs(float(np.mean(disease) - np.mean(control)))
    null = []
    for control_indices in itertools.combinations(
        range(len(pooled)),
        len(control),
    ):
        control_set = set(control_indices)
        permuted_control = np.asarray(
            [value for index, value in enumerate(pooled) if index in control_set]
        )
        permuted_disease = np.asarray(
            [value for index, value in enumerate(pooled) if index not in control_set]
        )
        null.append(
            abs(float(np.mean(permuted_disease) - np.mean(permuted_control)))
        )
    return float(np.mean(np.asarray(null) >= observed - 1e-12))


def row(
    layer: str,
    hypothesis: str,
    method_or_dataset: str,
    estimate: float | str,
    uncertainty: str,
    n: str,
    evidence_status: str,
    claim_ceiling: str,
    source_file: str,
) -> dict[str, object]:
    return {
        "layer": layer,
        "hypothesis": hypothesis,
        "method_or_dataset": method_or_dataset,
        "estimate": estimate,
        "uncertainty": uncertainty,
        "n": n,
        "evidence_status": evidence_status,
        "claim_ceiling": claim_ceiling,
        "source_file": source_file,
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []

    mr = pd.read_csv(V2 / "D9_exploratory_MR_results.csv")
    mr_audit = pd.read_csv(V2 / "D9_MR_robustness_audit.csv")
    selected_mr = [
        ("KDR", "eGFR"),
        ("SEMA6A", "eGFR_diabetes"),
    ]
    for exposure, outcome in selected_mr:
        estimate_row = mr[
            (mr["exposure"] == exposure) & (mr["outcome"] == outcome)
        ].iloc[0]
        audit_row = mr_audit[
            (mr_audit["exposure"] == exposure)
            & (mr_audit["outcome"] == outcome)
        ].iloc[0]
        rows.append(
            row(
                "genetic_anchor",
                f"{exposure} -> {outcome}",
                "Two-sample pQTL Mendelian randomization",
                float(estimate_row["ivw_beta"]),
                (
                    f"95% CI {estimate_row['ivw_ci_low']:.3g} to "
                    f"{estimate_row['ivw_ci_high']:.3g}; BH q="
                    f"{estimate_row['bh_q']:.3g}; I2="
                    f"{estimate_row['ivw_i2']:.3g}"
                ),
                f"{int(estimate_row['n_instruments'])} instruments "
                f"({int(audit_row['n_cis'])} cis, {int(audit_row['n_trans'])} trans)",
                str(audit_row["robustness_classification"]),
                (
                    "Exploratory genetic prioritization only; not confirmatory "
                    "causal evidence and not a substitute for colocalization."
                ),
                "results/algorithm_upgrade_v2/D9_MR_robustness_audit.csv",
            )
        )

    bulk = pd.read_csv(V2 / "bulk_random_effects_meta.csv")
    bulk_row = bulk[bulk["pair"] == "VEGFA_KDR"].iloc[0]
    rows.append(
        row(
            "bulk_transcriptomic_coupling",
            "VEGFA-KDR coupling is lower in diabetic kidney disease",
            "Random-effects meta-analysis across GSE30528, GSE96804 and GSE142025",
            float(bulk_row["pooled_effect"]),
            (
                f"95% CI {bulk_row['ci_low']:.3g} to {bulk_row['ci_high']:.3g}; "
                f"I2={bulk_row['i2']:.3g}"
            ),
            "3 independent bulk cohorts",
            "consistent direction with high cross-cohort heterogeneity",
            "Cross-sectional association only; the pooled score is not a measured flux.",
            "results/algorithm_upgrade_v2/bulk_random_effects_meta.csv",
        )
    )

    internal_direction = pd.read_csv(
        V2 / "GSE131882_Harmony_Leiden_marker_only_direction_indices.csv"
    )
    control = internal_direction.loc[
        internal_direction["group"] == "Control",
        "VEGFA_KDR_direction_index",
    ].to_numpy(float)
    disease = internal_direction.loc[
        internal_direction["group"] == "DKD",
        "VEGFA_KDR_direction_index",
    ].to_numpy(float)
    internal_difference = float(np.mean(disease) - np.mean(control))
    internal_exact_p = exact_permutation_difference(control, disease)
    rows.append(
        row(
            "single_cell_direction_discovery",
            "Podocyte-to-endothelial VEGFA-KDR direction increases in disease",
            "GSE131882 donor-level direction index",
            internal_difference,
            f"Exact donor-label permutation p={internal_exact_p:.3g}",
            "3 control and 3 diabetes donors",
            "no convincing internal difference",
            "Hypothesis-generating directionality only.",
            (
                "results/algorithm_upgrade_v2/"
                "GSE131882_Harmony_Leiden_with_podocyte_rescue_direction_indices.csv"
            ),
        )
    )

    external_direction = pd.read_csv(RESULTS / "GSE209781_direction_indices.csv")
    control = external_direction.loc[
        external_direction["group"] == "Control",
        "VEGFA_KDR_direction_index",
    ].dropna().to_numpy(float)
    disease = external_direction.loc[
        external_direction["group"] == "DKD",
        "VEGFA_KDR_direction_index",
    ].dropna().to_numpy(float)
    external_difference = float(np.mean(disease) - np.mean(control))
    external_exact_p = exact_permutation_difference(control, disease)
    rows.append(
        row(
            "single_cell_direction_replication",
            "Podocyte-to-endothelial VEGFA-KDR direction increases in disease",
            "GSE209781 donor-level direction index",
            external_difference,
            (
                "Descriptive donor values only; exact donor-label "
                f"permutation p={external_exact_p:.3g}"
            ),
            "2 evaluable control and 3 DKD donors",
            "directionally consistent but not significant under the exact test",
            "External hypothesis support only; no confirmatory effect-size claim.",
            "results/GSE209781_direction_group_summary.csv",
        )
    )

    perturbation = pd.read_csv(
        V2 / "virtual_perturbation_communication_group_tests.csv"
    )
    perturbation_row = perturbation[perturbation["pair"] == "VEGFA>KDR"].iloc[0]
    rows.append(
        row(
            "communication_perturbation",
            "Restoring control-level VEGFA and KDR expression changes communication",
            "GSE131882 mass-action communication perturbation",
            float(perturbation_row["difference_disease_minus_control"]),
            (
                f"Bootstrap 95% CI {perturbation_row['bootstrap_ci_low']:.3g} to "
                f"{perturbation_row['bootstrap_ci_high']:.3g}; exact permutation "
                f"p={perturbation_row['exact_permutation_p']:.3g}"
            ),
            "3 control and 3 disease donors",
            "pilot only; no statistically resolved disease difference",
            (
                "Counterfactual communication proxy; not a GRN knockout, "
                "overexpression experiment or measured signalling response."
            ),
            "results/algorithm_upgrade_v2/virtual_perturbation_communication_group_tests.csv",
        )
    )

    coupling = pd.read_csv(V2 / "virtual_perturbation_module_coupling.csv")
    coupling_row = coupling[coupling["pair"] == "VEGFA>KDR"].iloc[0]
    rows.append(
        row(
            "module_coupling",
            "VEGFA-KDR communication tracks endothelial identity",
            "Donor-level communication-to-module correlation",
            float(coupling_row["pearson_r"]),
            (
                f"Pearson permutation p="
                f"{coupling_row['pearson_permutation_p']:.3g}; Spearman rho="
                f"{coupling_row['spearman_rho']:.3g}, permutation p="
                f"{coupling_row['spearman_permutation_p']:.3g}"
            ),
            "6 donors",
            "exploratory and not significant",
            "Association-level inference only; n=6 cannot support a mechanistic claim.",
            "results/algorithm_upgrade_v2/virtual_perturbation_module_coupling.csv",
        )
    )

    redocking = json.loads(
        (DOCKING / "validation" / "KDR_redocking_validation.json").read_text(
            encoding="utf-8"
        )
    )
    rows.append(
        row(
            "structure_validation",
            "The docking protocol recovers the 2OH4 crystal ligand pose",
            "Vina redocking of GIG into VEGFR2/KDR",
            float(redocking["heavy_atom_symmetry_corrected_rmsd_angstrom"]),
            "Acceptance threshold <2.0 A",
            "1 crystal ligand",
            "passed",
            "Protocol validation only; it does not validate candidate activity.",
            "results/docking/validation/KDR_redocking_validation.json",
        )
    )

    seed_summary = pd.read_csv(
        DOCKING / "seed_replicates" / "KDR_seed_replicate_summary.csv"
    )
    for compound in ["luteolin", "quercetin", "baicalein"]:
        candidate = seed_summary[seed_summary["name"] == compound].iloc[0]
        rows.append(
            row(
                "candidate_prioritization",
                f"{compound} may occupy the KDR ATP-site region",
                "Three-seed AutoDock Vina docking",
                float(candidate["mean"]),
                (
                    f"SD {candidate['std']:.3g}; range "
                    f"{candidate['range']:.3g} kcal/mol"
                ),
                "3 seeds; 2OH4 receptor",
                "stable docking score across seeds",
                (
                    "Structural prioritization only; docking cannot establish "
                    "binding, agonism, antagonism, selectivity, exposure or efficacy."
                ),
                "results/docking/seed_replicates/KDR_seed_replicate_summary.csv",
            )
        )

    risk = json.loads(
        (V2 / "bulk_immune_risk_summary.json").read_text(encoding="utf-8")
    )
    for immune_row in risk["immune_random_effects"]:
        if immune_row["fraction"] not in {"fraction_B_Plasma", "fraction_Myeloid"}:
            continue
        rows.append(
            row(
                "cross_cohort_risk_and_immune_context",
                f"{immune_row['fraction']} is associated with progression state",
                "Four-cohort deconvolution random-effects meta-analysis",
                float(immune_row["pooled_effect"]),
                (
                    f"95% CI {immune_row['ci_low']:.3g} to "
                    f"{immune_row['ci_high']:.3g}; I2={immune_row['i2']:.3g}"
                ),
                "4 cohorts",
                "consistent cross-cohort association",
                (
                    "Marker-constrained cell-fraction association; it does not "
                    "establish immune causation or a therapeutic target."
                ),
                "results/algorithm_upgrade_v2/bulk_immune_risk_summary.json",
            )
        )

    rows.append(
        row(
            "wet_lab_validation",
            "KDR perturbation and candidate compounds alter the VEGFA-KDR axis",
            "Planned CRISPRi/RNAi, co-culture, CETSA/SPR and barrier assays",
            "not executed",
            "not applicable",
            "planned",
            "protocol_only",
            (
                "No wet-lab claim is permitted until experiments are performed, "
                "blinded where applicable, and independently replicated."
            ),
            "outputs/DKD_wet_lab_validation_protocol_v1.md",
        )
    )

    ladder = pd.DataFrame(rows)
    ladder.to_csv(OUT / "computational_evidence_ladder.csv", index=False, encoding="utf-8-sig")
    (OUT / "computational_evidence_ladder.json").write_text(
        json.dumps(rows, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )

    lines = [
        "# Computational evidence ladder",
        "",
        (
            "This ladder separates genetic prioritization, observational "
            "coupling, computational perturbation, structure-based screening "
            "and untested wet-lab hypotheses. A lower layer cannot be promoted "
            "to a higher causal claim without new data."
        ),
        "",
        "| Layer | Hypothesis | Estimate | Status | Claim ceiling |",
        "|---|---|---:|---|---|",
    ]
    for item in rows:
        lines.append(
            f"| {item['layer']} | {item['hypothesis']} | "
            f"{item['estimate']} | {item['evidence_status']} | "
            f"{item['claim_ceiling']} |"
        )
    (OUT / "computational_evidence_ladder.md").write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "rows": len(ladder),
                "output": str(OUT / "computational_evidence_ladder.csv"),
            }
        )
    )


if __name__ == "__main__":
    main()
