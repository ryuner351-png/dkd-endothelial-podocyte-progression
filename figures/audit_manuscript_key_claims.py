from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
UPGRADE = RESULTS / "algorithm_upgrade_v2"
OUTPUT = UPGRADE / "manuscript_key_claim_audit.json"


def close(actual: float, expected: float, tolerance: float = 5e-4) -> bool:
    return math.isfinite(float(actual)) and abs(float(actual) - expected) <= tolerance


def main() -> None:
    checks: list[dict[str, object]] = []

    immune_summary = json.loads(
        (UPGRADE / "bulk_immune_risk_summary.json").read_text(encoding="utf-8")
    )
    qc = immune_summary["dataset_qc"]
    for dataset, expected_total, expected_control, expected_disease in [
        ("GSE30528", 22, 13, 9),
        ("GSE96804", 61, 20, 41),
        ("GSE30529", 22, 12, 10),
    ]:
        counts = qc[dataset]["group_counts"]
        checks.extend(
            [
                {
                    "claim": f"{dataset} total n",
                    "actual": qc[dataset]["samples_total"],
                    "expected": expected_total,
                    "status": "PASS"
                    if qc[dataset]["samples_total"] == expected_total
                    else "FAIL",
                },
                {
                    "claim": f"{dataset} control n",
                    "actual": counts.get("Control"),
                    "expected": expected_control,
                    "status": "PASS"
                    if counts.get("Control") == expected_control
                    else "FAIL",
                },
                {
                    "claim": f"{dataset} disease n",
                    "actual": counts.get("Disease"),
                    "expected": expected_disease,
                    "status": "PASS"
                    if counts.get("Disease") == expected_disease
                    else "FAIL",
                },
            ]
        )

    gse142_counts = qc["GSE142025"]["group_counts"]
    for group, expected in [("Control", 9), ("Early", 6), ("Advanced", 21)]:
        checks.append(
            {
                "claim": f"GSE142025 {group} n",
                "actual": gse142_counts.get(group),
                "expected": expected,
                "status": "PASS" if gse142_counts.get(group) == expected else "FAIL",
            }
        )

    bulk = pd.read_csv(UPGRADE / "bulk_random_effects_meta.csv").set_index("pair")
    bulk_expected = {
        "VEGFA_KDR": (-1.978775, -3.001371, -0.956179),
        "EDN1_EDNRA": (1.208309, 0.785504, 1.631115),
    }
    for pair, (effect, low, high) in bulk_expected.items():
        row = bulk.loc[pair]
        checks.append(
            {
                "claim": f"{pair} pooled effect and CI",
                "actual": [
                    row["pooled_effect"],
                    row["ci_low"],
                    row["ci_high"],
                ],
                "expected": [effect, low, high],
                "status": "PASS"
                if all(
                    close(a, e)
                    for a, e in zip(
                        [row["pooled_effect"], row["ci_low"], row["ci_high"]],
                        [effect, low, high],
                    )
                )
                else "FAIL",
            }
        )

    bulk_sensitivity = pd.read_csv(
        UPGRADE / "bulk_glomerular_sensitivity_meta.csv"
    ).set_index("pair")
    sensitivity_expected = {
        "VEGFA_KDR": (-1.625559, -2.685042, -0.566077),
        "EDN1_EDNRA": (1.187145, 0.698732, 1.675558),
    }
    for pair, (effect, low, high) in sensitivity_expected.items():
        row = bulk_sensitivity.loc[pair]
        checks.append(
            {
                "claim": f"{pair} analytic-variance two-cohort sensitivity",
                "actual": [row["pooled_effect"], row["ci_low"], row["ci_high"]],
                "expected": [effect, low, high],
                "status": "PASS"
                if all(
                    close(a, e)
                    for a, e in zip(
                        [row["pooled_effect"], row["ci_low"], row["ci_high"]],
                        [effect, low, high],
                    )
                )
                else "FAIL",
            }
        )

    bulk_all_noncontrol = pd.read_csv(
        UPGRADE / "bulk_random_effects_meta_all_noncontrol_sensitivity.csv"
    ).set_index("pair")
    all_noncontrol_expected = {
        "VEGFA_KDR": (-1.765025, -2.524079, -1.005971, 0.596401),
        "EDN1_EDNRA": (1.015138, 0.581000, 1.449277, 0.079394),
    }
    for pair, (effect, low, high, i2) in all_noncontrol_expected.items():
        row = bulk_all_noncontrol.loc[pair]
        actual = [row["pooled_effect"], row["ci_low"], row["ci_high"], row["i2"]]
        checks.append(
            {
                "claim": f"{pair} all-non-control three-cohort sensitivity",
                "actual": actual,
                "expected": [effect, low, high, i2],
                "status": "PASS"
                if all(close(a, e) for a, e in zip(actual, [effect, low, high, i2]))
                else "FAIL",
            }
        )

    immune = pd.read_csv(
        UPGRADE / "bulk_immune_disease_random_effects.csv"
    ).set_index("fraction")
    immune_expected = {
        "fraction_B_Plasma": (1.145425, 0.766055, 1.524795),
        "fraction_Myeloid": (0.558025, 0.197751, 0.918298),
        "fraction_T_NK": (0.123883, -0.312854, 0.560619),
    }
    for fraction, values in immune_expected.items():
        row = immune.loc[fraction]
        actual = [row["pooled_effect"], row["ci_low"], row["ci_high"]]
        checks.append(
            {
                "claim": f"{fraction} pooled effect and CI",
                "actual": actual,
                "expected": list(values),
                "status": "PASS"
                if all(close(a, e) for a, e in zip(actual, values))
                else "FAIL",
            }
        )

    readout_summary = json.loads(
        (
            UPGRADE
            / "progression_readout"
            / "progression_readout_summary.json"
        ).read_text(encoding="utf-8")
    )
    combined = pd.DataFrame(
        readout_summary["models"]["five_feature"]["external_transport"]
    ).set_index("dataset")
    auc_expected = {
        "GSE30528": 0.940171,
        "GSE30529": 0.825000,
        "GSE96804": 0.863415,
    }
    for dataset, expected in auc_expected.items():
        actual = combined.loc[dataset, "auc"]
        checks.append(
            {
                "claim": f"{dataset} progression-readout rank AUC",
                "actual": actual,
                "expected": expected,
                "status": "PASS" if close(actual, expected) else "FAIL",
            }
        )

    five_feature = readout_summary["models"]["five_feature"]
    checks.extend(
        [
            {
                "claim": "progression readout leave-one-out AUC",
                "actual": five_feature["training_loo_auc"],
                "expected": 0.971193,
                "status": "PASS"
                if close(five_feature["training_loo_auc"], 0.971193)
                else "FAIL",
            },
            {
                "claim": "progression readout calibration slope and intercept",
                "actual": [
                    five_feature["calibration_slope"],
                    five_feature["calibration_intercept"],
                ],
                "expected": [1.032771, 0.045302],
                "status": "PASS"
                if close(five_feature["calibration_slope"], 1.032771)
                and close(five_feature["calibration_intercept"], 0.045302)
                else "FAIL",
            },
            {
                "claim": "progression readout Brier and expected calibration error",
                "actual": [
                    five_feature["brier_score"],
                    five_feature["expected_calibration_error"],
                ],
                "expected": [0.064152, 0.037894],
                "status": "PASS"
                if close(five_feature["brier_score"], 0.064152)
                and close(
                    five_feature["expected_calibration_error"],
                    0.037894,
                )
                else "FAIL",
            },
            {
                "claim": "progression readout ordinal Spearman and trend P",
                "actual": [
                    five_feature["ordinal_validation"]["spearman_rho"],
                    five_feature["ordinal_validation"]["permutation_p"],
                ],
                "expected": [0.821783, "<0.001"],
                "status": "PASS"
                if close(
                    five_feature["ordinal_validation"]["spearman_rho"],
                    0.821783,
                )
                and five_feature["ordinal_validation"]["permutation_p"] < 0.001
                else "FAIL",
            },
            {
                "claim": "progression readout decision-curve threshold range",
                "actual": [
                    five_feature["decision_curve_advantage_threshold_min"],
                    five_feature["decision_curve_advantage_threshold_max"],
                ],
                "expected": [0.05, 0.80],
                "status": "PASS"
                if close(
                    five_feature["decision_curve_advantage_threshold_min"],
                    0.05,
                )
                and close(
                    five_feature["decision_curve_advantage_threshold_max"],
                    0.80,
                )
                else "FAIL",
            },
        ]
    )

    b_association = pd.DataFrame(
        readout_summary["B_plasma_association"]
    )
    b_no_component = b_association[
        b_association["model"].eq("leave_B_plasma_out")
    ].set_index("dataset")
    for dataset, expected in {
        "GSE142025": 0.791814,
        "GSE30528": 0.465405,
        "GSE30529": 0.061547,
        "GSE96804": 0.612110,
    }.items():
        actual = b_no_component.loc[dataset, "spearman_rho"]
        checks.append(
            {
                "claim": f"{dataset} leave-B/plasma-out association",
                "actual": actual,
                "expected": expected,
                "status": "PASS" if close(actual, expected) else "FAIL",
            }
        )

    partial_b = b_association[
        b_association["model"].eq("leave_B_plasma_out")
    ].set_index("dataset")
    for dataset, expected in {
        "GSE142025": 0.489489,
        "GSE30528": 0.102519,
        "GSE30529": -0.256707,
        "GSE96804": 0.509073,
    }.items():
        actual = partial_b.loc[dataset, "partial_rho_adjusted_for_stage"]
        checks.append(
            {
                "claim": f"{dataset} stage-adjusted B/plasma association",
                "actual": actual,
                "expected": expected,
                "status": "PASS" if close(actual, expected) else "FAIL",
            }
        )

    auc_difference = pd.DataFrame(
        readout_summary["comparison_auc_differences"]
    )
    gse30529_immune_combined = auc_difference[
        (auc_difference["dataset"] == "GSE30529")
        & (auc_difference["left_model"] == "immune_deconvolution")
        & (auc_difference["right_model"] == "combined_deconvolution")
    ].iloc[0]
    checks.append(
        {
            "claim": "GSE30529 immune-versus-combined AUC difference is unresolved",
            "actual": {
                "difference": gse30529_immune_combined["auc_difference"],
                "ci_low": gse30529_immune_combined["ci_low"],
                "ci_high": gse30529_immune_combined["ci_high"],
                "p": gse30529_immune_combined["bootstrap_p"],
            },
            "expected": (
                "positive point estimate, CI crossing zero and P > 0.05"
            ),
            "status": "PASS"
            if gse30529_immune_combined["auc_difference"] > 0
            and gse30529_immune_combined["ci_low"] < 0
            and gse30529_immune_combined["ci_high"] > 0
            and gse30529_immune_combined["bootstrap_p"] > 0.05
            else "FAIL",
        }
    )

    gse30529_vascular_combined = auc_difference[
        (auc_difference["dataset"] == "GSE30529")
        & (auc_difference["left_model"] == "vascular")
        & (auc_difference["right_model"] == "combined_deconvolution")
    ].iloc[0]
    checks.append(
        {
            "claim": "GSE30529 combined model exceeds vascular-only",
            "actual": gse30529_vascular_combined["auc_difference"],
            "expected": -0.208333,
            "status": "PASS"
            if close(
                gse30529_vascular_combined["auc_difference"],
                -0.208333,
            )
            and gse30529_vascular_combined["ci_high"] < 0
            else "FAIL",
        }
    )

    coefficient = immune_summary["risk_coefficient_bootstrap"]["VEGFA_KDR"]
    checks.append(
        {
            "claim": "VEGFA-KDR bootstrap coefficient",
            "actual": coefficient,
            "expected": {
                "median": -1.356956,
                "ci_low": -1.687568,
                "ci_high": -0.890468,
            },
            "status": "PASS"
            if close(coefficient["bootstrap_median"], -1.356956)
            and close(coefficient["bootstrap_ci_low"], -1.687568)
            and close(coefficient["bootstrap_ci_high"], -0.890468)
            else "FAIL",
        }
    )

    mr = pd.read_csv(UPGRADE / "D9_exploratory_MR_results.csv")
    mr_checks = [
        ("KDR", "eGFR", 0.348892, 0.584666),
        ("SEMA6A", "eGFR_diabetes", 0.003245, 0.048670),
        ("FGF1", "eGFR_diabetes", 0.007661, 0.057456),
        ("SEMA6A", "CKD", 0.020660, 0.103299),
    ]
    for exposure, outcome, p_expected, q_expected in mr_checks:
        row = mr[(mr["exposure"] == exposure) & (mr["outcome"] == outcome)].iloc[0]
        checks.append(
            {
                "claim": f"{exposure}-{outcome} P and BH q",
                "actual": [row["ivw_p"], row["bh_q"]],
                "expected": [p_expected, q_expected],
                "status": "PASS"
                if close(row["ivw_p"], p_expected) and close(row["bh_q"], q_expected)
                else "FAIL",
            }
        )

    mr_instruments = pd.read_csv(UPGRADE / "D9_MR_instrument_level.csv")
    kdr_egfr = mr_instruments[
        (mr_instruments["exposure"] == "KDR")
        & (mr_instruments["outcome"] == "eGFR")
    ]
    checks.append(
        {
            "claim": "KDR-eGFR instrument directions are opposite",
            "actual": kdr_egfr["wald_ratio"].tolist(),
            "expected": "one negative and one positive Wald ratio",
            "status": "PASS"
            if len(kdr_egfr) == 2
            and np.sign(kdr_egfr["wald_ratio"]).nunique() == 2
            else "FAIL",
        }
    )

    sema_abo = mr_instruments[
        (mr_instruments["exposure"] == "SEMA6A")
        & (mr_instruments["outcome"] == "eGFR_diabetes")
        & (mr_instruments["instrument_class"] == "cis")
    ].iloc[0]
    abo_sensitivity = json.loads(
        (UPGRADE / "D9_MR_robustness_summary.json").read_text(encoding="utf-8")
    )["abo_sensitivity"]
    checks.append(
        {
            "claim": "SEMA6A diabetic eGFR cis-only ABO sensitivity",
            "actual": {
                "beta": abo_sensitivity["beta"],
                "p": abo_sensitivity["p"],
                "q": abo_sensitivity["bh_q"],
            },
            "expected": {
                "beta": sema_abo["wald_ratio"],
                "p": 0.033587,
                "q": 0.167933,
            },
            "status": "PASS"
            if close(abo_sensitivity["beta"], sema_abo["wald_ratio"], 1e-8)
            and close(abo_sensitivity["p"], 0.033587, 5e-5)
            and close(abo_sensitivity["bh_q"], 0.167933, 5e-5)
            else "FAIL",
        }
    )

    direction_meta = pd.read_csv(
        UPGRADE / "direction_two_cohort_random_effects_meta.csv"
    )
    marker_meta = direction_meta[
        (direction_meta["variant"] == "Harmony_Leiden_marker_only")
        & (direction_meta["pair"] == "VEGFA_KDR_direction_index")
    ].iloc[0]
    checks.append(
        {
            "claim": "Updated two-cohort single-cell random-effects sensitivity",
            "actual": [
                marker_meta["pooled_difference"],
                marker_meta["ci_low"],
                marker_meta["ci_high"],
                marker_meta["i2"],
            ],
            "expected": [0.088562, -0.127832, 0.304955, 0.756133],
            "status": "PASS"
            if all(
                close(a, e, 1e-4)
                for a, e in zip(
                    [
                        marker_meta["pooled_difference"],
                        marker_meta["ci_low"],
                        marker_meta["ci_high"],
                        marker_meta["i2"],
                    ],
                    [0.088562, -0.127832, 0.304955, 0.756133],
                )
            )
            else "FAIL",
        }
    )

    gse209 = pd.read_csv(RESULTS / "GSE209781_direction_group_summary.csv")
    gse209_vegfa = gse209[
        gse209["direction_metric"] == "VEGFA_KDR_direction_index"
    ].iloc[0]
    checks.append(
        {
            "claim": "GSE209781 evaluable VEGFA-KDR donor difference",
            "actual": gse209_vegfa["difference_dkd_minus_control"],
            "expected": 0.230060,
            "status": "PASS"
            if close(gse209_vegfa["difference_dkd_minus_control"], 0.230060, 1e-5)
            else "FAIL",
        }
    )

    external = pd.read_csv(RESULTS / "external_bulk_validation.csv")
    gse30529 = external[
        (external["dataset"] == "GSE30529")
        & (external["metric"] == "VEGFA>KDR")
    ].iloc[0]
    checks.append(
        {
            "claim": "GSE30529 VEGFA-KDR Hedges g",
            "actual": gse30529["hedges_g"],
            "expected": -0.553134,
            "status": "PASS"
            if close(gse30529["hedges_g"], -0.553134, 1e-5)
            else "FAIL",
        }
    )
    partial = pd.read_csv(RESULTS / "GSE142025_partial_correlations.csv").set_index("pair")
    checks.append(
        {
            "claim": "GSE142025 leave-target-out VEGFA-KDR partial correlation",
            "actual": partial.loc["VEGFA>KDR", "adjusted_stage_corr"],
            "expected": -0.703356,
            "status": "PASS"
            if close(partial.loc["VEGFA>KDR", "adjusted_stage_corr"], -0.703356)
            else "FAIL",
        }
    )
    spatial_direction = pd.read_csv(
        RESULTS / "GSE261545_direction_support_ci.csv"
    ).set_index("pair")
    spatial_row = spatial_direction.loc["VEGFA>KDR"]
    checks.append(
        {
            "claim": "GSE261545 leave-target-out VEGFA-KDR spatial support",
            "actual": [
                spatial_row["direction_preference"],
                spatial_row["direction_preference_bootstrap_ci_low"],
                spatial_row["direction_preference_bootstrap_ci_high"],
            ],
            "expected": [0.217252, 0.048733, 0.437200],
            "status": "PASS"
            if all(
                close(a, e)
                for a, e in zip(
                    [
                        spatial_row["direction_preference"],
                        spatial_row["direction_preference_bootstrap_ci_low"],
                        spatial_row["direction_preference_bootstrap_ci_high"],
                    ],
                    [0.217252, 0.048733, 0.437200],
                )
            )
            else "FAIL",
        }
    )
    ffpe = pd.read_csv(RESULTS / "GSE307817_group_summary.csv").set_index("metric")
    ffpe_row = ffpe.loc["VEGFA_KDR_direction_preference"]
    checks.append(
        {
            "claim": "GSE307817 leave-target-out VEGFA-KDR direction preference",
            "actual": [
                ffpe_row["difference_dkd_minus_reference"],
                ffpe_row["bootstrap_ci_low"],
                ffpe_row["bootstrap_ci_high"],
                ffpe_row["n_exact_combinations"],
                ffpe_row["p_perm_slice"],
                ffpe_row["fdr_slice"],
            ],
            "expected": [0.446770, 0.307499, 0.570899, 495, 0.004040, 0.027273],
            "status": "PASS"
            if all(
                close(a, e)
                for a, e in zip(
                    [
                        ffpe_row["difference_dkd_minus_reference"],
                        ffpe_row["bootstrap_ci_low"],
                        ffpe_row["bootstrap_ci_high"],
                        ffpe_row["n_exact_combinations"],
                        ffpe_row["p_perm_slice"],
                        ffpe_row["fdr_slice"],
                    ],
                    [0.446770, 0.307499, 0.570899, 495, 0.004040, 0.027273],
                )
            )
            else "FAIL",
        }
    )
    sema_diabetes = mr_instruments[
        (mr_instruments["exposure"] == "SEMA6A")
        & (mr_instruments["outcome"] == "eGFR_diabetes")
    ]
    checks.append(
        {
            "claim": "SEMA6A diabetic eGFR instrument directions are concordant",
            "actual": sema_diabetes["wald_ratio"].tolist(),
            "expected": "both negative Wald ratios",
            "status": "PASS"
            if len(sema_diabetes) == 2
            and (sema_diabetes["wald_ratio"] < 0).all()
            else "FAIL",
        }
    )

    communication_tests = pd.read_csv(
        UPGRADE / "virtual_perturbation_communication_group_tests.csv"
    ).set_index("pair")
    communication_row = communication_tests.loc["VEGFA>KDR"]
    checks.append(
        {
            "claim": "VEGFA-KDR communication permutation result",
            "actual": {
                "difference": communication_row["difference_disease_minus_control"],
                "p": communication_row["exact_permutation_p"],
            },
            "expected": {"difference": -0.206095, "p": 0.8},
            "status": "PASS"
            if close(
                communication_row["difference_disease_minus_control"],
                -0.206095,
                tolerance=1e-5,
            )
            and close(communication_row["exact_permutation_p"], 0.8)
            else "FAIL",
        }
    )

    coupling = pd.read_csv(UPGRADE / "virtual_perturbation_module_coupling.csv")
    coupling_row = coupling[coupling["pair"] == "VEGFA>KDR"].iloc[0]
    checks.append(
        {
            "claim": "VEGFA-KDR module coupling permutation result",
            "actual": {
                "pearson_r": coupling_row["pearson_r"],
                "p": coupling_row["pearson_permutation_p"],
            },
            "expected": {"pearson_r": 0.416439, "p": 0.395260},
            "status": "PASS"
            if close(coupling_row["pearson_r"], 0.416439)
            and close(coupling_row["pearson_permutation_p"], 0.395260)
            else "FAIL",
        }
    )

    coupling_definitions = pd.read_csv(
        UPGRADE / "virtual_perturbation_module_definitions.csv"
    )
    coupling_definition = coupling_definitions[
        coupling_definitions["pair"] == "VEGFA>KDR"
    ].iloc[0]
    expected_module_genes = ["PECAM1", "EMCN", "FLT1", "EGFL7"]
    observed_module_genes = coupling_definition["module_genes"].split(";")
    checks.append(
        {
            "claim": "VEGFA-KDR endothelial coupling module is leave-target-out",
            "actual": observed_module_genes,
            "expected": expected_module_genes,
            "status": "PASS"
            if observed_module_genes == expected_module_genes
            and coupling_definition["removed_ligand"] == "VEGFA"
            and coupling_definition["removed_receptor"] == "KDR"
            else "FAIL",
        }
    )


    redocking = json.loads(
        (RESULTS / "docking" / "validation" / "KDR_redocking_validation.json").read_text(
            encoding="utf-8"
        )
    )
    checks.append(
        {
            "claim": "KDR co-crystal redocking RMSD",
            "actual": redocking["heavy_atom_symmetry_corrected_rmsd_angstrom"],
            "expected": 0.859241,
            "status": "PASS"
            if close(
                redocking["heavy_atom_symmetry_corrected_rmsd_angstrom"],
                0.859241,
            )
            and redocking["pass_threshold_2_angstrom"]
            else "FAIL",
        }
    )

    screen_audit = json.loads(
        (
            RESULTS
            / "docking"
            / "formula_screen"
            / "KDR_formula_virtual_screen_audit.json"
        ).read_text(encoding="utf-8")
    )
    checks.append(
        {
            "claim": "KDR formula screen inputs, successes and failures",
            "actual": {
                "rows": screen_audit["rows"],
                "docked": screen_audit["docked"],
                "failed": screen_audit["failed"],
                "duplicate_inchikey_rows": screen_audit["duplicate_inchikey_rows"],
            },
            "expected": {
                "rows": 91,
                "docked": 88,
                "failed": 3,
                "duplicate_inchikey_rows": 0,
            },
            "status": "PASS"
            if screen_audit["rows"] == 91
            and screen_audit["docked"] == 88
            and screen_audit["failed"] == 3
            and screen_audit["duplicate_inchikey_rows"] == 0
            else "FAIL",
        }
    )

    seed_summary = pd.read_csv(
        RESULTS / "docking" / "seed_replicates" / "KDR_seed_replicate_summary.csv"
    ).set_index("name")
    for compound, mean_expected, sd_expected in [
        ("luteolin", -9.603667, 0.010066),
        ("quercetin", -9.517667, 0.002517),
        ("baicalein", -9.347000, 0.007937),
    ]:
        row = seed_summary.loc[compound]
        checks.append(
            {
                "claim": f"{compound} three-seed docking mean and SD",
                "actual": {"mean": row["mean"], "sd": row["std"]},
                "expected": {"mean": mean_expected, "sd": sd_expected},
                "status": "PASS"
                if close(row["mean"], mean_expected)
                and close(row["std"], sd_expected)
                else "FAIL",
            }
        )

    priority_dir = UPGRADE / "priority_decision_rule"
    target_priority = pd.read_csv(priority_dir / "target_priority_rule.csv").set_index(
        "target"
    )
    checks.append(
        {
            "claim": "KDR and SEMA6A occupy separate priority tracks",
            "actual": {
                "KDR": target_priority.loc["KDR", "assigned_track"],
                "SEMA6A": target_priority.loc["SEMA6A", "assigned_track"],
            },
            "expected": {
                "KDR": "formula-structural translational hypothesis",
                "SEMA6A": "parallel genetic lead",
            },
            "status": "PASS"
            if target_priority.loc["KDR", "assigned_track"]
            == "formula-structural translational hypothesis"
            and target_priority.loc["SEMA6A", "assigned_track"]
            == "parallel genetic lead"
            else "FAIL",
        }
    )

    compound_priority = pd.read_csv(
        priority_dir / "compound_priority_rule.csv"
    ).set_index("compound")
    primary = compound_priority[
        compound_priority["assigned_use"].str.startswith("Primary panel")
    ].index.tolist()
    checks.append(
        {
            "claim": "Compound primary panel follows chemical-contrast rule",
            "actual": primary,
            "expected": ["luteolin", "quercetin", "baicalein"],
            "status": "PASS"
            if primary == ["luteolin", "quercetin", "baicalein"]
            else "FAIL",
        }
    )

    single = json.loads(
        (UPGRADE / "GSE131882_HarmonyLeiden_summary.json").read_text(
            encoding="utf-8"
        )
    )
    checks.append(
        {
            "claim": "GSE131882 cells after QC",
            "actual": single["cells_after_qc"],
            "expected": 27651,
            "status": "PASS" if single["cells_after_qc"] == 27651 else "FAIL",
        }
    )

    spatial = json.loads(
        (UPGRADE / "GSE261545_spatial_upgrade_summary.json").read_text(
            encoding="utf-8"
        )
    )
    checks.extend(
        [
            {
                "claim": "GSE261545 glomeruli",
                "actual": spatial["glomeruli"],
                "expected": 82,
                "status": "PASS" if spatial["glomeruli"] == 82 else "FAIL",
            },
            {
                "claim": "GSE261545 spots",
                "actual": spatial["spots"],
                "expected": 345,
                "status": "PASS" if spatial["spots"] == 345 else "FAIL",
            },
        ]
    )

    ffpe_summary_path = RESULTS / "GSE307817_group_summary.csv"
    if ffpe_summary_path.exists():
        ffpe_all = pd.read_csv(ffpe_summary_path)
        ffpe_metric_count = int(ffpe_all["metric"].nunique())
        checks.append(
            {
                "claim": "GSE307817 BH family contains 27 prespecified metrics",
                "actual": ffpe_metric_count,
                "expected": 27,
                "status": "PASS" if ffpe_metric_count == 27 else "FAIL",
            }
        )

    formula = pd.read_csv(
        UPGRADE / "TCM_three_database_target_consensus.csv"
    ).set_index("gene_symbol")
    formula_expected = {"VEGFA": 3, "KDR": 2, "TGFB1": 2}
    for gene, expected in formula_expected.items():
        actual = formula.loc[gene, "database_support_count"]
        checks.append(
            {
                "claim": f"{gene} formula database count",
                "actual": actual,
                "expected": expected,
                "status": "PASS" if actual == expected else "FAIL",
            }
        )

    result = {
        "checks": checks,
        "n_checks": len(checks),
        "n_fail": sum(row["status"] == "FAIL" for row in checks),
    }
    OUTPUT.write_text(
        json.dumps(
            result,
            ensure_ascii=False,
            indent=2,
            default=lambda value: value.item()
            if hasattr(value, "item")
            else value,
        ),
        encoding="utf-8",
    )
    print(json.dumps({"n_checks": len(checks), "n_fail": result["n_fail"]}))


if __name__ == "__main__":
    main()
