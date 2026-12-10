from __future__ import annotations

import json
import math
from pathlib import Path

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
        "VEGFA_KDR": (-2.013426, -3.148841, -0.878012),
        "EDN1_EDNRA": (1.142415, 0.828920, 1.455910),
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

    immune = pd.read_csv(
        UPGRADE / "bulk_immune_disease_random_effects.csv"
    ).set_index("fraction")
    immune_expected = {
        "fraction_B_Plasma": (1.144133, 0.764980, 1.523287),
        "fraction_Myeloid": (0.581991, 0.221088, 0.942894),
        "fraction_T_NK": (0.144443, -0.287900, 0.576787),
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

    performance = pd.read_csv(
        UPGRADE / "bulk_progression_risk_performance.csv"
    )
    combined = performance[
        performance["model"].eq("combined_deconvolution")
    ].set_index("dataset")
    auc_expected = {
        "GSE30528": 0.944444,
        "GSE30529": 0.787500,
        "GSE96804": 0.864634,
    }
    for dataset, expected in auc_expected.items():
        actual = combined.loc[dataset, "auc"]
        checks.append(
            {
                "claim": f"{dataset} combined-score AUC",
                "actual": actual,
                "expected": expected,
                "status": "PASS" if close(actual, expected) else "FAIL",
            }
        )

    coefficient = immune_summary["risk_coefficient_bootstrap"]["VEGFA_KDR"]
    checks.append(
        {
            "claim": "VEGFA-KDR bootstrap coefficient",
            "actual": coefficient,
            "expected": {
                "median": -1.352437,
                "ci_low": -1.677311,
                "ci_high": -0.893038,
            },
            "status": "PASS"
            if close(coefficient["bootstrap_median"], -1.352437)
            and close(coefficient["bootstrap_ci_low"], -1.677311)
            and close(coefficient["bootstrap_ci_high"], -0.893038)
            else "FAIL",
        }
    )

    mr = pd.read_csv(UPGRADE / "D9_exploratory_MR_results.csv")
    mr_checks = [
        ("KDR", "eGFR", 0.000179, 0.002685),
        ("SEMA6A", "eGFR_diabetes", 0.003245, 0.024335),
        ("FGF1", "eGFR_diabetes", 0.007661, 0.038304),
        ("SEMA6A", "CKD", 0.020660, 0.077474),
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
