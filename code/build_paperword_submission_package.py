from __future__ import annotations

import math
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
UPGRADE = RESULTS / "algorithm_upgrade_v2"
OUTPUTS = Path(
    r"C:\Users\yunar\Documents\Codex\2026-12-07"
    r"\c-users-yunar-desktop-1204\outputs"
)


def format_p(value: float) -> str:
    if not math.isfinite(float(value)):
        return "—"
    return "<0.001" if float(value) < 0.001 else f"{float(value):.3f}"


def markdown_table(frame: pd.DataFrame, widths: list[str] | None = None) -> str:
    headers = [str(column) for column in frame.columns]
    widths = widths or ["----------------" for _ in headers]
    lines = [
        "| " + " | ".join(headers) + " |",
        "|" + "|".join(widths) + "|",
    ]
    display = frame.astype(object).where(pd.notna(frame), "—")
    for row in display.itertuples(index=False, name=None):
        values = []
        for value in row:
            if isinstance(value, float):
                values.append(f"{value:.3g}")
            else:
                values.append(str(value))
        lines.append("| " + " | ".join(values) + " |")
    return "\n".join(lines)


def build_supplement() -> Path:
    mr = pd.read_csv(UPGRADE / "D9_exploratory_MR_results.csv").copy()
    mr["P"] = mr["ivw_p"].map(format_p)
    mr["BH q"] = mr["bh_q"].map(format_p)
    mr["primary_method"] = mr["primary_method"].replace(
        {"random-effects IVW (DL)": "RE IVW (DL)"}
    )
    mr_table = mr[
        [
            "exposure",
            "outcome",
            "n_instruments",
            "primary_method",
            "ivw_beta",
            "ivw_ci_low",
            "ivw_ci_high",
            "P",
            "BH q",
            "ivw_i2",
        ]
    ].rename(
        columns={
            "exposure": "Exposure",
            "outcome": "Outcome",
            "n_instruments": "IVs",
            "primary_method": "Method",
            "ivw_beta": "Beta",
            "ivw_ci_low": "CI low",
            "ivw_ci_high": "CI high",
            "ivw_i2": "I²",
        }
    )

    direction_files = [
        (
            "GSE131882 (marker-only primary)",
            UPGRADE / "GSE131882_Harmony_Leiden_marker_only_direction_indices.csv",
        ),
        (
            "GSE131882 (podocyte-rescue sensitivity)",
            UPGRADE / "GSE131882_Harmony_Leiden_with_podocyte_rescue_direction_indices.csv",
        ),
        ("GSE209781", RESULTS / "GSE209781_direction_indices.csv"),
        ("GSE195460", RESULTS / "GSE195460_direction_indices.csv"),
    ]
    direction_rows = []
    for dataset, path in direction_files:
        frame = pd.read_csv(path)
        aliases = {
            "VEGFA>KDR_direction_index": "VEGFA_KDR_direction_index",
            "VEGFA>FLT1_direction_index": "VEGFA_FLT1_direction_index",
            "EDN1>EDNRA_direction_index": "EDN1_EDNRA_direction_index",
            "SEMA6A>PLXNA2_direction_index": "SEMA6A_PLXNA2_direction_index",
        }
        frame = frame.rename(columns=aliases)
        for row in frame.itertuples(index=False):
            direction_rows.append(
                {
                    "Dataset": dataset,
                    "Donor": getattr(row, "sample"),
                    "Group": getattr(row, "group"),
                    "VEGFA-KDR direction": getattr(
                        row, "VEGFA_KDR_direction_index", float("nan")
                    ),
                    "VEGFA-FLT1 direction": getattr(
                        row, "VEGFA_FLT1_direction_index", float("nan")
                    ),
                    "EDN1-EDNRA direction": getattr(
                        row, "EDN1_EDNRA_direction_index", float("nan")
                    ),
                    "SEMA6A-PLXNA2 direction": getattr(
                        row, "SEMA6A_PLXNA2_direction_index", float("nan")
                    ),
                    "GSE209781 VEGFA-KDR evaluable": (
                        "No - zero podocytes" if dataset == "GSE209781"
                        and getattr(row, "sample", "") == "NM03"
                        else "Yes"
                    ),
                }
            )
    direction_table = pd.DataFrame(direction_rows)

    docking = pd.read_csv(
        RESULTS / "docking" / "formula_screen" / "KDR_formula_virtual_screen_top20.csv"
    )
    docking_table = docking[
        [
            "MOL_ID",
            "molecule_name",
            "affinity_kcal_mol",
            "second_affinity_kcal_mol",
            "herbs",
            "ob_max",
            "dl_max",
        ]
    ].rename(
        columns={
            "MOL_ID": "MOL_ID",
            "molecule_name": "Compound",
            "affinity_kcal_mol": "Vina best",
            "second_affinity_kcal_mol": "Vina second",
            "herbs": "Herbs",
            "ob_max": "OB",
            "dl_max": "DL",
        }
    )

    compound_rule = pd.read_csv(
        UPGRADE / "priority_decision_rule" / "compound_priority_rule.csv"
    )
    compound_table = compound_rule[
        [
            "compound",
            "mean_vina_kcal_mol",
            "seed_sd_kcal_mol",
            "molecular_weight",
            "TPSA",
            "HBD",
            "rotatable_bonds",
            "cys917_polar_contact",
            "assigned_use",
        ]
    ].rename(
        columns={
            "compound": "Compound",
            "mean_vina_kcal_mol": "Vina mean",
            "seed_sd_kcal_mol": "Seed SD",
            "molecular_weight": "MW",
            "TPSA": "TPSA",
            "HBD": "HBD",
            "rotatable_bonds": "RotB",
            "cys917_polar_contact": "CYS917 polar",
            "assigned_use": "Assigned use",
        }
    )

    document = "\n\n".join(
        [
            "%% Title Supplementary Materials",
            "",
            "This supplement provides the complete exploratory MR table, donor-level directional indices, the KDR formula virtual-screen ranking and the compound priority-rule data.",
            "",
            "%% Table Caption **Supplementary Table 1.** Complete exploratory plasma-protein MR estimates",
            markdown_table(mr_table),
            "",
            "%% Table Note IVs, genetic instruments; IVW, inverse-variance weighting; DL, DerSimonian–Laird; CI, confidence interval. Two or more instruments use DL random-effects IVW, and single instruments use the Wald ratio. I² is not defined for one instrument. P values use three decimals except values below 0.001.",
            "",
            "%% Table Caption **Supplementary Table 2.** Donor-level directional indices",
            markdown_table(direction_table),
            "",
            "%% Table Note Direction indices compare sender-to-receiver with reverse-direction compatibility. GSE195460 contains one control and two DKD libraries.",
            "",
            "%% Table Caption **Supplementary Table 3.** Top 20 KDR formula components from the quick virtual screen",
            markdown_table(docking_table),
            "",
            "%% Table Note Vina values are search scores in kcal/mol. OB, oral bioavailability; DL, drug-likeness.",
            "",
            "%% Table Caption **Supplementary Table 4.** Compound tractability and assay-priority rule",
            markdown_table(compound_table),
            "",
            "%% Table Note MW, molecular weight; TPSA, topological polar surface area; HBD, hydrogen-bond donors; RotB, rotatable bonds. TPSA and rotatable-bond counts provide a provisional assay-tractability check.",
        ]
    )
    path = OUTPUTS / "DKD_supplementary_tables_v5_5.md"
    path.write_text(document + "\n", encoding="utf-8")
    return path


def build_cover_letter() -> Path:
    document = "\n\n".join(
        [
            "%% Title Cover Letter",
            "Dear Editor,",
            "We submit our manuscript, “Cross-cohort progression-associated VEGFA attenuation, immune remodeling and evidence-ladder prioritization of a VEGFA–KDR axis in diabetic kidney disease,” for consideration.",
            "The study integrates four bulk kidney cohorts, spatial data, single-cell data, plasma-protein MR, communication perturbation and KDR docking. Across cohorts, DKD progression was associated with lower VEGFA–KDR abundance and reproducible immune remodeling.",
            "The revision applies DerSimonian–Laird random-effects IVW as the primary MR estimator: KDR–eGFR is no longer significant (P = 0.349, q = 0.585), whereas SEMA6A–diabetic eGFR remains exploratory and ABO-dependent (q = 0.049; cis-only q = 0.168). The manuscript makes three contributions. First, it separates cross-cohort disease association from genetic and structural evidence. Second, it assigns KDR and SEMA6A to distinct evidence tracks through a transparent decision rule. Third, it converts docking results into a chemically contrasted panel of compounds for direct experimental testing.",
            "A detailed wet-lab protocol accompanies the manuscript. The protocol specifies KDR perturbation, podocyte–endothelial co-culture, direct target-engagement assays and candidate dose-response experiments.",
            "All human datasets are public. The analysis code, processed tables, figure source data, docking results and editable figures are available in the linked repository.",
            "The manuscript is original; author approval and journal-specific declarations will be confirmed when the final author list is completed.",
            "Sincerely,",
            "The Authors",
        ]
    )
    path = OUTPUTS / "DKD_cover_letter_v5_5.md"
    path.write_text(document + "\n", encoding="utf-8")
    return path


def main() -> None:
    supplement = build_supplement()
    cover = build_cover_letter()
    print(supplement)
    print(cover)


if __name__ == "__main__":
    main()
