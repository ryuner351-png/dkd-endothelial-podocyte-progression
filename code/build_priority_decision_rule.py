from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = RESULTS / "algorithm_upgrade_v2" / "priority_decision_rule"

COMPOUNDS = [
    "Paeoniflorigenone",
    "Baicalin",
    "luteolin",
    "quercetin",
    "kaempferol",
    "baicalein",
]

ROLES = {
    "Paeoniflorigenone": "Distinct tetracyclic-scaffold comparator",
    "Baicalin": "Glycoside and exposure comparator",
    "luteolin": "Primary panel: B-ring 3',4'-dihydroxy flavone",
    "quercetin": "Primary panel: 3-hydroxy flavonol",
    "kaempferol": "Reserve close analogue of quercetin",
    "baicalein": "Primary panel: flavone lacking B-ring hydroxyls",
}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    structures = pd.read_csv(RESULTS / "TCMSP_formula_structures.csv")
    structures = structures.drop_duplicates("molecule_name")
    seeds = pd.read_csv(
        RESULTS / "docking" / "seed_replicates" / "KDR_seed_replicate_summary.csv"
    ).set_index("name")
    contacts = pd.read_csv(
        RESULTS / "docking" / "validation" / "KDR_pose_residue_contacts.csv"
    )

    compound_rows = []
    for name in COMPOUNDS:
        row = structures[
            structures["molecule_name"].str.casefold() == name.casefold()
        ].iloc[0]
        molecule = Chem.MolFromSmiles(row["smiles"])
        if molecule is None:
            raise ValueError(f"Invalid structure for {name}")
        pose_id = f"formula_screen_top20:{name}"
        pose_contacts = contacts[
            (contacts["pose_id"] == pose_id)
            & (contacts["residue_number"] == 917)
            & (contacts["residue"] == "CYS")
        ]
        cys917_polar = bool(
            not pose_contacts.empty
            and int(pose_contacts["n_polar_pairs_le_3_5A"].sum()) > 0
        )
        compound_rows.append(
            {
                "compound": name,
                "MOL_ID": row["MOL_ID"],
                "mean_vina_kcal_mol": float(seeds.loc[name, "mean"]),
                "seed_sd_kcal_mol": float(seeds.loc[name, "std"]),
                "molecular_weight": float(Descriptors.MolWt(molecule)),
                "cLogP": float(Crippen.MolLogP(molecule)),
                "TPSA": float(Descriptors.TPSA(molecule)),
                "HBD": int(rdMolDescriptors.CalcNumHBD(molecule)),
                "HBA": int(rdMolDescriptors.CalcNumHBA(molecule)),
                "rotatable_bonds": int(
                    rdMolDescriptors.CalcNumRotatableBonds(molecule)
                ),
                "rings": int(molecule.GetRingInfo().NumRings()),
                "cys917_polar_contact": cys917_polar,
                "assigned_use": ROLES[name],
            }
        )
    compounds = pd.DataFrame(compound_rows)
    compounds.to_csv(
        OUT / "compound_priority_rule.csv",
        index=False,
        encoding="utf-8-sig",
    )

    targets = pd.DataFrame(
        [
            {
                "target": "KDR",
                "disease_progression": "pass",
                "cell_context": "partial",
                "genetic_stability": "fail",
                "formula_structural": "pass",
                "assigned_track": "formula-structural translational hypothesis",
                "claim_ceiling": "not a robust causal anchor",
            },
            {
                "target": "SEMA6A",
                "disease_progression": "partial",
                "cell_context": "partial",
                "genetic_stability": "pass",
                "formula_structural": "no",
                "assigned_track": "parallel genetic lead",
                "claim_ceiling": "no formula or docking claim",
            },
            {
                "target": "FGF1",
                "disease_progression": "exploratory",
                "cell_context": "not primary",
                "genetic_stability": "mixed",
                "formula_structural": "no",
                "assigned_track": "secondary genetic lead",
                "claim_ceiling": "no translational claim",
            },
            {
                "target": "FGFR3",
                "disease_progression": "exploratory",
                "cell_context": "not primary",
                "genetic_stability": "single_trans_instrument",
                "formula_structural": "no",
                "assigned_track": "not prioritized",
                "claim_ceiling": "no translational claim",
            },
        ]
    )
    targets.to_csv(
        OUT / "target_priority_rule.csv",
        index=False,
        encoding="utf-8-sig",
    )

    summary = {
        "rule_type": "hierarchical gate assignment; no cross-gate weighting",
        "gates": [
            "disease progression and independent-cohort relevance",
            "single-cell and external cell-context support",
            "MR instrument direction and leave-one-out stability",
            "formula mapping plus docking protocol and pocket contacts",
            "cell-assay tractability and chemical-contrast comparator design",
        ],
        "compound_tractability_descriptors": [
            "molecular weight",
            "TPSA",
            "hydrogen-bond donors",
            "rotatable bonds",
            "CYS917 polar contact",
        ],
        "interpretation_boundary": (
            "Descriptor thresholds and chemical-contrast roles prioritize experiments. "
            "They do not measure permeability, exposure, binding, selectivity or efficacy."
        ),
    }
    (OUT / "priority_decision_rule_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "targets": len(targets),
                "compounds": len(compounds),
                "output": str(OUT),
            }
        )
    )


if __name__ == "__main__":
    main()
