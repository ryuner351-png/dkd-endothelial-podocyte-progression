from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results" / "algorithm_upgrade_v2"
OUT = ROOT / "results" / "docking"
PDB_PATH = DATA / "KDR_2OH4.pdb"
STRUCTURE_TABLE = ROOT / "results" / "TCMSP_formula_structures.csv"
RECEPTOR_PDB = OUT / "KDR_2OH4_cleaned.pdb"
VINA = ROOT / "tools_vina.exe"
MEEKO_RECEPTOR = ROOT / ".venv" / "Scripts" / "mk_prepare_receptor.exe"
MEEKO_LIGAND = ROOT / ".venv" / "Scripts" / "mk_prepare_ligand.exe"

CANDIDATE_NAMES = [
    "quercetin",
    "luteolin",
    "baicalein",
    "ellagic acid",
    "myricanone",
    "bifendate",
]

POSITIVE_CONTROL_NAME = "GIG_crystal_ligand"
POSITIVE_CONTROL_SMILES = (
    "COC(=O)NC1=NC2=C(N1)C=C(C=C2)OC3=CC=C(C=C3)"
    "NC(=O)NC4=C(C=CC(=C4)C(F)(F)F)F"
)


def clean_receptor() -> tuple[float, float, float]:
    lines = PDB_PATH.read_text(encoding="utf-8").splitlines()
    output = []
    crystal_xyz = []
    for line in lines:
        if line.startswith("END"):
            output.append("END")
            break
        if line.startswith("ATOM"):
            if line[21:22].strip() == "A":
                output.append(line)
            continue
        if not line.startswith("HETATM"):
            continue
        residue = line[17:20].strip()
        if residue == "GIG":
            crystal_xyz.append(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            )
            continue
        if residue == "PTR":
            atom_name = line[12:16].strip()
            if atom_name in {"P", "O1P", "O2P", "O3P"}:
                continue
            output.append(line[:17] + "TYR" + line[20:])
            continue
        if residue in {"HOH", "SO4"}:
            continue
    RECEPTOR_PDB.write_text("\n".join(output) + "\n", encoding="utf-8")
    if not crystal_xyz:
        raise RuntimeError("GIG crystal ligand coordinates were not found")
    center = np.asarray(crystal_xyz).mean(axis=0)
    return tuple(float(v) for v in center)


def molecule_from_smiles(smiles: str, name: str):
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"Invalid SMILES for {name}")
    molecule = Chem.AddHs(molecule)
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261210
    if AllChem.EmbedMolecule(molecule, params) != 0:
        raise RuntimeError(f"3D embedding failed for {name}")
    AllChem.MMFFOptimizeMolecule(molecule, maxIters=1000)
    return molecule


def prepare_ligands() -> pd.DataFrame:
    structures = pd.read_csv(STRUCTURE_TABLE)
    structures = structures.dropna(subset=["smiles"]).copy()
    selected = structures[
        structures["molecule_name"].str.lower().isin(CANDIDATE_NAMES)
    ].copy()
    selected = selected.drop_duplicates("molecule_name")
    missing = sorted(set(CANDIDATE_NAMES) - set(selected["molecule_name"].str.lower()))
    if missing:
        raise RuntimeError(f"Candidate structures missing: {missing}")

    ligands = [
        {
            "name": row["molecule_name"],
            "MOL_ID": row["MOL_ID"],
            "smiles": row["smiles"],
            "role": "formula_candidate",
        }
        for _, row in selected.iterrows()
    ]
    ligands.append(
        {
            "name": POSITIVE_CONTROL_NAME,
            "MOL_ID": "GIG",
            "smiles": POSITIVE_CONTROL_SMILES,
            "role": "crystal_ligand_control",
        }
    )

    ligand_dir = OUT / "ligands"
    ligand_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for item in ligands:
        molecule = molecule_from_smiles(item["smiles"], item["name"])
        safe_name = (
            item["name"]
            .replace(" ", "_")
            .replace("/", "_")
            .replace("(", "")
            .replace(")", "")
        )
        sdf_path = ligand_dir / f"{safe_name}.sdf"
        pdbqt_path = ligand_dir / f"{safe_name}.pdbqt"
        writer = Chem.SDWriter(str(sdf_path))
        writer.write(molecule)
        writer.close()
        subprocess.run(
            [
                str(MEEKO_LIGAND),
                "-i",
                str(sdf_path),
                "-o",
                str(pdbqt_path),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        rows.append(
            {
                **item,
                "sdf": str(sdf_path),
                "pdbqt": str(pdbqt_path),
            }
        )
    return pd.DataFrame(rows)


def prepare_receptor(center: tuple[float, float, float]) -> Path:
    OUT.mkdir(parents=True, exist_ok=True)
    receptor_base = OUT / "KDR_2OH4_receptor"
    pdbqt = OUT / "KDR_2OH4_receptor.pdbqt"
    box_file = OUT / "KDR_2OH4_box.txt"
    command = [
        str(MEEKO_RECEPTOR),
        "--read_pdb",
        str(RECEPTOR_PDB),
        "-o",
        str(receptor_base),
        "--write_pdbqt",
        str(pdbqt),
        "--box_center",
        *[f"{value:.3f}" for value in center],
        "--box_size",
        "24",
        "24",
        "24",
        "--write_vina_box",
        str(box_file),
        "--delete_bad_res",
        "--default_altloc",
        "A",
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            "Receptor preparation failed\n"
            f"stdout:\n{result.stdout}\n"
            f"stderr:\n{result.stderr}"
        )
    return pdbqt


def main() -> None:
    if not PDB_PATH.exists():
        raise FileNotFoundError(PDB_PATH)
    if not VINA.exists():
        raise FileNotFoundError(VINA)
    OUT.mkdir(parents=True, exist_ok=True)
    center = clean_receptor()
    ligands = prepare_ligands()
    receptor = prepare_receptor(center)
    ligands.to_csv(OUT / "KDR_docking_ligands.csv", index=False, encoding="utf-8-sig")
    manifest = {
        "receptor_source": str(PDB_PATH),
        "receptor_pdbqt": str(receptor),
        "box_center": center,
        "box_size": [24, 24, 24],
        "ligands": ligands.to_dict(orient="records"),
        "boundary": (
            "Focused docking, not a broad virtual screen. Docking cannot establish "
            "agonist, antagonist or efficacy."
        ),
    }
    (OUT / "KDR_docking_input_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(json.dumps({"box_center": center, "ligands": len(ligands)}))


if __name__ == "__main__":
    main()
