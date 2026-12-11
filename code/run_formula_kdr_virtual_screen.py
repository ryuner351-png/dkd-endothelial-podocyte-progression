from __future__ import annotations

import json
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem


ROOT = Path(__file__).resolve().parents[1]
DOCKING = ROOT / "results" / "docking"
VINA = ROOT / "tools_vina.exe"
MEEKO_LIGAND = ROOT / ".venv" / "Scripts" / "mk_prepare_ligand.exe"
RECEPTOR = DOCKING / "KDR_2OH4_receptor.pdbqt"
BOX = DOCKING / "KDR_2OH4_box.txt"
STRUCTURE_TABLE = ROOT / "results" / "TCMSP_formula_structures.csv"
INGREDIENT_TABLE = ROOT / "results" / "TCMSP_formula_ingredients.csv"
SCREEN_DIR = DOCKING / "formula_screen"


def parse_box(path: Path) -> dict[str, float]:
    values = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        match = re.match(r"\s*(center_[xyz]|size_[xyz])\s*=\s*([-\d.]+)", line)
        if match:
            values[match.group(1)] = float(match.group(2))
    return values


def safe_id(mol_id: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]", "_", mol_id)


def prepare_ligand(row: pd.Series) -> dict[str, object]:
    mol_id = str(row["MOL_ID"])
    name = str(row["molecule_name"])
    smiles = str(row["smiles"])
    folder = SCREEN_DIR / "ligands"
    folder.mkdir(parents=True, exist_ok=True)
    sdf_path = folder / f"{safe_id(mol_id)}.sdf"
    pdbqt_path = folder / f"{safe_id(mol_id)}.pdbqt"
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        return {"MOL_ID": mol_id, "molecule_name": name, "status": "invalid_smiles"}
    molecule = Chem.AddHs(molecule)
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261210
    if AllChem.EmbedMolecule(molecule, params) != 0:
        return {"MOL_ID": mol_id, "molecule_name": name, "status": "embed_failed"}
    AllChem.MMFFOptimizeMolecule(molecule, maxIters=600)
    writer = Chem.SDWriter(str(sdf_path))
    writer.write(molecule)
    writer.close()
    result = subprocess.run(
        [
            str(MEEKO_LIGAND),
            "-i",
            str(sdf_path),
            "-o",
            str(pdbqt_path),
        ],
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        return {
            "MOL_ID": mol_id,
            "molecule_name": name,
            "status": "meeko_failed",
            "error": result.stderr[-500:],
        }
    return {
        "MOL_ID": mol_id,
        "molecule_name": name,
        "status": "ready",
        "pdbqt": str(pdbqt_path),
    }


def dock_one(item: dict[str, object], box: dict[str, float]) -> dict[str, object]:
    if item["status"] != "ready":
        return item
    mol_id = safe_id(str(item["MOL_ID"]))
    output = SCREEN_DIR / "poses" / f"{mol_id}_out.pdbqt"
    output.parent.mkdir(parents=True, exist_ok=True)
    command = [
        str(VINA),
        "--receptor",
        str(RECEPTOR),
        "--ligand",
        str(item["pdbqt"]),
        "--center_x",
        f"{box['center_x']:.3f}",
        "--center_y",
        f"{box['center_y']:.3f}",
        "--center_z",
        f"{box['center_z']:.3f}",
        "--size_x",
        f"{box['size_x']:.3f}",
        "--size_y",
        f"{box['size_y']:.3f}",
        "--size_z",
        f"{box['size_z']:.3f}",
        "--exhaustiveness",
        "8",
        "--num_modes",
        "5",
        "--energy_range",
        "3",
        "--seed",
        "20261210",
        "--cpu",
        "4",
        "--out",
        str(output),
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        return {**item, "status": "vina_failed", "error": result.stderr[-500:]}
    modes = []
    for line in result.stdout.splitlines():
        match = re.match(
            r"^\s*(\d+)\s+(-?\d+(?:\.\d+)?)\s+(\d+(?:\.\d+)?)\s+(\d+(?:\.\d+)?)\s*$",
            line,
        )
        if match:
            modes.append(float(match.group(2)))
    if not modes:
        return {**item, "status": "no_result"}
    return {
        **item,
        "status": "docked",
        "affinity_kcal_mol": modes[0],
        "second_affinity_kcal_mol": modes[1] if len(modes) > 1 else None,
        "out_pdbqt": str(output),
    }


def main() -> None:
    SCREEN_DIR.mkdir(parents=True, exist_ok=True)
    structures = pd.read_csv(STRUCTURE_TABLE).dropna(subset=["smiles"])
    structures = structures.drop_duplicates("MOL_ID").reset_index(drop=True)
    ingredients = pd.read_csv(INGREDIENT_TABLE)
    metadata = (
        ingredients.groupby("MOL_ID")
        .agg(
            molecule_name=("molecule_name", "first"),
            herbs=("herb_pinyin", lambda x: ";".join(sorted(set(map(str, x))))),
            ob_max=("ob", "max"),
            dl_max=("dl", "max"),
        )
        .reset_index()
    )
    structures = structures.merge(metadata, on="MOL_ID", how="left", suffixes=("", "_metadata"))
    rows = [row for _, row in structures.iterrows()]
    prepared = []
    with ThreadPoolExecutor(max_workers=4) as executor:
        futures = [executor.submit(prepare_ligand, row) for row in rows]
        for future in as_completed(futures):
            prepared.append(future.result())

    box = parse_box(BOX)
    results = []
    with ThreadPoolExecutor(max_workers=3) as executor:
        futures = [executor.submit(dock_one, item, box) for item in prepared]
        for future in as_completed(futures):
            results.append(future.result())

    output = pd.DataFrame(results)
    output = output.merge(
        structures[
            ["MOL_ID", "molecule_name", "herbs", "ob_max", "dl_max"]
        ].drop_duplicates("MOL_ID"),
        on=["MOL_ID", "molecule_name"],
        how="left",
        suffixes=("", "_source"),
    )
    output.sort_values(
        ["status", "affinity_kcal_mol"],
        ascending=[True, True],
    ).to_csv(
        SCREEN_DIR / "KDR_formula_virtual_screen.csv",
        index=False,
        encoding="utf-8-sig",
    )
    docked = output[output["status"] == "docked"].sort_values(
        "affinity_kcal_mol",
        ascending=True,
    )
    docked.head(20).to_csv(
        SCREEN_DIR / "KDR_formula_virtual_screen_top20.csv",
        index=False,
        encoding="utf-8-sig",
    )
    summary = {
        "structures_input": len(structures),
        "docked": int(len(docked)),
        "failed": int((output["status"] != "docked").sum()),
        "top20": docked.head(20).to_dict(orient="records"),
        "boundary": (
            "Quick structure-based prioritization only. It does not measure "
            "bioavailability, cellular exposure, target engagement or efficacy."
        ),
    }
    (SCREEN_DIR / "KDR_formula_virtual_screen_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(json.dumps({"docked": len(docked), "failed": summary["failed"]}))


if __name__ == "__main__":
    main()
