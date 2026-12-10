from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Iterable

import networkx as nx
import numpy as np
import pandas as pd
from rdkit import Chem


ROOT = Path(__file__).resolve().parents[1]
DOCKING = ROOT / "results" / "docking"
SCREEN = DOCKING / "formula_screen"
PDB_PATH = ROOT / "data" / "KDR_2OH4.pdb"
RECEPTOR_PATH = DOCKING / "KDR_2OH4_cleaned.pdb"
MEEKO_EXPORT = ROOT / ".venv" / "Scripts" / "mk_export.exe"
OUT = DOCKING / "validation"
REDOCK_LIGAND_NAME = "GIG_crystal_ligand"


def extract_gig_pdb_block() -> tuple[str, list[tuple[float, float, float]]]:
    lines = PDB_PATH.read_text(encoding="utf-8").splitlines()
    ligand_lines = [
        line
        for line in lines
        if line.startswith("HETATM") and line[17:20].strip() == "GIG"
    ]
    ligand_ids = {int(line[6:11]) for line in ligand_lines}
    bond_lines = []
    for line in lines:
        if not line.startswith("CONECT"):
            continue
        fields = [line[index : index + 5].strip() for index in range(6, len(line), 5)]
        values = [int(value) for value in fields if value]
        if values and values[0] in ligand_ids:
            kept = [values[0]] + [value for value in values[1:] if value in ligand_ids]
            bond_lines.append(
                "CONECT"
                + "".join(f"{value:5d}" for value in kept)
            )
    block = "\n".join(["HEADER GIG LIGAND", *ligand_lines, *bond_lines, "END"])
    coordinates = [
        (
            float(line[30:38]),
            float(line[38:46]),
            float(line[46:54]),
        )
        for line in ligand_lines
    ]
    return block, coordinates


def graph_from_mol(mol: Chem.Mol, conformer_id: int = 0) -> nx.Graph:
    graph = nx.Graph()
    for atom in mol.GetAtoms():
        graph.add_node(
            atom.GetIdx(),
            element=atom.GetSymbol(),
            xyz=np.asarray(
                mol.GetConformer(conformer_id).GetAtomPosition(atom.GetIdx())
            ),
        )
    for bond in mol.GetBonds():
        graph.add_edge(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
    return graph


def symmetry_corrected_redocking_rmsd(
    pose: Chem.Mol,
    crystal: Chem.Mol,
) -> tuple[float, int]:
    pose = Chem.RemoveHs(pose)
    crystal = Chem.RemoveHs(crystal)
    pose_graph = graph_from_mol(pose)
    crystal_graph = graph_from_mol(crystal)
    if pose_graph.number_of_nodes() != crystal_graph.number_of_nodes():
        raise RuntimeError("Pose and crystal ligand have different heavy-atom counts")
    if pose_graph.number_of_edges() != crystal_graph.number_of_edges():
        raise RuntimeError("Pose and crystal ligand have different bond counts")

    matcher = nx.algorithms.isomorphism.GraphMatcher(
        pose_graph,
        crystal_graph,
        node_match=lambda left, right: left["element"] == right["element"],
    )
    scores = []
    for mapping in matcher.isomorphisms_iter():
        squared = []
        for pose_index, crystal_index in mapping.items():
            squared.append(
                np.sum(
                    (
                        pose_graph.nodes[pose_index]["xyz"]
                        - crystal_graph.nodes[crystal_index]["xyz"]
                    )
                    ** 2
                )
            )
        scores.append(float(np.sqrt(np.mean(squared))))
    if not scores:
        raise RuntimeError("No element-preserving graph isomorphism found")
    return min(scores), len(scores)


def parse_receptor_atoms() -> pd.DataFrame:
    rows = []
    for line in RECEPTOR_PATH.read_text(encoding="utf-8").splitlines():
        if not line.startswith("ATOM"):
            continue
        element = line[76:78].strip() or line[12:16].strip()[0]
        rows.append(
            {
                "atom_name": line[12:16].strip(),
                "residue": line[17:20].strip(),
                "chain": line[21:22].strip(),
                "residue_number": int(line[22:26]),
                "element": element,
                "x": float(line[30:38]),
                "y": float(line[38:46]),
                "z": float(line[46:54]),
            }
        )
    return pd.DataFrame(rows)


def export_pose_to_sdf(pdbqt_path: Path) -> Path:
    sdf_path = OUT / f"{pdbqt_path.stem}.sdf"
    result = subprocess.run(
        [
            str(MEEKO_EXPORT),
            "-s",
            str(sdf_path),
            str(pdbqt_path),
        ],
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"mk_export failed for {pdbqt_path.name}\n"
            f"stdout:\n{result.stdout}\n"
            f"stderr:\n{result.stderr}"
        )
    return sdf_path


def contact_analysis(
    pose_mol: Chem.Mol,
    receptor_atoms: pd.DataFrame,
    pose_id: str,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    ligand_atoms = []
    for atom in pose_mol.GetAtoms():
        position = pose_mol.GetConformer().GetAtomPosition(atom.GetIdx())
        ligand_atoms.append(
            {
                "ligand_atom_index": atom.GetIdx(),
                "ligand_element": atom.GetSymbol(),
                "x": position.x,
                "y": position.y,
                "z": position.z,
            }
        )
    ligand = pd.DataFrame(ligand_atoms)
    residue_rows = []
    atom_rows = []
    for residue_key, group in receptor_atoms.groupby(
        ["chain", "residue_number", "residue"]
    ):
        chain, residue_number, residue = residue_key
        protein_xyz = group[["x", "y", "z"]].to_numpy(float)
        ligand_xyz = ligand[["x", "y", "z"]].to_numpy(float)
        distances = np.sqrt(
            ((ligand_xyz[:, None, :] - protein_xyz[None, :, :]) ** 2).sum(axis=2)
        )
        min_index = np.unravel_index(np.argmin(distances), distances.shape)
        min_distance = float(distances[min_index])
        if min_distance > 4.0:
            continue
        contacts = np.argwhere(distances < 4.0)
        for ligand_index, protein_index in contacts:
            ligand_atom = ligand.iloc[int(ligand_index)]
            protein_atom = group.iloc[int(protein_index)]
            distance = float(distances[ligand_index, protein_index])
            polar = (
                ligand_atom["ligand_element"] in {"N", "O"}
                and protein_atom["element"] in {"N", "O"}
                and distance <= 3.5
            )
            atom_rows.append(
                {
                    "pose_id": pose_id,
                    "chain": chain,
                    "residue_number": int(residue_number),
                    "residue": residue,
                    "protein_atom": protein_atom["atom_name"],
                    "protein_element": protein_atom["element"],
                    "ligand_atom_index": int(ligand_atom["ligand_atom_index"]),
                    "ligand_element": ligand_atom["ligand_element"],
                    "distance_angstrom": distance,
                    "polar_contact_le_3_5A": polar,
                }
            )
        polar_pairs = [
            row
            for row in atom_rows
            if row["pose_id"] == pose_id
            and row["chain"] == chain
            and row["residue_number"] == residue_number
            and row["residue"] == residue
            and row["polar_contact_le_3_5A"]
        ]
        residue_rows.append(
            {
                "pose_id": pose_id,
                "chain": chain,
                "residue_number": int(residue_number),
                "residue": residue,
                "minimum_distance_angstrom": min_distance,
                "n_contact_atom_pairs": int(len(contacts)),
                "n_polar_pairs_le_3_5A": int(len(polar_pairs)),
            }
        )
    return residue_rows, atom_rows


def ranked_pose_paths() -> list[tuple[str, str, Path]]:
    paths: list[tuple[str, str, Path]] = []
    focused = pd.read_csv(DOCKING / "KDR_formula_candidate_ranking.csv")
    focused = focused.sort_values("affinity_kcal_mol")
    crystal = DOCKING / "poses" / "GIG_crystal_ligand_out.pdbqt"
    paths.append(("focused_control", REDOCK_LIGAND_NAME, crystal))
    for row in focused.itertuples(index=False):
        paths.append(("focused_candidate", str(row.name), Path(row.out_pdbqt)))

    top20_path = SCREEN / "KDR_formula_virtual_screen_top20.csv"
    if top20_path.exists():
        top20 = pd.read_csv(top20_path)
        for row in top20.itertuples(index=False):
            paths.append(
                (
                    "formula_screen_top20",
                    str(row.molecule_name),
                    Path(row.out_pdbqt),
                )
            )
    seen = set()
    unique = []
    for scope, name, path in paths:
        key = str(path.resolve())
        if key in seen or not path.exists():
            continue
        seen.add(key)
        unique.append((scope, name, path))
    return unique


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    receptor_atoms = parse_receptor_atoms()
    gig_block, _ = extract_gig_pdb_block()
    crystal = Chem.MolFromPDBBlock(gig_block, sanitize=False, removeHs=False)
    if crystal is None:
        raise RuntimeError("Could not parse the GIG crystal ligand")

    contact_residues = []
    contact_atoms = []
    exported = []
    for scope, name, pdbqt_path in ranked_pose_paths():
        sdf_path = export_pose_to_sdf(pdbqt_path)
        supplier = Chem.SDMolSupplier(str(sdf_path), removeHs=False, sanitize=False)
        pose = supplier[0] if len(supplier) else None
        if pose is None:
            continue
        exported.append(
            {
                "scope": scope,
                "name": name,
                "pdbqt": str(pdbqt_path),
                "sdf": str(sdf_path),
            }
        )
        pose_id = f"{scope}:{name}"
        residue_rows, atom_rows = contact_analysis(pose, receptor_atoms, pose_id)
        contact_residues.extend(residue_rows)
        contact_atoms.extend(atom_rows)

    pose = Chem.SDMolSupplier(
        str(OUT / f"{REDOCK_LIGAND_NAME}_out.sdf"),
        removeHs=False,
        sanitize=False,
    )[0]
    rmsd, n_mappings = symmetry_corrected_redocking_rmsd(pose, crystal)
    redocking_summary = {
        "pose_id": REDOCK_LIGAND_NAME,
        "heavy_atom_symmetry_corrected_rmsd_angstrom": rmsd,
        "n_symmetry_mappings": n_mappings,
        "pass_threshold_2_angstrom": bool(rmsd < 2.0),
        "definition": (
            "Element- and connectivity-preserving minimum RMSD between the docked "
            "pose and the 2OH4 GIG crystal conformation in the same receptor "
            "coordinate frame; no receptor alignment was applied."
        ),
    }

    pd.DataFrame(contact_residues).sort_values(
        ["pose_id", "minimum_distance_angstrom", "chain", "residue_number"]
    ).to_csv(
        OUT / "KDR_pose_residue_contacts.csv",
        index=False,
        encoding="utf-8-sig",
    )
    pd.DataFrame(contact_atoms).sort_values(
        ["pose_id", "distance_angstrom"]
    ).to_csv(
        OUT / "KDR_pose_atom_contacts.csv",
        index=False,
        encoding="utf-8-sig",
    )
    pd.DataFrame(exported).to_csv(
        OUT / "KDR_exported_pose_manifest.csv",
        index=False,
        encoding="utf-8-sig",
    )
    (OUT / "KDR_redocking_validation.json").write_text(
        json.dumps(redocking_summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )

    screen = pd.read_csv(SCREEN / "KDR_formula_virtual_screen.csv")
    structures = pd.read_csv(ROOT / "results" / "TCMSP_formula_structures.csv")
    structures = structures.dropna(subset=["smiles"]).drop_duplicates("MOL_ID")
    inchikeys = {}
    canonical = {}
    for row in structures.itertuples(index=False):
        molecule = Chem.MolFromSmiles(str(row.smiles))
        if molecule is None:
            continue
        inchikeys[str(row.MOL_ID)] = Chem.MolToInchiKey(molecule)
        canonical[str(row.MOL_ID)] = Chem.MolToSmiles(molecule, isomericSmiles=True)
    screen["inchikey"] = screen["MOL_ID"].astype(str).map(inchikeys)
    screen["canonical_isomeric_smiles"] = screen["MOL_ID"].astype(str).map(canonical)
    duplicate_keys = screen.loc[
        screen["inchikey"].notna() & screen["inchikey"].duplicated(keep=False),
        "inchikey",
    ].unique()
    screen["duplicate_inchikey_group"] = screen["inchikey"].isin(duplicate_keys)
    screen.to_csv(
        SCREEN / "KDR_formula_virtual_screen_audited.csv",
        index=False,
        encoding="utf-8-sig",
    )
    audit = {
        "rows": int(len(screen)),
        "docked": int((screen["status"] == "docked").sum()),
        "failed": int((screen["status"] != "docked").sum()),
        "failed_rows": screen.loc[
            screen["status"] != "docked",
            ["MOL_ID", "molecule_name", "status"],
        ].to_dict(orient="records"),
        "unique_valid_inchikeys": int(screen["inchikey"].nunique()),
        "duplicate_inchikey_rows": int(screen["duplicate_inchikey_group"].sum()),
        "redocking": redocking_summary,
    }
    (SCREEN / "KDR_formula_virtual_screen_audit.json").write_text(
        json.dumps(audit, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "redocking_rmsd": rmsd,
                "redocking_pass": redocking_summary["pass_threshold_2_angstrom"],
                "contacted_poses": len(exported),
                "docked_rows": audit["docked"],
                "failed_rows": audit["failed"],
            }
        )
    )


if __name__ == "__main__":
    main()
