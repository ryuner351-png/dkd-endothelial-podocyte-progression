from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DOCKING = ROOT / "results" / "docking"
VINA = ROOT / "tools_vina.exe"
RECEPTOR = DOCKING / "KDR_2OH4_receptor.pdbqt"
BOX = DOCKING / "KDR_2OH4_box.txt"
LIGANDS = DOCKING / "KDR_docking_ligands.csv"
POSES = DOCKING / "poses"


def parse_box(path: Path) -> dict[str, float]:
    values = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        match = re.match(r"\s*(center_[xyz]|size_[xyz])\s*=\s*([-\d.]+)", line)
        if match:
            values[match.group(1)] = float(match.group(2))
    required = {f"{kind}_{axis}" for kind in {"center", "size"} for axis in "xyz"}
    if not required.issubset(values):
        raise RuntimeError(f"Incomplete Vina box file: {path}")
    return values


def run_vina(ligand_path: Path, output_path: Path, box: dict[str, float]):
    command = [
        str(VINA),
        "--receptor",
        str(RECEPTOR),
        "--ligand",
        str(ligand_path),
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
        "32",
        "--num_modes",
        "9",
        "--energy_range",
        "4",
        "--seed",
        "20261210",
        "--cpu",
        "0",
        "--out",
        str(output_path),
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            f"Vina failed for {ligand_path.name}\n"
            f"stdout:\n{result.stdout}\n"
            f"stderr:\n{result.stderr}"
        )
    poses = []
    for line in result.stdout.splitlines():
        match = re.match(
            r"^\s*(\d+)\s+(-?\d+(?:\.\d+)?)\s+(\d+(?:\.\d+)?)\s+(\d+(?:\.\d+)?)\s*$",
            line,
        )
        if match:
            poses.append(
                {
                    "affinity_kcal_mol": float(match.group(2)),
                    "rmsd_lb": float(match.group(3)),
                    "rmsd_ub": float(match.group(4)),
                }
            )
    if not poses:
        raise RuntimeError(f"No docking modes parsed for {ligand_path.name}")
    best = poses[0]
    return {
        **best,
        "n_modes": len(poses),
        "second_affinity_kcal_mol": (
            poses[1]["affinity_kcal_mol"] if len(poses) > 1 else None
        ),
        "top_k_mean_affinity": float(
            pd.Series([row["affinity_kcal_mol"] for row in poses[:3]]).mean()
        ),
        "out_pdbqt": str(output_path),
        "stdout": result.stdout,
    }


def main() -> None:
    if not VINA.exists() or not RECEPTOR.exists() or not BOX.exists():
        raise FileNotFoundError("Docking executable, receptor or box file is missing")
    POSES.mkdir(parents=True, exist_ok=True)
    box = parse_box(BOX)
    ligands = pd.read_csv(LIGANDS)
    rows = []
    for _, ligand in ligands.iterrows():
        safe_name = Path(ligand["pdbqt"]).stem
        output_path = POSES / f"{safe_name}_out.pdbqt"
        result = run_vina(Path(ligand["pdbqt"]), output_path, box)
        rows.append(
            {
                "name": ligand["name"],
                "MOL_ID": ligand["MOL_ID"],
                "role": ligand["role"],
                **{key: value for key, value in result.items() if key != "stdout"},
            }
        )
    results = pd.DataFrame(rows).sort_values(
        ["role", "affinity_kcal_mol"],
        ascending=[True, True],
    )
    results.to_csv(
        DOCKING / "KDR_docking_results.csv",
        index=False,
        encoding="utf-8-sig",
    )
    control = results[results["role"] == "crystal_ligand_control"]
    candidate = results[results["role"] == "formula_candidate"].copy()
    if not control.empty:
        control_score = float(control.iloc[0]["affinity_kcal_mol"])
        candidate["delta_vs_control"] = (
            candidate["affinity_kcal_mol"] - control_score
        )
    candidate.to_csv(
        DOCKING / "KDR_formula_candidate_ranking.csv",
        index=False,
        encoding="utf-8-sig",
    )
    summary = {
        "receptor": str(RECEPTOR),
        "box": box,
        "vina": str(VINA),
        "results": results.to_dict(orient="records"),
        "boundary": (
            "Focused docking prioritization only. Docking does not establish binding "
            "affinity in cells, agonism, antagonism, selectivity or efficacy."
        ),
    }
    (DOCKING / "KDR_docking_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "n_ligands": len(results),
                "best_candidate": candidate.iloc[0]["name"],
                "best_affinity": float(candidate.iloc[0]["affinity_kcal_mol"]),
            }
        )
    )


if __name__ == "__main__":
    main()
