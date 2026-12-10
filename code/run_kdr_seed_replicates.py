from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
VINA = ROOT / "tools_vina.exe"
RECEPTOR = ROOT / "results" / "docking" / "KDR_2OH4_receptor.pdbqt"
BOX = ROOT / "results" / "docking" / "KDR_2OH4_box.txt"
FOCUSED_LIGANDS = ROOT / "results" / "docking" / "KDR_docking_ligands.csv"
SCREEN_RESULTS = (
    ROOT / "results" / "docking" / "formula_screen" / "KDR_formula_virtual_screen.csv"
)
OUT = ROOT / "results" / "docking" / "seed_replicates"

SEEDS = [20261210, 20261211, 20261212]
CANDIDATES = [
    "Paeoniflorigenone",
    "Baicalin",
    "luteolin",
    "quercetin",
    "kaempferol",
    "baicalein",
]
POSITIVE_CONTROL = "GIG_crystal_ligand"


def parse_box() -> dict[str, float]:
    values = {}
    for line in BOX.read_text(encoding="utf-8").splitlines():
        match = re.match(r"\s*(center_[xyz]|size_[xyz])\s*=\s*([-\d.]+)", line)
        if match:
            values[match.group(1)] = float(match.group(2))
    return values


def ligand_paths() -> dict[str, Path]:
    focused = pd.read_csv(FOCUSED_LIGANDS)
    screen = pd.read_csv(SCREEN_RESULTS)
    mapping = {
        str(row.name): Path(row.pdbqt)
        for row in focused.itertuples(index=False)
        if row.name == POSITIVE_CONTROL or row.name in CANDIDATES
    }
    for name in CANDIDATES:
        matches = screen[
            (screen["molecule_name"].str.casefold() == name.casefold())
            & (screen["status"] == "docked")
        ]
        if name not in mapping and not matches.empty:
            mapping[name] = Path(matches.iloc[0]["pdbqt"])
    missing = sorted(
        set(CANDIDATES + [POSITIVE_CONTROL]) - set(mapping)
    )
    if missing:
        raise RuntimeError(f"Docking inputs missing: {missing}")
    return mapping


def run_vina(name: str, ligand: Path, seed: int, box: dict[str, float]) -> dict:
    safe_name = re.sub(r"[^A-Za-z0-9_.-]", "_", name)
    pose_path = OUT / "poses" / f"{safe_name}_seed{seed}.pdbqt"
    command = [
        str(VINA),
        "--receptor",
        str(RECEPTOR),
        "--ligand",
        str(ligand),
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
        str(seed),
        "--cpu",
        "0",
        "--out",
        str(pose_path),
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            f"Vina failed for {name}, seed {seed}\n"
            f"stdout:\n{result.stdout}\n"
            f"stderr:\n{result.stderr}"
        )
    affinities = []
    for line in result.stdout.splitlines():
        match = re.match(
            r"^\s*(\d+)\s+(-?\d+(?:\.\d+)?)\s+(\d+(?:\.\d+)?)\s+(\d+(?:\.\d+)?)\s*$",
            line,
        )
        if match:
            affinities.append(float(match.group(2)))
    if not affinities:
        raise RuntimeError(f"No Vina modes parsed for {name}, seed {seed}")
    return {
        "name": name,
        "seed": seed,
        "best_affinity_kcal_mol": affinities[0],
        "second_affinity_kcal_mol": (
            affinities[1] if len(affinities) > 1 else None
        ),
        "n_modes": len(affinities),
        "ligand_pdbqt": str(ligand),
        "pose_pdbqt": str(pose_path),
    }


def main() -> None:
    (OUT / "poses").mkdir(parents=True, exist_ok=True)
    box = parse_box()
    rows = []
    mapping = ligand_paths()
    for name in CANDIDATES + [POSITIVE_CONTROL]:
        for seed in SEEDS:
            rows.append(run_vina(name, mapping[name], seed, box))
            print(json.dumps(rows[-1]), flush=True)
    runs = pd.DataFrame(rows)
    runs.to_csv(
        OUT / "KDR_seed_replicate_runs.csv",
        index=False,
        encoding="utf-8-sig",
    )
    by_ligand = (
        runs.groupby("name")["best_affinity_kcal_mol"]
        .agg(["mean", "std", "min", "max", "count"])
        .reset_index()
    )
    by_ligand["range"] = by_ligand["max"] - by_ligand["min"]
    by_ligand.sort_values("mean").to_csv(
        OUT / "KDR_seed_replicate_summary.csv",
        index=False,
        encoding="utf-8-sig",
    )
    summary = {
        "seeds": SEEDS,
        "exhaustiveness": 32,
        "ligands": CANDIDATES + [POSITIVE_CONTROL],
        "summary": by_ligand.to_dict(orient="records"),
        "boundary": (
            "Seed variability measures search reproducibility, not experimental "
            "binding affinity or target engagement."
        ),
    }
    (OUT / "KDR_seed_replicate_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(json.dumps({"completed_runs": len(runs), "ligands": len(by_ligand)}))


if __name__ == "__main__":
    main()
