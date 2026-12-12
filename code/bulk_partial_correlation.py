from __future__ import annotations

import gzip
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
RNG = np.random.default_rng(20261207)
STAGES = {"Control": 0, "Early_DN": 1, "Advanced_DN": 2}
PODOCYTE_MARKERS = ["NPHS1", "NPHS2", "PODXL", "WT1"]
ENDOTHELIAL_MARKERS = ["PECAM1", "EMCN", "FLT1", "KDR"]


def read_sample(path: Path) -> dict[str, float]:
    values = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        handle.readline()
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                continue
            try:
                values[fields[0]] = float(fields[1])
            except ValueError:
                continue
    return values


def group_from_name(name: str) -> str:
    code = name.split("_", 1)[1].split(".", 1)[0]
    if code.startswith("A"):
        return "Advanced_DN"
    if code.startswith("B"):
        return "Early_DN"
    return "Control"


def residualize(target: np.ndarray, covariates: np.ndarray) -> np.ndarray:
    design = np.column_stack([np.ones(len(target)), covariates])
    beta = np.linalg.lstsq(design, target, rcond=None)[0]
    return target - design @ beta


def partial_corr(values: np.ndarray, stage: np.ndarray, covariates: np.ndarray) -> float:
    y_resid = residualize(values, covariates)
    x_resid = residualize(stage, covariates)
    denom = np.linalg.norm(y_resid) * np.linalg.norm(x_resid)
    if denom == 0:
        return float("nan")
    return float(y_resid @ x_resid / denom)


samples = []
for path in sorted((DATA / "GSE142025_samples").glob("*.txt.gz")):
    try:
        samples.append(
            {
                "group": group_from_name(path.name),
                "values": read_sample(path),
            }
        )
    except Exception:
        continue
samples.sort(key=lambda row: (STAGES[row["group"]], sorted(row["values"])[0]))

stage = np.array([STAGES[row["group"]] for row in samples], dtype=float)

cross = pd.read_csv(RESULTS / "omnipath_cross_screen.csv")
selected = cross[
    cross["pair"].isin(["VEGFA>KDR", "EDN1>EDNRA", "SEMA6A>PLXNA2", "VEGFA>FLT1"])
]
candidates = pd.concat([selected, cross.head(25)]).drop_duplicates("pair")

rows = []
for _, candidate in candidates.iterrows():
    ligand = candidate["ligand"]
    receptor = candidate["receptor"]
    if not all(
        ligand in row["values"] and receptor in row["values"] for row in samples
    ):
        continue
    values = np.array(
        [
            (row["values"][ligand] + row["values"][receptor]) / 2.0
            for row in samples
        ]
    )
    podocyte_genes = [
        gene for gene in PODOCYTE_MARKERS if gene not in {ligand, receptor}
    ]
    endothelial_genes = [
        gene for gene in ENDOTHELIAL_MARKERS if gene not in {ligand, receptor}
    ]
    podocyte = np.array(
        [
            np.mean([row["values"][gene] for gene in podocyte_genes])
            for row in samples
        ]
    )
    endothelial = np.array(
        [
            np.mean([row["values"][gene] for gene in endothelial_genes])
            for row in samples
        ]
    )
    program_covariates = np.column_stack([podocyte, endothelial])
    raw_r = partial_corr(values, stage, np.empty((len(stage), 0)))
    adjusted_r = partial_corr(values, stage, program_covariates)
    adjusted_stage = residualize(stage, program_covariates)
    adjusted_values = residualize(values, program_covariates)
    hits = 0
    for _ in range(5000):
        permuted = RNG.permutation(adjusted_stage)
        denom = np.linalg.norm(adjusted_values) * np.linalg.norm(permuted)
        stat = adjusted_values @ permuted / denom if denom else 0.0
        if abs(stat) >= abs(adjusted_r) - 1e-12:
            hits += 1
    p_perm = (hits + 1) / 5001
    rows.append(
        {
            "pair": f"{ligand}>{receptor}",
            "raw_stage_corr": raw_r,
            "adjusted_stage_corr": adjusted_r,
            "p_perm_adjusted": p_perm,
            "n": len(samples),
            "podocyte_program_genes": ";".join(podocyte_genes),
            "endothelial_program_genes": ";".join(endothelial_genes),
        }
    )

rows.sort(key=lambda row: abs(row["adjusted_stage_corr"]), reverse=True)
output = pd.DataFrame(rows)
output.to_csv(RESULTS / "GSE142025_partial_correlations.csv", index=False, encoding="utf-8-sig")
summary = {
    "covariates": [
        "pair-specific leave-target-out podocyte program",
        "pair-specific leave-target-out endothelial program",
    ],
    "n": len(samples),
    "results": output[
        ["pair", "raw_stage_corr", "adjusted_stage_corr", "p_perm_adjusted"]
    ].to_dict(orient="records"),
}
(RESULTS / "GSE142025_partial_correlations.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
)
print(json.dumps(summary, ensure_ascii=False, indent=2))
