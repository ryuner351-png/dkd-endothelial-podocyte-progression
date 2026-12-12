from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
H5 = DATA / "GSE261545_filtered_feature_bc_matrix.h5"
GLOM = DATA / "GSE261545_glom_spots.csv.gz"
RNG = np.random.default_rng(20261207)

PAIRS = [
    ("VEGFA", "KDR"),
    ("VEGFA", "FLT1"),
    ("EDN1", "EDNRA"),
    ("SEMA6A", "PLXNA2"),
    ("FGF1", "FGFR3"),
]
PODOCYTE_MARKERS = ["NPHS1", "NPHS2", "PODXL", "WT1"]
ENDOTHELIAL_MARKERS = ["PECAM1", "EMCN", "FLT1", "KDR"]
GENES = sorted(
    {gene for pair in PAIRS for gene in pair}
    | set(PODOCYTE_MARKERS)
    | set(ENDOTHELIAL_MARKERS)
)


def read_glomeruli() -> dict[str, tuple[str, str]]:
    rows = {}
    with gzip.open(GLOM, "rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            rows[row["Barcode"]] = (row["Glomeruli_ID"], row["Glom classification"])
    return rows


def within_class_corr(
    x: np.ndarray, y: np.ndarray, labels: np.ndarray, classes: list[str]
) -> float:
    x_centered = x.copy()
    y_centered = y.copy()
    for category in classes:
        mask = labels == category
        x_centered[mask] -= x_centered[mask].mean()
        y_centered[mask] -= y_centered[mask].mean()
    if np.std(x_centered) == 0 or np.std(y_centered) == 0:
        return float("nan")
    return float(np.corrcoef(x_centered, y_centered)[0, 1])


def support_components(
    values: dict[str, np.ndarray], labels: np.ndarray, classes: list[str]
) -> dict[str, float]:
    out = {}
    for ligand, receptor in PAIRS:
        excluded = {ligand, receptor}
        pod = np.mean(
            [values[gene] for gene in PODOCYTE_MARKERS if gene not in excluded],
            axis=0,
        )
        endo = np.mean(
            [values[gene] for gene in ENDOTHELIAL_MARKERS if gene not in excluded],
            axis=0,
        )
        lig_pod = within_class_corr(values[ligand], pod, labels, classes)
        rec_endo = within_class_corr(values[receptor], endo, labels, classes)
        lig_endo = within_class_corr(values[ligand], endo, labels, classes)
        rec_pod = within_class_corr(values[receptor], pod, labels, classes)
        p_to_e = min(max(lig_pod, 0), max(rec_endo, 0))
        e_to_p = min(max(lig_endo, 0), max(rec_pod, 0))
        key = f"{ligand}>{receptor}"
        out[key] = {
            "ligand_podocyte": lig_pod,
            "receptor_endothelial": rec_endo,
            "ligand_endothelial": lig_endo,
            "receptor_podocyte": rec_pod,
            "p_to_e_support": p_to_e,
            "e_to_p_support": e_to_p,
            "direction_preference": p_to_e - e_to_p,
        }
    return out


glomeruli = read_glomeruli()
with h5py.File(H5, "r") as handle:
    group = handle["matrix"]
    shape = tuple(int(value) for value in group["shape"][()])
    barcodes = [
        value.decode() if isinstance(value, bytes) else str(value)
        for value in group["barcodes"][()]
    ]
    features = [
        value.decode() if isinstance(value, bytes) else str(value)
        for value in group["features"]["name"][()]
    ]
    matrix = sparse.csc_matrix(
        (group["data"][()], group["indices"][()], group["indptr"][()]),
        shape=shape,
    )

barcode_to_index = {barcode: index for index, barcode in enumerate(barcodes)}
selected = [barcode for barcode in sorted(glomeruli) if barcode in barcode_to_index]
selected_indices = [barcode_to_index[barcode] for barcode in selected]
spot_matrix = matrix[:, selected_indices].T.tocsr()
library_size = np.asarray(spot_matrix.sum(axis=1)).ravel()
feature_to_index = {feature: index for index, feature in enumerate(features)}
missing = [gene for gene in GENES if gene not in feature_to_index]
if missing:
    raise RuntimeError(f"Missing genes in spatial matrix: {missing}")
counts = (
    spot_matrix[:, [feature_to_index[gene] for gene in GENES]]
    .toarray()
    .astype(float)
)
normalized = np.log1p(counts / np.maximum(library_size[:, None], 1) * 10000)

glomerulus_indices: dict[str, list[int]] = {}
for index, barcode in enumerate(selected):
    glomerulus_id, _ = glomeruli[barcode]
    glomerulus_indices.setdefault(glomerulus_id, []).append(index)
glomerulus_ids = sorted(glomerulus_indices)
labels = np.array(
    [
        glomeruli[selected[glomerulus_indices[glomerulus_id][0]]][1]
        for glomerulus_id in glomerulus_ids
    ]
)

values = {}
for gene_index, gene in enumerate(GENES):
    values[gene] = np.array(
        [
            normalized[glomerulus_indices[glomerulus_id], gene_index].mean()
            for glomerulus_id in glomerulus_ids
        ]
    )
classes = sorted(set(labels))
observed = support_components(values, labels, classes)

# Resample glomeruli within pathology class to preserve class composition.
# Building a (draws, glomeruli) matrix and centring each class block in one
# operation avoids thousands of repeated Python-level mean calculations.
n_boot = 2000
class_indices = {category: np.flatnonzero(labels == category) for category in classes}
block_sizes = [len(class_indices[category]) for category in classes]
sampled_indices = np.concatenate(
    [
        RNG.choice(
            class_indices[category],
            size=(n_boot, len(class_indices[category])),
            replace=True,
        )
        for category in classes
    ],
    axis=1,
)


def centered_rows(array: np.ndarray) -> np.ndarray:
    centered = array.astype(float, copy=True)
    start = 0
    for size in block_sizes:
        block = centered[:, start : start + size]
        block -= block.mean(axis=1, keepdims=True)
        start += size
    return centered


def row_corr(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    xc = centered_rows(x)
    yc = centered_rows(y)
    denominator = np.sqrt((xc * xc).sum(axis=1) * (yc * yc).sum(axis=1))
    numerator = (xc * yc).sum(axis=1)
    return np.divide(
        numerator,
        denominator,
        out=np.full_like(numerator, np.nan),
        where=denominator > 0,
    )


sampled_values = {
    gene: array[sampled_indices] for gene, array in values.items()
}
bootstrap_by_pair = {}
for ligand, receptor in PAIRS:
    excluded = {ligand, receptor}
    sampled_podocyte = np.mean(
        [
            sampled_values[gene]
            for gene in PODOCYTE_MARKERS
            if gene not in excluded
        ],
        axis=0,
    )
    sampled_endothelial = np.mean(
        [
            sampled_values[gene]
            for gene in ENDOTHELIAL_MARKERS
            if gene not in excluded
        ],
        axis=0,
    )
    lig_pod = row_corr(sampled_values[ligand], sampled_podocyte)
    rec_endo = row_corr(sampled_values[receptor], sampled_endothelial)
    lig_endo = row_corr(sampled_values[ligand], sampled_endothelial)
    rec_pod = row_corr(sampled_values[receptor], sampled_podocyte)
    p_to_e = np.minimum(np.maximum(lig_pod, 0), np.maximum(rec_endo, 0))
    e_to_p = np.minimum(np.maximum(lig_endo, 0), np.maximum(rec_pod, 0))
    bootstrap_by_pair[f"{ligand}>{receptor}"] = p_to_e - e_to_p

rows = []
for pair, metrics in observed.items():
    bootstrap = np.asarray(bootstrap_by_pair[pair])
    rows.append(
        {
            "pair": pair,
            **metrics,
            "direction_preference_bootstrap_ci_low": float(
                np.quantile(bootstrap, 0.025)
            ),
            "direction_preference_bootstrap_ci_high": float(
                np.quantile(bootstrap, 0.975)
            ),
            "bootstrap_fraction_preference_positive": float((bootstrap > 0).mean()),
        }
    )

output = pd.DataFrame(rows)
output.to_csv(
    RESULTS / "GSE261545_direction_support_ci.csv",
    index=False,
    encoding="utf-8-sig",
)
(RESULTS / "GSE261545_direction_support_ci_summary.json").write_text(
    json.dumps(
        {
            "glomeruli": len(glomerulus_ids),
            "classes": {category: int((labels == category).sum()) for category in classes},
            "bootstrap_draws": n_boot,
            "file": str(RESULTS / "GSE261545_direction_support_ci.csv"),
        },
        ensure_ascii=False,
        indent=2,
    ),
    encoding="utf-8",
)
print(output.to_string(index=False))
