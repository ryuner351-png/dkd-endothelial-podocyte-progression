from __future__ import annotations

import csv
import gzip
import json
import os
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from sklearn.cluster import MiniBatchKMeans
from sklearn.decomposition import TruncatedSVD


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
ARCHIVE_DIR = DATA / "GSE209781"
EXTRACT_DIR = DATA / "GSE209781_extracted"
RESULTS.mkdir(parents=True, exist_ok=True)
EXTRACT_DIR.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(20261207)
N_CLUSTERS = 50

SAMPLE_ARCHIVES = [
    ("NM01", "Control", "GSE209781_NM01.tar.gz"),
    ("NM02", "Control", "GSE209781_NM02.tar.gz"),
    ("NM03", "Control", "GSE209781_NM03.tar.gz"),
    ("DKD01", "DKD", "GSE209781_DKD01.tar.gz"),
    ("DKD02", "DKD", "GSE209781_DKD02.tar.gz"),
    ("DKD03", "DKD", "GSE209781_DKD03.tar.gz"),
]
EXPECTED_ARCHIVE_BYTES = {
    "GSE209781_NM01.tar.gz": 194653771,
    "GSE209781_NM02.tar.gz": 130326118,
    "GSE209781_NM03.tar.gz": 168451906,
    "GSE209781_DKD01.tar.gz": 192169625,
    "GSE209781_DKD02.tar.gz": 179619210,
    "GSE209781_DKD03.tar.gz": 130514327,
}

MARKERS = {
    "Podocyte": ["NPHS1", "NPHS2", "PODXL", "WT1", "PLA2R1"],
    "Endothelial": ["PECAM1", "EMCN", "KDR", "FLT1", "EGFL7"],
    "Mesangial": ["PDGFRB", "ACTA2", "ITGA8", "TAGLN"],
    "ProximalTubule": ["LRP2", "SLC34A1", "CUBN", "GPX3"],
    "LoopOfHenle": ["UMOD", "SLC12A1"],
    "DistalTubule": ["SLC12A3", "EGF"],
    "CollectingDuct": ["AQP2", "SCNN1G", "KRT7"],
    "Immune": ["PTPRC", "CD68", "LYZ", "CD3D", "MS4A1"],
    "Fibroblast": ["COL1A1", "COL3A1", "DCN", "LUM", "PDGFRA"],
}
PAIRS = [
    ("VEGFA", "KDR", "P->E"),
    ("EDN1", "EDNRA", "P->E"),
    ("SEMA6A", "PLXNA2", "unknown"),
]


def safe_extract(archive: Path, destination: Path) -> None:
    destination = destination.resolve()
    with tarfile.open(archive, "r:gz") as tar:
        for member in tar.getmembers():
            target = (destination / member.name).resolve()
            if destination not in target.parents and target != destination:
                raise RuntimeError(f"Unsafe tar member: {member.name}")
        tar.extractall(destination, filter="data")


def archive_path(archive_name: str) -> Path:
    """Support both the active downloader layout and the legacy sample layout."""
    candidates = [DATA / archive_name, ARCHIVE_DIR / archive_name]
    for candidate in candidates:
        if candidate.exists():
            return candidate
    return candidates[0]


def find_10x_files(root: Path) -> tuple[Path, Path, Path]:
    def prefer_filtered(patterns: tuple[str, ...]) -> Path | None:
        matches = []
        for pattern in patterns:
            matches.extend(root.rglob(pattern))
        matches = sorted(set(matches))
        if not matches:
            return None
        filtered = [path for path in matches if "filtered" in str(path).lower()]
        return filtered[0] if filtered else matches[0]

    matrix = prefer_filtered(("matrix.mtx.gz", "matrix.mtx"))
    barcodes = prefer_filtered(("barcodes.tsv.gz", "barcodes.tsv"))
    features = prefer_filtered(("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"))
    if not matrix or not barcodes or not features:
        raise FileNotFoundError(f"10x matrix files missing under {root}")
    return matrix, barcodes, features


def read_text(path: Path) -> list[str]:
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        return [line.rstrip("\n") for line in handle if line.rstrip("\n")]


def open_matrix(path: Path):
    if path.name.endswith(".gz"):
        return gzip.open(path, "rb")
    return path.open("rb")


matrices = []
cell_records = []
feature_names: list[str] | None = None

for sample, group, archive_name in SAMPLE_ARCHIVES:
    archive = archive_path(archive_name)
    expected_size = EXPECTED_ARCHIVE_BYTES[archive_name]
    if not archive.exists() or archive.stat().st_size != expected_size:
        print(f"SKIP incomplete archive: {archive_name} size={archive.stat().st_size if archive.exists() else 0}")
        continue
    sample_dir = EXTRACT_DIR / sample
    marker_file = sample_dir / ".extracted"
    if not marker_file.exists():
        sample_dir.mkdir(parents=True, exist_ok=True)
        safe_extract(archive, sample_dir)
        marker_file.write_text("ok", encoding="utf-8")
    matrix_path, barcode_path, feature_path = find_10x_files(sample_dir)
    barcodes = read_text(barcode_path)
    features = read_text(feature_path)
    symbols = [line.split("\t")[1] for line in features]
    if feature_names is None:
        feature_names = symbols
    elif feature_names != symbols:
        raise RuntimeError(f"Feature mismatch in {sample}")
    with open_matrix(matrix_path) as handle:
        mat = mmread(handle).tocsr()
    if mat.shape[0] != len(features):
        raise ValueError(f"Matrix rows do not match features for {sample}")
    cell_matrix = mat.T.tocsr().astype(np.float32)
    matrices.append((sample, group, cell_matrix, barcodes))
    print(f"loaded {sample}: cells={cell_matrix.shape[0]} genes={cell_matrix.shape[1]}")

if len(matrices) < 2:
    raise RuntimeError("Fewer than two complete GSE209781 samples are available")

genes = np.asarray(feature_names)
gene_to_idx = {gene: idx for idx, gene in enumerate(genes)}
mt_mask = np.char.startswith(genes.astype(str), "MT-")
podocyte_rescue_markers = ["NPHS1", "NPHS2", "WT1", "PLA2R1"]
podocyte_rescue_indices = [
    gene_to_idx[gene] for gene in podocyte_rescue_markers if gene in gene_to_idx
]
filtered = []
for sample, group, mat, barcodes in matrices:
    total = np.asarray(mat.sum(axis=1)).ravel()
    detected = np.asarray((mat > 0).sum(axis=1)).ravel()
    mt_counts = np.asarray(mat[:, mt_mask].sum(axis=1)).ravel()
    mt_fraction = np.divide(mt_counts, total, out=np.zeros_like(mt_counts), where=total > 0)
    keep = (total >= 500) & (detected >= 200) & (mt_fraction <= 0.20)
    kept = mat[keep].tocsr()
    normalized = kept.multiply(10000.0 / np.maximum(np.asarray(kept.sum(axis=1)).ravel(), 1.0)[:, None])
    normalized = normalized.tocsr()
    normalized.data = np.log1p(normalized.data)
    # Podocytes are rare in these whole-kidney libraries and do not reliably
    # form a de novo cluster. Require at least two independent canonical
    # podocyte markers before rescuing such cells from their nearest cluster.
    rescue = (
        np.asarray(
            (normalized[:, podocyte_rescue_indices] > 0).sum(axis=1)
        ).ravel()
        >= 2
    )
    filtered.append(
        (sample, group, normalized, np.asarray(barcodes)[keep], rescue)
    )
    print(
        f"qc {sample}: kept={int(keep.sum())}/{len(keep)} "
        f"podocyte_rescue={int(rescue.sum())}"
    )

combined = sparse.vstack([item[2] for item in filtered], format="csr")
gene_mean = np.asarray(combined.mean(axis=0)).ravel()
gene_sq_mean = np.asarray(combined.multiply(combined).mean(axis=0)).ravel()
gene_var = gene_sq_mean - gene_mean**2
exclude = np.char.startswith(genes.astype(str), "MT-") | np.char.startswith(
    genes.astype(str), "RPL"
) | np.char.startswith(genes.astype(str), "RPS")
gene_var[exclude] = -1
hvg_idx = np.argpartition(gene_var, -2000)[-2000:]
hvg_idx = hvg_idx[np.argsort(gene_var[hvg_idx])[::-1]]

svd = TruncatedSVD(n_components=30, random_state=20261207)
components = svd.fit_transform(combined[:, hvg_idx])
print(f"svd explained variance={svd.explained_variance_ratio_.sum():.4f}")
clusterer = MiniBatchKMeans(
    n_clusters=N_CLUSTERS,
    batch_size=4096,
    n_init=5,
    random_state=20261207,
)
clusters = clusterer.fit_predict(components)

cluster_counts = np.bincount(clusters, minlength=N_CLUSTERS).astype(float)
onehot = sparse.csr_matrix(
    (np.ones(len(clusters)), (clusters, np.arange(len(clusters)))),
    shape=(N_CLUSTERS, len(clusters)),
)
cluster_means = (onehot @ combined).toarray() / np.maximum(cluster_counts[:, None], 1)

cluster_labels = {}
cluster_score_rows = []
for cluster in range(N_CLUSTERS):
    scores = {}
    for cell_type, marker_genes in MARKERS.items():
        indices = [gene_to_idx[gene] for gene in marker_genes if gene in gene_to_idx]
        scores[cell_type] = (
            float(cluster_means[cluster, indices].mean()) if indices else float("-inf")
        )
    cluster_labels[cluster] = max(scores, key=scores.get)
    cluster_score_rows.append(
        {
            "cluster": cluster,
            "n_cells": int(cluster_counts[cluster]),
            **{f"mean_{cell_type}": value for cell_type, value in scores.items()},
            "assigned_type": cluster_labels[cluster],
        }
    )

pd.DataFrame(cluster_score_rows).to_csv(
    RESULTS / "GSE209781_cluster_marker_scores.csv",
    index=False,
    encoding="utf-8-sig",
)

sample_names = []
sample_groups = []
cell_types = []
offset = 0
for sample, group, mat, barcodes, rescue in filtered:
    n = mat.shape[0]
    labels = np.array([cluster_labels[int(c)] for c in clusters[offset : offset + n]])
    labels[rescue] = "Podocyte"
    sample_names.extend([sample] * n)
    sample_groups.extend([group] * n)
    cell_types.extend(labels.tolist())
    offset += n

cell_meta = pd.DataFrame(
    {
        "sample": sample_names,
        "group": sample_groups,
        "cluster": clusters,
        "cell_type": cell_types,
    }
)

composition = (
    cell_meta.groupby(["sample", "group", "cell_type"]).size().rename("n").reset_index()
)
composition["total"] = composition.groupby("sample")["n"].transform("sum")
composition["proportion"] = composition["n"] / composition["total"]
composition.to_csv(RESULTS / "GSE209781_cell_composition.csv", index=False, encoding="utf-8-sig")

pair_rows = []
offset = 0
for sample, group, mat, barcodes, rescue in filtered:
    n = mat.shape[0]
    labels = np.asarray(cell_types[offset : offset + n])
    pod_mask = labels == "Podocyte"
    ec_mask = labels == "Endothelial"
    row = {"sample": sample, "group": group, "n_cells": n, "n_podocyte": int(pod_mask.sum()), "n_endothelial": int(ec_mask.sum())}
    for ligand, receptor, expected_direction in PAIRS:
        if ligand not in gene_to_idx or receptor not in gene_to_idx:
            continue
        lig = np.asarray(mat[:, gene_to_idx[ligand]].todense()).ravel()
        rec = np.asarray(mat[:, gene_to_idx[receptor]].todense()).ravel()
        has_both_compartments = bool(pod_mask.any() and ec_mask.any())
        pod_lig = float(lig[pod_mask].mean()) if pod_mask.any() else np.nan
        pod_rec = float(rec[pod_mask].mean()) if pod_mask.any() else np.nan
        ec_lig = float(lig[ec_mask].mean()) if ec_mask.any() else np.nan
        ec_rec = float(rec[ec_mask].mean()) if ec_mask.any() else np.nan
        if has_both_compartments:
            forward = pod_lig * ec_rec
            reverse = ec_lig * pod_rec
            d = (forward - reverse) / (forward + reverse + 1e-9)
        else:
            d = np.nan
        row[f"{ligand}_{receptor}_ligand_podocyte"] = pod_lig
        row[f"{ligand}_{receptor}_receptor_endothelial"] = ec_rec
        row[f"{ligand}_{receptor}_ligand_endothelial"] = ec_lig
        row[f"{ligand}_{receptor}_receptor_podocyte"] = pod_rec
        row[f"{ligand}_{receptor}_direction_index"] = d
        row[f"{ligand}_{receptor}_direction_defined"] = has_both_compartments
    pair_rows.append(row)
    offset += n

pair_df = pd.DataFrame(pair_rows)
pair_df.to_csv(RESULTS / "GSE209781_direction_indices.csv", index=False, encoding="utf-8-sig")

# Donor-level group summaries are descriptive. With three donors per group,
# inference at an arbitrary alpha level would be unstable and is not used.
direction_summary_rows = []
for column in [name for name in pair_df.columns if name.endswith("_direction_index")]:
    control = pair_df.loc[pair_df["group"] == "Control", column].dropna().to_numpy()
    dkd = pair_df.loc[pair_df["group"] == "DKD", column].dropna().to_numpy()
    if not len(control) or not len(dkd):
        continue
    observed = float(dkd.mean() - control.mean())
    bootstrap = []
    for _ in range(5000):
        draw_control = RNG.choice(control, size=len(control), replace=True)
        draw_dkd = RNG.choice(dkd, size=len(dkd), replace=True)
        bootstrap.append(float(draw_dkd.mean() - draw_control.mean()))
    ci_low, ci_high = np.quantile(bootstrap, [0.025, 0.975])
    direction_summary_rows.append(
        {
            "direction_metric": column,
            "n_control": int(len(control)),
            "n_dkd": int(len(dkd)),
            "control_mean": float(control.mean()),
            "dkd_mean": float(dkd.mean()),
            "difference_dkd_minus_control": observed,
            "bootstrap_ci_low": float(ci_low),
            "bootstrap_ci_high": float(ci_high),
        }
    )
direction_summary = pd.DataFrame(direction_summary_rows)
direction_summary.to_csv(
    RESULTS / "GSE209781_direction_group_summary.csv",
    index=False,
    encoding="utf-8-sig",
)

summary = {
    "samples": [item[0] for item in filtered],
    "groups": {name: [item[1] for item in filtered].count(name) for name in ("Control", "DKD")},
    "cells_after_qc": int(len(cell_meta)),
    "cluster_labels": {str(k): v for k, v in sorted(cluster_labels.items())},
    "composition_file": str(RESULTS / "GSE209781_cell_composition.csv"),
    "direction_file": str(RESULTS / "GSE209781_direction_indices.csv"),
    "direction_group_summary_file": str(RESULTS / "GSE209781_direction_group_summary.csv"),
}
(RESULTS / "GSE209781_summary.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
)
print(json.dumps(summary, ensure_ascii=False, indent=2))
