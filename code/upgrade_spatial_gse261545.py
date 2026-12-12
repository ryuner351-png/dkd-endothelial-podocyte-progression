from __future__ import annotations

import gzip
import json
import csv
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.io import mmread
from scipy.optimize import nnls
from scipy.spatial.distance import cdist


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
OUT = RESULTS / "algorithm_upgrade_v2"
OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(20261210)

SC_MATRIX = DATA / "GSE131882_matrix"
SC_REFERENCE = (
    DATA / "GSE209781_extracted" / "NM01" / "NM01" / "features.tsv.gz"
)
SC_METADATA = OUT / "GSE131882_HarmonyLeiden_cell_metadata.csv"
SPATIAL_H5 = DATA / "GSE261545_filtered_feature_bc_matrix.h5"
SPATIAL_FEATURES = DATA / "GSE261545_features.tsv.gz"
POSITIONS = DATA / "GSE261545_positions.csv.gz"
GLOMERULI = DATA / "GSE261545_glom_spots.csv.gz"

SC_SAMPLES = [
    "control.s1",
    "control.s2",
    "control.s3",
    "diabetes.s1",
    "diabetes.s2",
    "diabetes.s3",
]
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
    ("VEGFA", "KDR"),
    ("VEGFA", "FLT1"),
    ("FGF1", "FGFR3"),
    ("EDN1", "EDNRA"),
    ("SEMA6A", "PLXNA2"),
]


def bh_adjust(values: np.ndarray) -> np.ndarray:
    n = len(values)
    order = np.argsort(values)
    adjusted = np.ones(n, dtype=float)
    running = 1.0
    for reverse_rank, index in enumerate(order[::-1], start=1):
        rank = n - reverse_rank + 1
        running = min(running, float(values[index]) * n / rank)
        adjusted[index] = running
    return adjusted


def read_feature_map() -> dict[str, str]:
    mapping = {}
    with gzip.open(SPATIAL_FEATURES, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                mapping[fields[0]] = fields[1]
    return mapping


def read_reference_map() -> dict[str, str]:
    mapping = {}
    with gzip.open(SC_REFERENCE, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                mapping[fields[0]] = fields[1]
    return mapping


def build_signature() -> tuple[pd.DataFrame, list[str]]:
    metadata = pd.read_csv(SC_METADATA)
    marker_genes = sorted({gene for genes in MARKERS.values() for gene in genes})
    sample_gene_lists = {
        sample: (SC_MATRIX / sample / "genes.tsv").read_text(encoding="utf-8").splitlines()
        for sample in SC_SAMPLES
    }
    common = sorted(set.intersection(*(set(values) for values in sample_gene_lists.values())))
    reference_map = read_reference_map()
    common_symbols = np.asarray([reference_map.get(gene, gene) for gene in common])
    symbol_to_common_index = {
        symbol: index for index, symbol in enumerate(common_symbols.astype(str))
    }
    available = [
        gene for gene in marker_genes if gene in symbol_to_common_index
    ]
    marker_indices = [symbol_to_common_index[gene] for gene in available]
    blocks = []
    for sample in SC_SAMPLES:
        genes = sample_gene_lists[sample]
        gene_index = {gene: index for index, gene in enumerate(genes)}
        row_indices = [gene_index[gene] for gene in common]
        with gzip.open(SC_MATRIX / sample / "matrix.mtx.gz", "rb") as handle:
            full = mmread(handle).tocsr()[row_indices, :].T.tocsr().astype(np.float32)
        total = np.asarray(full.sum(axis=1)).ravel()
        detected = np.asarray((full > 0).sum(axis=1)).ravel()
        mitochondrial = np.char.startswith(common_symbols.astype(str), "MT-")
        mito_fraction = np.divide(
            np.asarray(full[:, mitochondrial].sum(axis=1)).ravel(),
            total,
            out=np.zeros_like(total, dtype=float),
            where=total > 0,
        )
        keep = (total >= 500) & (detected >= 200) & (mito_fraction <= 0.20)
        normalized = full[keep].multiply(
            10000.0 / np.maximum(np.asarray(full[keep].sum(axis=1)).ravel(), 1.0)[:, None]
        ).tocsr()
        normalized.data = np.log1p(normalized.data)
        blocks.append(normalized[:, marker_indices].tocsr())
    matrix = sparse.vstack(blocks, format="csr")
    if matrix.shape[0] != len(metadata):
        raise RuntimeError("Single-cell metadata and matrices are misaligned")
    symbols = np.asarray([reference_map.get(gene, gene) for gene in available])
    signature_rows = []
    for cell_type in sorted(MARKERS):
        mask = metadata["cell_type_marker_only"].to_numpy() == cell_type
        if not mask.any():
            continue
        mean = np.asarray(matrix[mask].mean(axis=0)).ravel()
        signature_rows.append({"cell_type": cell_type, **dict(zip(symbols, mean))})
    signature = pd.DataFrame(signature_rows).set_index("cell_type")
    # Remove genes with no reference signal.
    signature = signature.loc[:, signature.max(axis=0) > 0]
    return signature, signature.columns.tolist()


def main() -> None:
    signature, signature_genes = build_signature()
    feature_map = read_feature_map()
    with h5py.File(SPATIAL_H5, "r") as handle:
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
    symbols = np.asarray([feature_map.get(feature, feature) for feature in features])
    symbol_to_index = {
        symbol: index for index, symbol in enumerate(symbols.astype(str))
    }
    shared_genes = [gene for gene in signature_genes if gene in symbol_to_index]
    if len(shared_genes) < 20:
        raise RuntimeError("Too few shared marker genes for spatial deconvolution")

    glomeruli = {}
    with gzip.open(GLOMERULI, "rt", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            glomeruli[row["Barcode"]] = (
                row["Glomeruli_ID"],
                row["Glom classification"],
            )
    positions = pd.read_csv(POSITIONS)
    positions = positions.set_index("barcode")
    selected = [barcode for barcode in barcodes if barcode in glomeruli]
    selected_indices = [barcodes.index(barcode) for barcode in selected]
    spot_matrix = matrix[:, selected_indices].T.tocsr()
    totals = np.asarray(spot_matrix.sum(axis=1)).ravel()
    selected_gene_indices = [symbol_to_index[gene] for gene in shared_genes]
    counts = spot_matrix[:, selected_gene_indices].toarray().astype(float)
    normalized = np.log1p(counts / np.maximum(totals[:, None], 1.0) * 10000)

    signatures = signature[shared_genes].to_numpy(float).T
    weights = []
    residuals = []
    for row in normalized:
        solution, residual = nnls(signatures, row)
        total = solution.sum()
        if total > 0:
            solution = solution / total
        weights.append(solution)
        residuals.append(residual)
    weights = np.asarray(weights)
    weight_frame = pd.DataFrame(
        weights,
        columns=signature.index.tolist(),
    )
    weight_frame.insert(0, "glomerulus_id", [glomeruli[b][0] for b in selected])
    weight_frame.insert(1, "classification", [glomeruli[b][1] for b in selected])
    weight_frame.insert(2, "barcode", selected)
    weight_frame["nnls_residual"] = residuals
    weight_frame.to_csv(
        OUT / "GSE261545_NNLS_deconvolution_weights.csv",
        index=False,
        encoding="utf-8-sig",
    )

    coords = positions.loc[selected, ["pxl_row_in_fullres", "pxl_col_in_fullres"]].to_numpy(float)
    distances = cdist(coords, coords)
    finite = distances[distances > 0]
    sigma = float(np.median(finite) * 2.0)
    spatial_weight = np.exp(-np.square(distances) / (2.0 * sigma**2))
    np.fill_diagonal(spatial_weight, 0.0)

    podocyte_weight = weights[:, signature.index.get_loc("Podocyte")]
    endothelial_weight = weights[:, signature.index.get_loc("Endothelial")]
    labels = np.asarray([glomeruli[b][1] for b in selected])
    glomerulus_ids = np.asarray([glomeruli[b][0] for b in selected])
    classes = sorted(set(labels))

    rows = []
    for ligand, receptor in PAIRS:
        if ligand not in symbol_to_index or receptor not in symbol_to_index:
            continue
        lig_counts = np.asarray(
            matrix[symbol_to_index[ligand], selected_indices].todense()
        ).ravel()
        rec_counts = np.asarray(
            matrix[symbol_to_index[receptor], selected_indices].todense()
        ).ravel()
        lig = np.log1p(lig_counts / np.maximum(totals, 1.0) * 10000)
        rec = np.log1p(rec_counts / np.maximum(totals, 1.0) * 10000)

        def pair_direction(lig_values, rec_values, pod_values, endo_values):
            a = lig_values * pod_values
            b = rec_values * endo_values
            c = lig_values * endo_values
            d = rec_values * pod_values
            p2e = a * (spatial_weight @ b)
            e2p = c * (spatial_weight @ d)
            return (p2e - e2p) / (p2e + e2p + 1e-9)

        observed_spot = pair_direction(lig, rec, podocyte_weight, endothelial_weight)
        observed_mean = float(observed_spot.mean())

        observed_glomerulus = []
        for glomerulus_id in sorted(set(glomerulus_ids)):
            mask = glomerulus_ids == glomerulus_id
            observed_glomerulus.append(
                {
                    "glomerulus_id": glomerulus_id,
                    "classification": labels[mask][0],
                    "direction_index": float(observed_spot[mask].mean()),
                    "n_spots": int(mask.sum()),
                }
            )
        observed_glomerulus = pd.DataFrame(observed_glomerulus)
        class_groups = [
            observed_glomerulus.loc[
                observed_glomerulus["classification"] == category, "direction_index"
            ].to_numpy()
            for category in classes
        ]
        kruskal = stats.kruskal(*class_groups)

        null_means = []
        class_indices = {category: np.flatnonzero(labels == category) for category in classes}
        for _ in range(1000):
            perm_lig = lig.copy()
            perm_rec = rec.copy()
            perm_pod = podocyte_weight.copy()
            perm_endo = endothelial_weight.copy()
            for category in classes:
                index = class_indices[category]
                perm_lig[index] = RNG.permutation(perm_lig[index])
                perm_rec[index] = RNG.permutation(perm_rec[index])
                perm_pod[index] = RNG.permutation(perm_pod[index])
                perm_endo[index] = RNG.permutation(perm_endo[index])
            null_means.append(
                float(
                    pair_direction(
                        perm_lig,
                        perm_rec,
                        perm_pod,
                        perm_endo,
                    ).mean()
                )
            )
        null_means = np.asarray(null_means)
        p_perm = (np.sum(np.abs(null_means) >= abs(observed_mean) - 1e-12) + 1) / (
            len(null_means) + 1
        )
        rows.append(
            {
                "pair": f"{ligand}>{receptor}",
                "ligand": ligand,
                "receptor": receptor,
                "direction_index": observed_mean,
                "null_mean": float(null_means.mean()),
                "null_sd": float(null_means.std(ddof=1)),
                "p_spatial_perm": float(p_perm),
                "kruskal_statistic": float(kruskal.statistic),
                "kruskal_p": float(kruskal.pvalue),
                **{
                    f"mean_{category}": float(
                        observed_glomerulus.loc[
                            observed_glomerulus["classification"] == category,
                            "direction_index",
                        ].mean()
                    )
                    for category in classes
                },
                "n_glomeruli": len(observed_glomerulus),
                "sigma_pixels": sigma,
                "shared_signature_genes": len(shared_genes),
            }
        )
    results = pd.DataFrame(rows)
    results["fdr_kruskal"] = bh_adjust(results["kruskal_p"].to_numpy())
    results["fdr_spatial_perm"] = bh_adjust(results["p_spatial_perm"].to_numpy())
    results.to_csv(
        OUT / "GSE261545_distance_aware_NNLS_direction.csv",
        index=False,
        encoding="utf-8-sig",
    )
    summary = {
        "method": [
            "Reference-based non-negative least-squares deconvolution using GSE131882 marker-only Harmony/Leiden cell types.",
            "Gaussian distance kernel with sigma equal to twice the median nearest-neighbor distance.",
            "Spatial null generated by 1,000 within-pathology permutations of ligand, receptor and deconvolved cell weights.",
            "Glomerulus-level Kruskal-Wallis tests use deconvolved distance-aware direction scores.",
        ],
        "spots": len(selected),
        "glomeruli": len(set(glomerulus_ids)),
        "sigma_pixels": sigma,
        "mean_nnls_residual": float(np.mean(residuals)),
        "results": results.to_dict(orient="records"),
    }
    (OUT / "GSE261545_spatial_upgrade_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "spots": len(selected),
                "glomeruli": len(set(glomerulus_ids)),
                "sigma": sigma,
                "pairs": len(results),
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
