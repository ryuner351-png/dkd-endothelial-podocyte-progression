from __future__ import annotations

import gzip
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "GSE307817_extracted"
RESULTS = ROOT / "results"
RNG = np.random.default_rng(20261208)

PAIRS = {
    "VEGFA>KDR": ("VEGFA", "KDR"),
    "VEGFA>FLT1": ("VEGFA", "FLT1"),
    "EDN1>EDNRA": ("EDN1", "EDNRA"),
    "SEMA6A>PLXNA2": ("SEMA6A", "PLXNA2"),
    "FGF1>FGFR3": ("FGF1", "FGFR3"),
}
PODOCYTE_MARKERS = ["NPHS1", "NPHS2", "PODXL", "WT1"]
ENDOTHELIAL_MARKERS = ["PECAM1", "EMCN", "KDR", "FLT4"]
SELECTED_GENES = sorted(
    {gene for pair in PAIRS.values() for gene in pair}
    | set(PODOCYTE_MARKERS)
    | set(ENDOTHELIAL_MARKERS)
)
DKD_SAMPLE_TOKENS = ("_IU94", "_IU92", "_IU98", "_IU103")


def read_lines(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        return [line.rstrip("\n") for line in handle if line.rstrip("\n")]


def corr(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def bh_adjust(pvalues: list[float]) -> list[float]:
    values = np.asarray(pvalues, dtype=float)
    order = np.argsort(values)
    adjusted = np.ones(len(values), dtype=float)
    running = 1.0
    for reverse_rank, index in enumerate(order[::-1], start=1):
        rank = len(values) - reverse_rank + 1
        running = min(running, values[index] * len(values) / rank)
        adjusted[index] = running
    return adjusted.tolist()


sample_files = {}
for matrix_path in sorted(DATA.glob("*_matrix.mtx.gz")):
    sample_name = matrix_path.name.removesuffix("_matrix.mtx.gz")
    sample_files[sample_name] = {
        "matrix": matrix_path,
        "features": DATA / f"{sample_name}_features.tsv.gz",
        "barcodes": DATA / f"{sample_name}_barcodes.tsv.gz",
        "positions": DATA / f"{sample_name}_tissue_positions.csv.gz",
    }

sample_rows = []
spot_frames = []
for sample_name, paths in sample_files.items():
    features = read_lines(paths["features"]).__iter__()
    feature_names = [line.split("\t")[1].strip() for line in features]
    barcodes = read_lines(paths["barcodes"])
    feature_to_index = {gene: index for index, gene in enumerate(feature_names)}
    available_genes = [gene for gene in SELECTED_GENES if gene in feature_to_index]
    with gzip.open(paths["matrix"], "rb") as handle:
        matrix = mmread(handle).tocsr()
    if matrix.shape[0] != len(feature_names):
        raise RuntimeError(f"Feature mismatch in {sample_name}: {matrix.shape}")
    if matrix.shape[1] != len(barcodes):
        raise RuntimeError(f"Barcode mismatch in {sample_name}: {matrix.shape}")

    total_counts = np.asarray(matrix.sum(axis=0)).ravel()
    selected = matrix[[feature_to_index[gene] for gene in available_genes], :].T.tocsr().astype(float)
    normalized = selected.multiply(
        10000.0 / np.maximum(total_counts, 1.0)[:, None]
    ).tocsr()
    normalized.data = np.log1p(normalized.data)
    gene_position = {gene: index for index, gene in enumerate(available_genes)}

    podocyte = np.asarray(
        normalized[
            :,
            [gene_position[gene] for gene in PODOCYTE_MARKERS if gene in gene_position],
        ].mean(axis=1)
    ).ravel()
    endothelial = np.asarray(
        normalized[
            :,
            [gene_position[gene] for gene in ENDOTHELIAL_MARKERS if gene in gene_position],
        ].mean(axis=1)
    ).ravel()
    # The source paper reports 264 glomeruli among 22,052 FFPE spots (~1.2%).
    threshold = float(np.quantile(podocyte, 0.988))
    glomerular_mask = podocyte >= threshold
    if glomerular_mask.sum() < 10:
        glomerular_mask = np.zeros(len(barcodes), dtype=bool)
        glomerular_mask[np.argsort(podocyte)[-10:]] = True

    group = "DKD" if any(token in sample_name for token in DKD_SAMPLE_TOKENS) else "Reference"
    donor_prefix = sample_name.split("_", 1)[1] if "_" in sample_name else sample_name
    row = {
        "sample": sample_name,
        "sample_accession": sample_name.split("_", 1)[0],
        "donor_prefix": donor_prefix,
        "group": group,
        "n_spots": len(barcodes),
        "n_glomerular_like_spots": int(glomerular_mask.sum()),
        "median_total_counts": float(np.median(total_counts)),
        "podocyte_threshold": threshold,
        "podocyte_program": float(podocyte[glomerular_mask].mean()),
        "endothelial_program": float(endothelial[glomerular_mask].mean()),
    }
    for pair, (ligand, receptor) in PAIRS.items():
        if ligand not in gene_position or receptor not in gene_position:
            continue
        ligand_values = np.asarray(normalized[:, gene_position[ligand]].todense()).ravel()
        receptor_values = np.asarray(normalized[:, gene_position[receptor]].todense()).ravel()
        excluded = {ligand, receptor}
        pair_podocyte = np.asarray(
            normalized[
                :,
                [
                    gene_position[gene]
                    for gene in PODOCYTE_MARKERS
                    if gene not in excluded and gene in gene_position
                ],
            ].mean(axis=1)
        ).ravel()
        pair_endothelial = np.asarray(
            normalized[
                :,
                [
                    gene_position[gene]
                    for gene in ENDOTHELIAL_MARKERS
                    if gene not in excluded and gene in gene_position
                ],
            ].mean(axis=1)
        ).ravel()
        pair_values = (ligand_values + receptor_values) / 2.0
        mask = glomerular_mask
        lig_pod = corr(ligand_values[mask], pair_podocyte[mask])
        rec_endo = corr(receptor_values[mask], pair_endothelial[mask])
        lig_endo = corr(ligand_values[mask], pair_endothelial[mask])
        rec_pod = corr(receptor_values[mask], pair_podocyte[mask])
        p_to_e = min(max(lig_pod, 0), max(rec_endo, 0))
        e_to_p = min(max(lig_endo, 0), max(rec_pod, 0))
        key = pair.replace(">", "_")
        row[f"{key}_pair_score"] = float(pair_values[mask].mean())
        row[f"{key}_coexpression_fraction"] = float(
            ((ligand_values[mask] > 0) & (receptor_values[mask] > 0)).mean()
        )
        row[f"{key}_p_to_e_support"] = p_to_e
        row[f"{key}_e_to_p_support"] = e_to_p
        row[f"{key}_direction_preference"] = p_to_e - e_to_p
    sample_rows.append(row)
    spot_frames.append(
        pd.DataFrame(
            {
                "sample": sample_name,
                "group": group,
                "donor_prefix": donor_prefix,
                "barcode": np.asarray(barcodes)[glomerular_mask],
                "podocyte_program": podocyte[glomerular_mask],
                "endothelial_program": endothelial[glomerular_mask],
            }
        )
    )
    print(
        f"{sample_name}: group={group} spots={len(barcodes)} "
        f"glomerular_like={int(glomerular_mask.sum())}"
    )

samples = pd.DataFrame(sample_rows)
samples.to_csv(
    RESULTS / "GSE307817_sample_metrics.csv", index=False, encoding="utf-8-sig"
)
pd.concat(spot_frames, ignore_index=True).to_csv(
    RESULTS / "GSE307817_glomerular_like_spots.csv",
    index=False,
    encoding="utf-8-sig",
)

summary_rows = []
metric_columns = [
    column
    for column in samples.columns
    if any(
        column.endswith(suffix)
        for suffix in (
            "_pair_score",
            "_coexpression_fraction",
            "_p_to_e_support",
            "_e_to_p_support",
            "_direction_preference",
        )
    )
] + ["podocyte_program", "endothelial_program"]

for metric in metric_columns:
    reference = samples.loc[samples["group"] == "Reference", metric].dropna().to_numpy()
    disease = samples.loc[samples["group"] == "DKD", metric].dropna().to_numpy()
    if len(reference) < 3 or len(disease) < 3:
        continue
    observed = float(disease.mean() - reference.mean())
    bootstrap = []
    for _ in range(5000):
        draw_reference = RNG.choice(reference, len(reference), replace=True)
        draw_disease = RNG.choice(disease, len(disease), replace=True)
        bootstrap.append(float(draw_disease.mean() - draw_reference.mean()))
    ci_low, ci_high = np.quantile(bootstrap, [0.025, 0.975])
    combined = np.concatenate([reference, disease])
    n_exact_combinations = 0
    n_upper_tail = 0
    n_lower_tail = 0
    for disease_indices in itertools.combinations(
        range(len(combined)),
        len(disease),
    ):
        disease_set = set(disease_indices)
        permuted_disease = np.asarray(
            [
                value
                for index, value in enumerate(combined)
                if index in disease_set
            ]
        )
        permuted_reference = np.asarray(
            [
                value
                for index, value in enumerate(combined)
                if index not in disease_set
            ]
        )
        permuted_difference = (
            permuted_disease.mean() - permuted_reference.mean()
        )
        n_exact_combinations += 1
        if permuted_difference >= observed - 1e-12:
            n_upper_tail += 1
        if permuted_difference <= observed + 1e-12:
            n_lower_tail += 1
    exact_two_sided_p = min(
        1.0,
        2.0 * min(n_upper_tail, n_lower_tail) / n_exact_combinations,
    )
    summary_rows.append(
        {
            "metric": metric,
            "n_reference_slices": len(reference),
            "n_dkd_slices": len(disease),
            "reference_mean": float(reference.mean()),
            "dkd_mean": float(disease.mean()),
            "difference_dkd_minus_reference": observed,
            "bootstrap_ci_low": float(ci_low),
            "bootstrap_ci_high": float(ci_high),
            "n_exact_combinations": n_exact_combinations,
            "n_upper_tail_assignments": n_upper_tail,
            "n_lower_tail_assignments": n_lower_tail,
            "p_perm_slice": exact_two_sided_p,
            "test_method": (
                "exact two-sided complete slice-label enumeration "
                "(2 x smaller tail / all assignments)"
            ),
        }
    )

summary = pd.DataFrame(summary_rows)
if not summary.empty:
    summary["fdr_slice"] = bh_adjust(summary["p_perm_slice"].tolist())
summary.to_csv(
    RESULTS / "GSE307817_group_summary.csv", index=False, encoding="utf-8-sig"
)

output_summary = {
    "samples": len(samples),
    "reference_slices": int((samples["group"] == "Reference").sum()),
    "dkd_slices": int((samples["group"] == "DKD").sum()),
    "glomerular_like_spots": int(samples["n_glomerular_like_spots"].sum()),
    "sample_metrics_file": str(RESULTS / "GSE307817_sample_metrics.csv"),
    "spot_file": str(RESULTS / "GSE307817_glomerular_like_spots.csv"),
    "group_summary_file": str(RESULTS / "GSE307817_group_summary.csv"),
    "slice_permutation_method": (
        "Exact two-sided enumeration of every unique DKD/reference slice-label "
        "assignment: C(12,4)=495 for complete metrics, with fewer assignments "
        "when a metric is missing in a slice."
    ),
    "inference_note": (
        "Glomerular-like spots are selected by the top 1.2% podocyte-marker score "
        "within each slice because pathologist spot annotations are not included "
        "in the raw GEO archive. All DKD FFPE samples are biopsies whereas the "
        "reference FFPE samples are nephrectomies, so disease-group contrasts are "
        "confounded with tissue procurement and are exploratory only. Spots and "
        "slices are not treated as independent patients."
    ),
}
(RESULTS / "GSE307817_summary.json").write_text(
    json.dumps(output_summary, ensure_ascii=False, indent=2), encoding="utf-8"
)
print(json.dumps(output_summary, ensure_ascii=False, indent=2))
