from __future__ import annotations

import gzip
import json
import re
import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
RNG = np.random.default_rng(20261207)

DATASETS = {
    "GSE30528": {
        "matrix": DATA / "GSE30528_series_matrix.txt.gz",
        "annotation": DATA
        / "annotation_packages"
        / "hgu133a2.db"
        / "inst"
        / "extdata"
        / "hgu133a2.sqlite",
    },
    "GSE30529": {
        "matrix": DATA / "GSE30529_series_matrix.txt.gz",
        "annotation": DATA
        / "annotation_packages"
        / "hgu133a2.db"
        / "inst"
        / "extdata"
        / "hgu133a2.sqlite",
    },
    "GSE96804": {
        "matrix": DATA / "GSE96804_series_matrix.txt.gz",
        "annotation": DATA
        / "annotation_packages"
        / "hta20transcriptcluster.db"
        / "inst"
        / "extdata"
        / "hta20transcriptcluster.sqlite",
    },
}
PAIRS = {
    "VEGFA>KDR": ("VEGFA", "KDR"),
    "VEGFA>FLT1": ("VEGFA", "FLT1"),
    "EDN1>EDNRA": ("EDN1", "EDNRA"),
    "SEMA6A>PLXNA2": ("SEMA6A", "PLXNA2"),
    "FGF1>FGFR3": ("FGF1", "FGFR3"),
}
PODOCYTE_MARKERS = ["NPHS1", "NPHS2", "PODXL", "WT1"]
ENDOTHELIAL_MARKERS = ["PECAM1", "EMCN", "FLT1", "KDR"]
GENES = sorted(
    {gene for pair in PAIRS.values() for gene in pair}
    | set(PODOCYTE_MARKERS)
    | set(ENDOTHELIAL_MARKERS)
)
GENE_TO_ENTREZ = {
    "EDN1": "1906",
    "EDNRA": "1909",
    "EMCN": "51705",
    "FGF1": "2246",
    "FGFR3": "2261",
    "FLT1": "2321",
    "KDR": "3791",
    "NPHS1": "4868",
    "NPHS2": "7827",
    "PECAM1": "5175",
    "PLXNA2": "5362",
    "PODXL": "5420",
    "SEMA6A": "57556",
    "VEGFA": "7422",
    "WT1": "7490",
}


def parse_series_metadata(path: Path) -> dict[str, dict[str, str]]:
    fields: dict[str, list[str]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            key, *raw_values = line.rstrip("\n").split("\t")
            values = [value.strip().strip('"') for value in raw_values]
            fields[key] = values
    accessions = fields.get("!Sample_geo_accession", [])
    metadata = {}
    for index, accession in enumerate(accessions):
        text = []
        for key, values in fields.items():
            if index < len(values):
                text.append(f"{key}={values[index]}")
        metadata[accession] = {"text": " | ".join(text)}
    return metadata


def classify_groups(metadata: dict[str, dict[str, str]]) -> dict[str, str]:
    groups = {}
    for accession, row in metadata.items():
        text = row["text"].lower()
        is_control = bool(
            re.search(
                r"(human glomeruli control|glomerulus of control kidney|"
                r"\bcontrol kidney\b|unaffected portion of tumor nephrectomies|"
                r"\bhealthy\b|\bliving donor\b)",
                text,
            )
        )
        is_disease = bool(
            re.search(
                r"(diabetic nephropathy|diabetic kidney disease|"
                r"glomerulus of dkd kidney|human glomeruli dn|\bdkd\b)",
                text,
            )
        )
        if is_control:
            groups[accession] = "Control"
        elif is_disease:
            groups[accession] = "Disease"
    return groups


def parse_annotation(path: Path) -> pd.Series:
    if not path.exists():
        return pd.Series(dtype=str)
    entrez_to_symbol = {entrez: gene for gene, entrez in GENE_TO_ENTREZ.items()}
    placeholders = ",".join("?" for _ in entrez_to_symbol)
    with sqlite3.connect(path) as connection:
        rows = connection.execute(
            f"SELECT probe_id, gene_id FROM probes WHERE gene_id IN ({placeholders})",
            list(entrez_to_symbol),
        ).fetchall()
    return pd.Series(
        {
            probe_id: entrez_to_symbol[str(gene_id)]
            for probe_id, gene_id in rows
            if gene_id is not None
        },
        dtype="string",
    )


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


def hedges_g(disease: np.ndarray, control: np.ndarray) -> float:
    n1, n0 = len(disease), len(control)
    pooled_variance = (
        ((n1 - 1) * disease.var(ddof=1) + (n0 - 1) * control.var(ddof=1))
        / (n1 + n0 - 2)
    )
    if pooled_variance <= 0:
        return float("nan")
    correction = 1 - 3 / (4 * (n1 + n0) - 9)
    return correction * (disease.mean() - control.mean()) / np.sqrt(pooled_variance)


def effect_with_uncertainty(
    disease: np.ndarray, control: np.ndarray, n_boot: int = 5000, n_perm: int = 5000
) -> tuple[float, float, float, float]:
    observed = hedges_g(disease, control)
    draws = []
    for _ in range(n_boot):
        draw_disease = RNG.choice(disease, len(disease), replace=True)
        draw_control = RNG.choice(control, len(control), replace=True)
        draws.append(hedges_g(draw_disease, draw_control))
    ci_low, ci_high = np.nanquantile(draws, [0.025, 0.975])
    combined = np.concatenate([disease, control])
    hits = 0
    for _ in range(n_perm):
        RNG.shuffle(combined)
        permuted = hedges_g(combined[: len(disease)], combined[len(disease) :])
        if abs(permuted) >= abs(observed) - 1e-12:
            hits += 1
    pvalue = (hits + 1) / (n_perm + 1)
    return observed, float(ci_low), float(ci_high), pvalue


summary = {}
all_results = []
for dataset, paths in DATASETS.items():
    matrix_path = paths["matrix"]
    if not matrix_path.exists():
        summary[dataset] = {"status": "matrix_missing"}
        continue
    metadata = parse_series_metadata(matrix_path)
    groups = classify_groups(metadata)
    if len({group for group in groups.values()}) < 2:
        summary[dataset] = {
            "status": "group_mapping_requires_review",
            "n_samples": len(metadata),
            "group_counts": pd.Series(list(groups.values())).value_counts().to_dict(),
        }
        continue

    with gzip.open(matrix_path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
        table = pd.read_csv(handle, sep="\t", quotechar='"', low_memory=False)
    id_column = table.columns[0]
    sample_columns = [column for column in table.columns[1:] if column in groups]
    table = table[[id_column] + sample_columns].copy()
    annotation = parse_annotation(paths["annotation"])
    if annotation.empty:
        if sum(gene in set(table[id_column].astype(str)) for gene in GENES) < 4:
            summary[dataset] = {
                "status": "annotation_missing",
                "n_samples": len(sample_columns),
                "group_counts": pd.Series([groups[column] for column in sample_columns]).value_counts().to_dict(),
            }
            continue
        table["symbol"] = table[id_column].astype(str)
    else:
        table["symbol"] = table[id_column].astype(str).map(annotation)
    table = table.dropna(subset=["symbol"])
    numeric = table[sample_columns].apply(pd.to_numeric, errors="coerce")
    numeric.index = table["symbol"].astype(str)
    gene_matrix = numeric.groupby(level=0).mean()
    available = [gene for gene in GENES if gene in gene_matrix.index]
    if len(available) < 4:
        summary[dataset] = {
            "status": "target_coverage_too_low",
            "available_targets": available,
        }
        continue
    selected = gene_matrix.loc[available].astype(float)
    means = selected.mean(axis=1)
    standard_deviations = selected.std(axis=1, ddof=1).replace(0, np.nan)
    z = selected.sub(means, axis=0).div(standard_deviations, axis=0)

    dataset_rows = []
    for pair, pair_genes in PAIRS.items():
        if not all(gene in z.index for gene in pair_genes):
            continue
        metric_values = z.loc[list(pair_genes)].mean(axis=0)
        disease_values = metric_values[
            [column for column in sample_columns if groups[column] == "Disease"]
        ].dropna().to_numpy()
        control_values = metric_values[
            [column for column in sample_columns if groups[column] == "Control"]
        ].dropna().to_numpy()
        if len(disease_values) < 3 or len(control_values) < 3:
            continue
        effect, ci_low, ci_high, pvalue = effect_with_uncertainty(
            disease_values, control_values
        )
        dataset_rows.append(
            {
                "dataset": dataset,
                "metric": pair,
                "metric_type": "candidate_pair",
                "n_disease": len(disease_values),
                "n_control": len(control_values),
                "mean_disease_z": float(disease_values.mean()),
                "mean_control_z": float(control_values.mean()),
                "hedges_g": effect,
                "bootstrap_ci_low": ci_low,
                "bootstrap_ci_high": ci_high,
                "p_perm": pvalue,
            }
        )
    for program, genes in (
        ("PODOCYTE_PROGRAM", PODOCYTE_MARKERS),
        ("ENDOTHELIAL_PROGRAM", ENDOTHELIAL_MARKERS),
    ):
        present = [gene for gene in genes if gene in z.index]
        if len(present) < 3:
            continue
        metric_values = z.loc[present].mean(axis=0)
        disease_values = metric_values[
            [column for column in sample_columns if groups[column] == "Disease"]
        ].dropna().to_numpy()
        control_values = metric_values[
            [column for column in sample_columns if groups[column] == "Control"]
        ].dropna().to_numpy()
        effect, ci_low, ci_high, pvalue = effect_with_uncertainty(
            disease_values, control_values
        )
        dataset_rows.append(
            {
                "dataset": dataset,
                "metric": program,
                "metric_type": "cell_program",
                "n_disease": len(disease_values),
                "n_control": len(control_values),
                "mean_disease_z": float(disease_values.mean()),
                "mean_control_z": float(control_values.mean()),
                "hedges_g": effect,
                "bootstrap_ci_low": ci_low,
                "bootstrap_ci_high": ci_high,
                "p_perm": pvalue,
            }
        )
    if dataset_rows:
        adjusted = bh_adjust([row["p_perm"] for row in dataset_rows])
        for row, fdr in zip(dataset_rows, adjusted):
            row["fdr"] = fdr
        all_results.extend(dataset_rows)
        summary[dataset] = {
            "status": "analyzed",
            "n_samples_used": len(sample_columns),
            "group_counts": pd.Series(
                [groups[column] for column in sample_columns]
            ).value_counts().to_dict(),
            "available_targets": available,
        }

if all_results:
    output = pd.DataFrame(all_results)
    output.to_csv(
        RESULTS / "external_bulk_validation.csv",
        index=False,
        encoding="utf-8-sig",
    )

(RESULTS / "external_bulk_validation_summary.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
)
print(json.dumps(summary, ensure_ascii=False, indent=2))
