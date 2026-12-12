from __future__ import annotations

import gzip
import json
import sqlite3
import re
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import sparse, stats
from scipy.io import mmread
from scipy.optimize import nnls
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import LeaveOneOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
OUT = RESULTS / "algorithm_upgrade_v2"
OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(20261210)

SC_MATRIX = DATA / "GSE131882_matrix"
SC_METADATA = OUT / "GSE131882_HarmonyLeiden_cell_metadata.csv"
SC_REFERENCE = DATA / "GSE209781_extracted" / "NM01" / "NM01" / "features.tsv.gz"

MARKERS = {
    "Podocyte": ["NPHS1", "NPHS2", "PODXL", "WT1", "PLA2R1"],
    "Endothelial": ["PECAM1", "EMCN", "KDR", "FLT1", "EGFL7"],
    "Mesangial": ["PDGFRB", "ACTA2", "ITGA8", "TAGLN"],
    "ProximalTubule": ["LRP2", "SLC34A1", "CUBN", "GPX3"],
    "LoopOfHenle": ["UMOD", "SLC12A1"],
    "DistalTubule": ["SLC12A3", "EGF"],
    "CollectingDuct": ["AQP2", "SCNN1G", "KRT7"],
    "Fibroblast": ["COL1A1", "COL3A1", "DCN", "LUM", "PDGFRA"],
    "Myeloid": ["CD68", "CD14", "LYZ", "C1QA", "C1QB", "FCGR3A"],
    "T_NK": ["CD3D", "CD3E", "NKG7", "GNLY", "KLRD1"],
    "B_Plasma": ["MS4A1", "CD79A", "MZB1", "JCHAIN"],
    "Immune_other": ["PTPRC"],
}
IMMUNE_MARKERS = {
    "Myeloid": MARKERS["Myeloid"],
    "T_NK": MARKERS["T_NK"],
    "B_Plasma": MARKERS["B_Plasma"],
}
SC_SAMPLES = [
    "control.s1",
    "control.s2",
    "control.s3",
    "diabetes.s1",
    "diabetes.s2",
    "diabetes.s3",
]


def read_reference_map() -> dict[str, str]:
    mapping = {}
    with gzip.open(SC_REFERENCE, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                mapping[fields[0]] = fields[1]
    return mapping


def build_single_cell_signature() -> tuple[pd.DataFrame, pd.DataFrame]:
    metadata = pd.read_csv(SC_METADATA)
    marker_genes = sorted({g for genes in MARKERS.values() for g in genes})
    gene_lists = {
        sample: (SC_MATRIX / sample / "genes.tsv").read_text(encoding="utf-8").splitlines()
        for sample in SC_SAMPLES
    }
    common = sorted(set.intersection(*(set(v) for v in gene_lists.values())))
    reference = read_reference_map()
    symbols = np.asarray([reference.get(gene, gene) for gene in common])
    symbol_to_index = {symbol: i for i, symbol in enumerate(symbols)}
    available = [gene for gene in marker_genes if gene in symbol_to_index]
    marker_indices = [symbol_to_index[gene] for gene in available]
    blocks = []
    for sample in SC_SAMPLES:
        gene_index = {gene: i for i, gene in enumerate(gene_lists[sample])}
        row_indices = [gene_index[gene] for gene in common]
        with gzip.open(SC_MATRIX / sample / "matrix.mtx.gz", "rb") as handle:
            full = mmread(handle).tocsr()[row_indices, :].T.tocsr().astype(np.float32)
        total = np.asarray(full.sum(axis=1)).ravel()
        detected = np.asarray((full > 0).sum(axis=1)).ravel()
        mito = np.char.startswith(symbols.astype(str), "MT-")
        mito_fraction = np.divide(
            np.asarray(full[:, mito].sum(axis=1)).ravel(),
            total,
            out=np.zeros_like(total, dtype=float),
            where=total > 0,
        )
        keep = (total >= 500) & (detected >= 200) & (mito_fraction <= 0.2)
        normalized = full[keep].multiply(
            10000.0 / np.maximum(np.asarray(full[keep].sum(axis=1)).ravel(), 1.0)[:, None]
        ).tocsr()
        normalized.data = np.log1p(normalized.data)
        blocks.append(normalized[:, marker_indices].tocsr())
    matrix = sparse.vstack(blocks, format="csr")
    if matrix.shape[0] != len(metadata):
        raise RuntimeError("Single-cell metadata mismatch")

    primary_types = metadata["cell_type_marker_only"].astype(str).to_numpy()
    immune_mask = primary_types == "Immune"
    immune_types = np.full(len(metadata), "", dtype=object)
    if immune_mask.any():
        immune_matrix = matrix[immune_mask]
        immune_scores = {}
        for subtype, genes in IMMUNE_MARKERS.items():
            indices = [available.index(gene) for gene in genes if gene in available]
            values = np.asarray(immune_matrix[:, indices].mean(axis=1)).ravel()
            sd = values.std(ddof=0)
            immune_scores[subtype] = (
                (values - values.mean()) / sd if sd > 0 else np.zeros_like(values)
            )
        score_frame = pd.DataFrame(immune_scores)
        immune_types[immune_mask] = score_frame.idxmax(axis=1).to_numpy()
    cell_types = primary_types.copy()
    cell_types[immune_mask] = immune_types[immune_mask]
    metadata["deconvolution_cell_type"] = cell_types
    metadata.to_csv(OUT / "GSE131882_deconvolution_cell_metadata.csv", index=False, encoding="utf-8-sig")

    signature_rows = []
    for cell_type in sorted(set(cell_types)):
        mask = cell_types == cell_type
        if not mask.any():
            continue
        mean = np.asarray(matrix[mask].mean(axis=0)).ravel()
        signature_rows.append({"cell_type": cell_type, **dict(zip(available, mean))})
    signature = pd.DataFrame(signature_rows).set_index("cell_type")
    signature.to_csv(OUT / "GSE131882_deconvolution_signature.csv", encoding="utf-8-sig")
    return signature, metadata


def parse_series_metadata(path: Path) -> dict[str, str]:
    fields: dict[str, list[str]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                key, *values = line.rstrip("\n").split("\t")
                fields[key] = [v.strip().strip('"') for v in values]
    accessions = fields.get("!Sample_geo_accession", [])
    metadata = {}
    for i, accession in enumerate(accessions):
        text = " | ".join(
            f"{key}={values[i]}" for key, values in fields.items() if i < len(values)
        )
        metadata[accession] = text
    return metadata


def classify_group(text: str) -> str | None:
    text = re.sub(r"\s+", " ", text.lower())
    if re.search(
        r"\b(diabetic nephropathy|diabetic kidney disease|dn|dkd|diabetes)\b",
        text,
    ):
        return "Disease"
    if re.search(
        r"\b(control|controls|healthy|living donor|normal|reference)\b",
        text,
    ):
        return "Control"
    return None


def annotation_map(path: Path, genes: list[str]) -> pd.Series:
    genes = sorted(set(genes))
    if not path.exists():
        return pd.Series(dtype=str)

    cache = DATA / "mygene_symbol_entrez.tsv"
    if cache.exists():
        symbol_map = pd.read_csv(cache, sep="\t", dtype=str)
    else:
        response = requests.post(
            "https://mygene.info/v3/query",
            params={
                "q": ",".join(genes),
                "scopes": "symbol",
                "fields": "symbol,entrezgene",
                "species": "human",
            },
            timeout=60,
        )
        response.raise_for_status()
        symbol_map = pd.DataFrame(
            [
                {
                    "symbol": record.get("symbol"),
                    "entrezgene": str(record.get("entrezgene", "")),
                }
                for record in response.json()
                if record.get("symbol") and record.get("entrezgene")
            ]
        ).drop_duplicates("symbol")
        symbol_map.to_csv(cache, sep="\t", index=False)
    symbol_map = symbol_map[symbol_map["symbol"].isin(genes)]
    entrez_to_symbol = dict(
        zip(symbol_map["entrezgene"].astype(str), symbol_map["symbol"].astype(str))
    )
    if not entrez_to_symbol:
        raise RuntimeError(f"No MyGene mappings for requested symbols: {genes}")

    with sqlite3.connect(path) as con:
        rows = con.execute(
            "SELECT probe_id, gene_id, is_multiple FROM probes "
            "WHERE gene_id IS NOT NULL"
        ).fetchall()
    mapping: dict[str, str] = {}
    for probe, gene_id, is_multiple in rows:
        ids = [part.strip() for part in str(gene_id).split("///") if part.strip()]
        direct = [entrez_to_symbol[gid] for gid in ids if gid in entrez_to_symbol]
        if direct:
            mapping[str(probe)] = direct[0]
        elif not is_multiple:
            direct = [
                entrez_to_symbol[gid]
                for gid in str(gene_id).split("|")
                if gid.strip() in entrez_to_symbol
            ]
            if direct:
                mapping[str(probe)] = direct[0]
    return pd.Series(mapping, dtype="string")


def read_series_matrix(
    path: Path,
    annotation_path: Path,
    genes: list[str],
) -> tuple[pd.DataFrame, pd.Series, dict[str, object]]:
    metadata = parse_series_metadata(path)
    groups = pd.Series({k: classify_group(v) for k, v in metadata.items()}).dropna()
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
        table = pd.read_csv(handle, sep="\t", quotechar='"', low_memory=False)
    id_column = table.columns[0]
    sample_columns = [c for c in table.columns[1:] if c in groups.index]
    table = table[[id_column] + sample_columns].copy()
    annotation = annotation_map(annotation_path, genes)
    table["symbol"] = table[id_column].astype(str).map(annotation)
    table = table.dropna(subset=["symbol"])
    numeric = table[sample_columns].apply(pd.to_numeric, errors="coerce")
    numeric.index = table["symbol"].astype(str)
    expression = numeric.groupby(level=0).mean().T
    qc = {
        "samples_total": len(metadata),
        "samples_classified": int(len(groups)),
        "samples_unclassified": int(len(metadata) - len(groups)),
        "matrix_samples": int(expression.shape[0]),
        "genes_requested": int(len(set(genes))),
        "genes_detected": int(len(set(genes).intersection(expression.columns))),
        "missing_genes": sorted(set(genes).difference(expression.columns)),
        "group_counts": groups.value_counts().to_dict(),
    }
    return expression, groups.loc[expression.index], qc


def read_gse142025(genes: list[str]) -> tuple[pd.DataFrame, pd.Series]:
    rows = []
    groups = []
    for path in sorted((DATA / "GSE142025_samples").glob("*.txt.gz")):
        name = path.name
        code = name.split("_", 1)[1].split(".", 1)[0]
        group = (
            "Advanced"
            if code.startswith("A")
            else "Early"
            if code.startswith("B")
            else "Control"
        )
        values = {}
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
            handle.readline()
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 2 and fields[0] in genes:
                    try:
                        values[fields[0]] = float(fields[1])
                    except ValueError:
                        pass
        rows.append(values)
        groups.append(group)
    expression = pd.DataFrame(rows).fillna(0.0)
    return expression, pd.Series(groups, index=expression.index)


def deconvolve(expression: pd.DataFrame, signature: pd.DataFrame) -> pd.DataFrame:
    shared = [gene for gene in signature.columns if gene in expression.columns]
    x = expression[shared].to_numpy(float)
    # Gene-wise standardization makes array and RNA-seq cohorts comparable.
    mean = np.nanmean(x, axis=0)
    sd = np.nanstd(x, axis=0, ddof=1)
    x = (x - mean) / np.where(sd > 0, sd, 1.0)
    x = (x - x.min(axis=0, keepdims=True)) / np.where(
        x.max(axis=0, keepdims=True) - x.min(axis=0, keepdims=True) > 0,
        x.max(axis=0, keepdims=True) - x.min(axis=0, keepdims=True),
        1.0,
    )
    ref = signature[shared].to_numpy(float)
    ref = (ref - ref.min(axis=0, keepdims=True)) / np.where(
        ref.max(axis=0, keepdims=True) - ref.min(axis=0, keepdims=True) > 0,
        ref.max(axis=0, keepdims=True) - ref.min(axis=0, keepdims=True),
        1.0,
    )
    weights = []
    for row in x:
        solution, _ = nnls(ref.T, row)
        total = solution.sum()
        weights.append(solution / total if total > 0 else solution)
    return pd.DataFrame(weights, index=expression.index, columns=signature.index)


def bootstrap_auc(y: np.ndarray, score: np.ndarray) -> tuple[float, float]:
    values = []
    for _ in range(2000):
        idx = RNG.integers(0, len(y), len(y))
        if len(set(y[idx])) < 2:
            continue
        values.append(roc_auc_score(y[idx], score[idx]))
    return tuple(np.quantile(values, [0.025, 0.975]))


def hedges_g(disease: np.ndarray, control: np.ndarray) -> float:
    n1, n0 = len(disease), len(control)
    pooled = np.sqrt(
        ((n1 - 1) * disease.var(ddof=1) + (n0 - 1) * control.var(ddof=1))
        / max(n1 + n0 - 2, 1)
    )
    if pooled == 0:
        return np.nan
    correction = 1.0 - 3.0 / max(4 * (n1 + n0) - 9, 1)
    return float((disease.mean() - control.mean()) / pooled * correction)


def random_effects(effects: list[dict[str, object]]) -> dict[str, object]:
    values = np.asarray([row["effect"] for row in effects], dtype=float)
    ses = np.asarray([row["se"] for row in effects], dtype=float)
    keep = np.isfinite(values) & np.isfinite(ses) & (ses > 0)
    values, ses = values[keep], ses[keep]
    if len(values) < 2:
        return {
            "k": int(len(values)),
            "pooled_effect": float(values[0]) if len(values) else np.nan,
            "pooled_se": float(ses[0]) if len(ses) else np.nan,
            "ci_low": np.nan,
            "ci_high": np.nan,
            "tau2": np.nan,
            "i2": np.nan,
        }
    weights = 1.0 / ses**2
    fixed = float(np.sum(weights * values) / np.sum(weights))
    q = float(np.sum(weights * (values - fixed) ** 2))
    c = float(np.sum(weights) - np.sum(weights**2) / np.sum(weights))
    tau2 = max(0.0, (q - (len(values) - 1)) / c) if c > 0 else 0.0
    random_weights = 1.0 / (ses**2 + tau2)
    pooled = float(np.sum(random_weights * values) / np.sum(random_weights))
    se = float(np.sqrt(1.0 / np.sum(random_weights)))
    i2 = max(0.0, (q - (len(values) - 1)) / q) if q > 0 else 0.0
    return {
        "k": int(len(values)),
        "pooled_effect": pooled,
        "pooled_se": se,
        "ci_low": pooled - 1.96 * se,
        "ci_high": pooled + 1.96 * se,
        "tau2": tau2,
        "i2": i2,
    }


def main() -> None:
    signature, _ = build_single_cell_signature()
    marker_genes = signature.columns.tolist()
    pair_genes = ["VEGFA", "KDR", "EDN1", "EDNRA"]
    needed_genes = sorted(set(marker_genes + pair_genes))

    datasets = {}
    dataset_qc = {}
    datasets["GSE142025"] = read_gse142025(needed_genes)
    expression, groups, qc = read_series_matrix(
        DATA / "GSE30528_series_matrix.txt.gz",
        DATA / "annotation_packages" / "hgu133a2.db" / "inst" / "extdata" / "hgu133a2.sqlite",
        needed_genes,
    )
    datasets["GSE30528"] = (expression, groups)
    dataset_qc["GSE30528"] = qc
    expression, groups, qc = read_series_matrix(
        DATA / "GSE96804_series_matrix.txt.gz",
        DATA / "annotation_packages" / "hta20transcriptcluster.db" / "inst" / "extdata" / "hta20transcriptcluster.sqlite",
        needed_genes,
    )
    datasets["GSE96804"] = (expression, groups)
    dataset_qc["GSE96804"] = qc
    expression, groups, qc = read_series_matrix(
        DATA / "GSE30529_series_matrix.txt.gz",
        DATA / "annotation_packages" / "hgu133a2.db" / "inst" / "extdata" / "hgu133a2.sqlite",
        needed_genes,
    )
    datasets["GSE30529"] = (expression, groups)
    dataset_qc["GSE30529"] = qc
    dataset_qc["GSE142025"] = {
        "samples_total": len(datasets["GSE142025"][1]),
        "group_counts": datasets["GSE142025"][1].value_counts().to_dict(),
        "genes_requested": int(len(needed_genes)),
        "genes_detected": int(
            len(set(needed_genes).intersection(datasets["GSE142025"][0].columns))
        ),
        "missing_genes": sorted(
            set(needed_genes).difference(datasets["GSE142025"][0].columns)
        ),
    }

    fractions_all = []
    feature_rows = []
    for dataset, (expression, groups) in datasets.items():
        fractions = deconvolve(expression, signature)
        fractions.columns = [f"fraction_{c}" for c in fractions.columns]
        fractions.insert(0, "group", groups)
        fractions.insert(0, "sample", expression.index)
        fractions.insert(0, "dataset", dataset)
        fractions_all.append(fractions)
        required = [gene for gene in pair_genes if gene in expression]
        if not all(gene in expression for gene in pair_genes):
            continue
        marker_scores = {}
        for subtype, genes in IMMUNE_MARKERS.items():
            present = [gene for gene in genes if gene in expression]
            if not present:
                continue
            values = expression[present].apply(
                lambda col: (col - col.mean())
                / (col.std(ddof=0) if col.std(ddof=0) > 0 else 1)
            )
            marker_scores[f"marker_{subtype}"] = values.mean(axis=1)
        for sample in expression.index:
            feature_rows.append(
                {
                    "dataset": dataset,
                    "sample": sample,
                    "group": groups.loc[sample],
                    "VEGFA_KDR": (expression.loc[sample, "VEGFA"] + expression.loc[sample, "KDR"]) / 2,
                    "EDN1_EDNRA": (expression.loc[sample, "EDN1"] + expression.loc[sample, "EDNRA"]) / 2,
                    **fractions.loc[sample].filter(like="fraction_").to_dict(),
                    **{
                        key: float(values.loc[sample])
                        for key, values in marker_scores.items()
                    },
                }
            )
    fractions = pd.concat(fractions_all, ignore_index=True)
    fractions.to_csv(OUT / "bulk_deconvolution_fractions.csv", index=False, encoding="utf-8-sig")
    features = pd.DataFrame(feature_rows)

    selected_features = [
        "VEGFA_KDR",
        "EDN1_EDNRA",
        "fraction_Myeloid",
        "fraction_B_Plasma",
        "fraction_T_NK",
    ]
    feature_sets = {
        "vascular": ["VEGFA_KDR", "EDN1_EDNRA"],
        "immune_deconvolution": [
            "fraction_Myeloid",
            "fraction_B_Plasma",
            "fraction_T_NK",
        ],
        "combined_deconvolution": selected_features,
        "immune_marker_score": [
            "marker_Myeloid",
            "marker_B_Plasma",
            "marker_T_NK",
        ],
        "combined_marker_score": [
            "VEGFA_KDR",
            "EDN1_EDNRA",
            "marker_Myeloid",
            "marker_B_Plasma",
            "marker_T_NK",
        ],
    }
    train = features[features["dataset"] == "GSE142025"].copy()
    y = (train["group"] != "Control").astype(int).to_numpy()
    performance_rows = []
    comparison_predictions = pd.DataFrame(
        {"sample": train["sample"].to_numpy(), "observed": y}
    )

    def make_model() -> object:
        return make_pipeline(
            StandardScaler(),
            LogisticRegression(
                C=0.5,
                solver="liblinear",
                random_state=20261210,
            ),
        )

    models = {}
    for model_name, columns in feature_sets.items():
        x = train[columns].to_numpy()
        model = make_model().fit(x, y)
        models[model_name] = (model, columns)
        loo = np.zeros(len(train))
        for tr, te in LeaveOneOut().split(x):
            fitted = make_model().fit(x[tr], y[tr])
            loo[te] = fitted.predict_proba(x[te])[:, 1]
        comparison_predictions[model_name] = loo
        train_auc = roc_auc_score(y, loo)
        train_auc_low, train_auc_high = bootstrap_auc(y, loo)
        performance_rows.append(
            {
                "model": model_name,
                "dataset": "GSE142025",
                "validation": "leave-one-out",
                "auc": train_auc,
                "ci_low": train_auc_low,
                "ci_high": train_auc_high,
                "n": len(train),
            }
        )
        for dataset, frame in features[
            features["dataset"] != "GSE142025"
        ].groupby("dataset"):
            disease = (frame["group"] != "Control").astype(int).to_numpy()
            if len(set(disease)) < 2:
                continue
            score = model.predict_proba(frame[columns].to_numpy())[:, 1]
            auc = roc_auc_score(disease, score)
            low, high = bootstrap_auc(disease, score)
            performance_rows.append(
                {
                    "model": model_name,
                    "dataset": dataset,
                    "validation": "external",
                    "auc": auc,
                    "ci_low": low,
                    "ci_high": high,
                    "n": len(frame),
                }
            )

    model, selected_features = models["combined_deconvolution"]
    x = train[selected_features].to_numpy()
    loo = comparison_predictions["combined_deconvolution"].to_numpy()
    stage_map = {"Control": 0, "Early": 1, "Advanced": 2}
    stage = train["group"].map(stage_map).to_numpy()
    stage_rho, stage_p = stats.spearmanr(loo, stage)
    model_coefficients = dict(
        zip(selected_features, model.named_steps["logisticregression"].coef_[0])
    )

    coefficient_boot = []
    for _ in range(500):
        idx = RNG.integers(0, len(train), len(train))
        if len(set(y[idx])) < 2:
            continue
        fitted = make_model().fit(x[idx], y[idx])
        coefficient_boot.append(fitted.named_steps["logisticregression"].coef_[0])
    coefficient_boot = np.asarray(coefficient_boot)

    features["risk_score"] = model.predict_proba(
        features[selected_features].to_numpy()
    )[:, 1]
    performance = pd.DataFrame(performance_rows)
    performance.loc[
        (performance["model"] == "combined_deconvolution")
        & (performance["dataset"] == "GSE142025"),
        "stage_spearman",
    ] = stage_rho
    performance.loc[
        (performance["model"] == "combined_deconvolution")
        & (performance["dataset"] == "GSE142025"),
        "stage_p",
    ] = stage_p
    performance = pd.DataFrame(performance)
    comparison_predictions.to_csv(
        OUT / "bulk_progression_model_predictions.csv",
        index=False,
        encoding="utf-8-sig",
    )
    performance.to_csv(OUT / "bulk_progression_risk_performance.csv", index=False, encoding="utf-8-sig")
    features.to_csv(OUT / "bulk_progression_risk_features.csv", index=False, encoding="utf-8-sig")

    transport_rows = []
    beta = model.named_steps["logisticregression"].coef_[0]
    intercept = model.named_steps["logisticregression"].intercept_[0]
    for dataset, frame in features[
        features["dataset"] != "GSE142025"
    ].groupby("dataset"):
        disease = (frame["group"] != "Control").astype(int).to_numpy()
        transformed = {
            "training_scaler": model.predict_proba(
                frame[selected_features].to_numpy()
            )[:, 1],
            "within_cohort_z": 1.0
            / (
                1.0
                + np.exp(
                    -(
                        StandardScaler().fit_transform(
                            frame[selected_features].to_numpy()
                        )
                        @ beta
                        + intercept
                    )
                )
            ),
        }
        ranks = frame[selected_features].rank(
            method="average",
            pct=True,
        ).to_numpy()
        normal_scores = stats.norm.ppf(np.clip(ranks, 1e-6, 1 - 1e-6))
        transformed["rank_normal"] = 1.0 / (
            1.0 + np.exp(-(normal_scores @ beta + intercept))
        )
        for method, score in transformed.items():
            auc = roc_auc_score(disease, score)
            low_auc, high_auc = bootstrap_auc(disease, np.asarray(score))
            transport_rows.append(
                {
                    "dataset": dataset,
                    "normalization": method,
                    "auc": auc,
                    "ci_low": low_auc,
                    "ci_high": high_auc,
                    "n": len(frame),
                }
            )
    transport_sensitivity = pd.DataFrame(transport_rows)
    transport_sensitivity.to_csv(
        OUT / "bulk_progression_transport_sensitivity.csv",
        index=False,
        encoding="utf-8-sig",
    )

    immune_tests = []
    immune_effect_rows = []
    for dataset, frame in features.groupby("dataset"):
        if frame["group"].nunique() < 2:
            continue
        for fraction in [
            "fraction_Myeloid",
            "fraction_T_NK",
            "fraction_B_Plasma",
            "fraction_Immune_other",
            "marker_Myeloid",
            "marker_T_NK",
            "marker_B_Plasma",
        ]:
            if fraction not in frame:
                continue
            control = frame.loc[frame["group"] == "Control", fraction].to_numpy()
            disease = frame.loc[frame["group"] != "Control", fraction].to_numpy()
            if len(control) < 3 or len(disease) < 3:
                continue
            test = stats.mannwhitneyu(disease, control, alternative="two-sided")
            effect = hedges_g(disease, control)
            n1, n0 = len(disease), len(control)
            se = float(
                np.sqrt(
                    (n1 + n0) / (n1 * n0)
                    + effect**2 / (2 * (n1 + n0))
                )
            )
            immune_tests.append(
                {
                    "dataset": dataset,
                    "fraction": fraction,
                    "control_mean": control.mean(),
                    "disease_mean": disease.mean(),
                    "difference": disease.mean() - control.mean(),
                    "hedges_g": effect,
                    "hedges_g_se": se,
                    "p_value": test.pvalue,
                }
            )
            immune_effect_rows.append(
                {
                    "dataset": dataset,
                    "fraction": fraction,
                    "effect": effect,
                    "se": se,
                }
            )
    immune_tests = pd.DataFrame(immune_tests)
    if not immune_tests.empty:
        immune_tests["fdr"] = np.nan
        for dataset, indices in immune_tests.groupby("dataset").groups.items():
            values = immune_tests.loc[indices, "p_value"].to_numpy()
            order = np.argsort(values)
            adjusted = np.empty_like(values)
            running = 1.0
            for rev, idx in enumerate(order[::-1], start=1):
                rank = len(values) - rev + 1
                running = min(running, values[idx] * len(values) / rank)
                adjusted[idx] = running
            immune_tests.loc[indices, "fdr"] = adjusted
    immune_tests.to_csv(OUT / "bulk_immune_disease_tests.csv", index=False, encoding="utf-8-sig")

    immune_meta = []
    immune_effects = pd.DataFrame(immune_effect_rows)
    if not immune_effects.empty:
        for fraction, frame in immune_effects.groupby("fraction"):
            pooled = random_effects(frame.to_dict(orient="records"))
            immune_meta.append(
                {
                    "fraction": fraction,
                    "cohorts": ";".join(frame["dataset"]),
                    **pooled,
                }
            )
    immune_meta = pd.DataFrame(immune_meta)
    immune_meta.to_csv(
        OUT / "bulk_immune_disease_random_effects.csv",
        index=False,
        encoding="utf-8-sig",
    )
    immune_sensitivity = []
    for fraction, frame in immune_effects.groupby("fraction"):
        sensitivity_frame = frame[frame["dataset"] != "GSE30529"]
        if len(sensitivity_frame) < 2:
            continue
        pooled = random_effects(sensitivity_frame.to_dict(orient="records"))
        immune_sensitivity.append(
            {
                "fraction": fraction,
                "cohorts": ";".join(sensitivity_frame["dataset"]),
                **pooled,
            }
        )
    pd.DataFrame(immune_sensitivity).to_csv(
        OUT / "bulk_immune_disease_excluding_GSE30529.csv",
        index=False,
        encoding="utf-8-sig",
    )

    coefficient_stability = {
        feature: {
            "bootstrap_median": float(np.nanmedian(coefficient_boot[:, index])),
            "bootstrap_ci_low": float(
                np.nanquantile(coefficient_boot[:, index], 0.025)
            ),
            "bootstrap_ci_high": float(
                np.nanquantile(coefficient_boot[:, index], 0.975)
            ),
            "same_sign_fraction": float(
                np.mean(
                    np.sign(coefficient_boot[:, index])
                    == np.sign(model_coefficients[feature])
                )
            ),
        }
        for index, feature in enumerate(selected_features)
    }

    summary = {
        "deconvolution_reference": (
            "GSE131882 Harmony/Leiden marker-only cell types with "
            "marker-score immune subtypes"
        ),
        "cell_types": signature.index.tolist(),
        "shared_marker_genes": marker_genes,
        "dataset_qc": dataset_qc,
        "risk_features": selected_features,
        "risk_coefficients": model_coefficients,
        "risk_coefficient_bootstrap": coefficient_stability,
        "performance": performance.to_dict(orient="records"),
        "transport_sensitivity": transport_sensitivity.to_dict(orient="records"),
        "immune_tests": immune_tests.to_dict(orient="records"),
        "immune_random_effects": immune_meta.to_dict(orient="records"),
        "interpretation_boundary": (
            "The risk score is a cross-sectional progression-associated disease score, "
            "not a validated time-to-event prognostic model. GSE30529 is a "
            "tubulointerstitial cohort and provides compartment-complementary rather "
            "than glomerular validation. Deconvolution is marker-constrained, "
            "reference-based NNLS, not a transcriptome-wide cell-fraction estimator."
        ),
    }
    (OUT / "bulk_immune_risk_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
