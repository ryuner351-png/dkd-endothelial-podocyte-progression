from __future__ import annotations

import gzip
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.io import mmread


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "GSE131882_matrix"
RESULTS = ROOT / "results" / "algorithm_upgrade_v2"
METADATA_PATH = RESULTS / "GSE131882_HarmonyLeiden_cell_metadata.csv"
REFERENCE_FEATURES = (
    ROOT / "data" / "GSE209781_extracted" / "NM01" / "NM01" / "features.tsv.gz"
)
OUT = RESULTS
RNG = np.random.default_rng(20261210)
BOOTSTRAP_ITERATIONS = 10000
PERMUTATION_ITERATIONS = 10000

SAMPLES = [
    "control.s1",
    "control.s2",
    "control.s3",
    "diabetes.s1",
    "diabetes.s2",
    "diabetes.s3",
]

TARGET_GENES = [
    "VEGFA",
    "KDR",
    "FLT1",
    "EDN1",
    "EDNRA",
    "TGFB1",
    "TGFBR1",
    "PECAM1",
    "NPHS1",
]

MODULES = {
    "Endothelial_identity": ["PECAM1", "EMCN", "KDR", "FLT1", "EGFL7"],
    "Endothelial_inflammation": [
        "ICAM1",
        "VCAM1",
        "CCL2",
        "CXCL8",
        "IL6",
        "NFKB1",
        "RELA",
        "STAT1",
    ],
    "Podocyte_identity": ["NPHS1", "NPHS2", "PODXL", "WT1", "PLA2R1"],
    "Podocyte_injury": ["NPHS1", "NPHS2", "PLA2R1", "HIF1A", "SERPINE1"],
}

PAIRS = [
    {
        "pair": "VEGFA>KDR",
        "sender": "Podocyte",
        "receiver": "Endothelial",
        "ligand": "VEGFA",
        "receptor": "KDR",
        "receiver_module": "Endothelial_identity",
    },
    {
        "pair": "VEGFA>FLT1",
        "sender": "Podocyte",
        "receiver": "Endothelial",
        "ligand": "VEGFA",
        "receptor": "FLT1",
        "receiver_module": "Endothelial_identity",
    },
    {
        "pair": "EDN1>EDNRA_PE",
        "sender": "Podocyte",
        "receiver": "Endothelial",
        "ligand": "EDN1",
        "receptor": "EDNRA",
        "receiver_module": "Endothelial_identity",
    },
    {
        "pair": "EDN1>EDNRA_EP",
        "sender": "Endothelial",
        "receiver": "Podocyte",
        "ligand": "EDN1",
        "receptor": "EDNRA",
        "receiver_module": "Podocyte_injury",
    },
    {
        "pair": "TGFB1>TGFBR1",
        "sender": "Endothelial",
        "receiver": "Podocyte",
        "ligand": "TGFB1",
        "receptor": "TGFBR1",
        "receiver_module": "Podocyte_injury",
    },
]


def bootstrap_mean_difference(
    control: np.ndarray,
    disease: np.ndarray,
) -> tuple[float, float, float]:
    observed = float(np.mean(disease) - np.mean(control))
    draws = np.empty(BOOTSTRAP_ITERATIONS, dtype=float)
    for index in range(BOOTSTRAP_ITERATIONS):
        draw_control = RNG.choice(control, size=len(control), replace=True)
        draw_disease = RNG.choice(disease, size=len(disease), replace=True)
        draws[index] = float(np.mean(draw_disease) - np.mean(draw_control))
    low, high = np.quantile(draws, [0.025, 0.975])
    return observed, float(low), float(high)


def exact_permutation_mean_difference(
    control: np.ndarray,
    disease: np.ndarray,
) -> float:
    pooled = np.concatenate([control, disease])
    observed = abs(float(np.mean(disease) - np.mean(control)))
    differences = []
    for control_indices in itertools.combinations(
        range(len(pooled)),
        len(control),
    ):
        control_set = set(control_indices)
        permuted_control = np.asarray(
            [value for index, value in enumerate(pooled) if index in control_set]
        )
        permuted_disease = np.asarray(
            [value for index, value in enumerate(pooled) if index not in control_set]
        )
        differences.append(
            abs(float(np.mean(permuted_disease) - np.mean(permuted_control)))
        )
    return float(np.mean(np.asarray(differences) >= observed - 1e-12))


def permutation_correlation(
    x: np.ndarray,
    y: np.ndarray,
) -> dict[str, float]:
    pearson = stats.pearsonr(x, y)
    spearman = stats.spearmanr(x, y)
    x_centered = x - np.mean(x)
    y_centered = y - np.mean(y)
    x_denominator = np.sqrt(np.sum(x_centered**2))
    y_denominator = np.sqrt(np.sum(y_centered**2))
    x_rank = np.asarray(stats.rankdata(x))
    y_rank = np.asarray(stats.rankdata(y))
    x_rank_centered = x_rank - np.mean(x_rank)
    y_rank_centered = y_rank - np.mean(y_rank)
    x_rank_denominator = np.sqrt(np.sum(x_rank_centered**2))
    y_rank_denominator = np.sqrt(np.sum(y_rank_centered**2))
    pearson_null = []
    spearman_null = []
    for _ in range(PERMUTATION_ITERATIONS):
        shuffled = RNG.permutation(y)
        shuffled_centered = shuffled - np.mean(shuffled)
        pearson_null.append(
            float(
                np.sum(x_centered * shuffled_centered)
                / (x_denominator * y_denominator)
            )
        )
        shuffled_rank_centered = RNG.permutation(y_rank_centered)
        spearman_null.append(
            float(
                np.sum(x_rank_centered * shuffled_rank_centered)
                / (x_rank_denominator * y_rank_denominator)
            )
        )
    pearson_null_array = np.asarray(pearson_null)
    spearman_null_array = np.asarray(spearman_null)
    return {
        "pearson_r": float(pearson.statistic),
        "pearson_permutation_p": float(
            (
                1
                + np.sum(
                    np.abs(pearson_null_array)
                    >= abs(float(pearson.statistic)) - 1e-12
                )
            )
            / (PERMUTATION_ITERATIONS + 1)
        ),
        "spearman_rho": float(spearman.statistic),
        "spearman_permutation_p": float(
            (
                1
                + np.sum(
                    np.abs(spearman_null_array)
                    >= abs(float(spearman.statistic)) - 1e-12
                )
            )
            / (PERMUTATION_ITERATIONS + 1)
        ),
    }


def read_reference_map() -> dict[str, str]:
    mapping = {}
    with gzip.open(REFERENCE_FEATURES, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                mapping[fields[0]] = fields[1]
    return mapping


def read_matrix_sample(sample: str, metadata: pd.DataFrame, common: set[str]):
    folder = DATA / sample
    gene_ids = (folder / "genes.tsv").read_text(encoding="utf-8").splitlines()
    barcode_path = folder / "barcodes.tsv"
    if barcode_path.exists():
        barcodes = barcode_path.read_text(encoding="utf-8").splitlines()
    else:
        barcodes = gzip.open(
            folder / "barcodes.tsv.gz", "rt", encoding="utf-8"
        ).read().splitlines()
    with gzip.open(folder / "matrix.mtx.gz", "rb") as fh:
        raw = mmread(fh).tocsc().astype(np.float32)
    if raw.shape[0] != len(gene_ids) or raw.shape[1] != len(barcodes):
        raise RuntimeError(f"{sample}: matrix dimensions do not match feature/barcode files")

    reference = read_reference_map()
    symbols = np.asarray([reference.get(g, g) for g in gene_ids])
    total = np.asarray(raw.sum(axis=0)).ravel()
    detected = np.asarray((raw > 0).sum(axis=0)).ravel()
    mito = np.char.startswith(symbols.astype(str), "MT-")
    mito_fraction = np.divide(
        np.asarray(raw[mito].sum(axis=0)).ravel(),
        total,
        out=np.zeros_like(total, dtype=float),
        where=total > 0,
    )
    keep = (total >= 500) & (detected >= 200) & (mito_fraction <= 0.2)
    kept_barcodes = np.asarray(barcodes)[keep]
    raw = raw[:, keep]
    total = total[keep]
    normalized = raw.multiply(10000.0 / np.maximum(total, 1.0)[None, :]).tocsr()
    normalized.data = np.log1p(normalized.data)

    sample_meta = metadata[metadata["sample"] == sample].copy()
    barcode_to_column = {barcode: i for i, barcode in enumerate(kept_barcodes)}
    missing = set(sample_meta["barcode"]) - set(barcode_to_column)
    if missing:
        raise RuntimeError(f"{sample}: metadata barcodes missing from matrix")
    order = [barcode_to_column[barcode] for barcode in sample_meta["barcode"]]
    normalized = normalized[:, order]

    return gene_ids, symbols, normalized, sample_meta.reset_index(drop=True)


def main() -> None:
    metadata = pd.read_csv(METADATA_PATH)
    gene_lists = [
        (DATA / sample / "genes.tsv").read_text(encoding="utf-8").splitlines()
        for sample in SAMPLES
    ]
    common = set.intersection(*(set(genes) for genes in gene_lists))
    reference = read_reference_map()
    common_symbols = sorted(
        {reference.get(g, g) for g in common if reference.get(g, g)}
    )
    module_genes = sorted({g for genes in MODULES.values() for g in genes})
    required = sorted(set(TARGET_GENES + module_genes))
    background = [
        g for g in common_symbols if g not in set(required)
    ]
    background = sorted(RNG.choice(background, size=min(600, len(background)), replace=False))
    selected_symbols = sorted(set(required + background))
    symbol_to_ensembl = {}
    for gene in common:
        symbol = reference.get(gene, gene)
        if symbol in selected_symbols and symbol not in symbol_to_ensembl:
            symbol_to_ensembl[symbol] = gene
    selected_ensembl = set(symbol_to_ensembl.values())

    pseudobulk_parts = []
    for sample in SAMPLES:
        gene_ids, symbols, matrix, sample_meta = read_matrix_sample(
            sample,
            metadata,
            common,
        )
        row_indices = [i for i, gene in enumerate(gene_ids) if gene in selected_ensembl]
        selected = matrix[row_indices, :].T.toarray()
        available_symbols = [
            reference.get(gene_ids[i], gene_ids[i]) for i in row_indices
        ]
        frame = pd.DataFrame(selected, columns=available_symbols)
        frame["cell_type"] = sample_meta["cell_type_marker_only"].to_numpy()
        means = frame.groupby("cell_type", observed=True).mean()
        means["sample"] = sample
        means["group"] = (
            "Control" if sample.startswith("control") else "Disease"
        )
        pseudobulk_parts.append(means.reset_index())

    pseudobulk = pd.concat(pseudobulk_parts, ignore_index=True)
    pseudobulk.to_csv(
        OUT / "virtual_perturbation_pseudobulk.csv",
        index=False,
        encoding="utf-8-sig",
    )

    module_rows = []
    for (cell_type, group), frame in pseudobulk.groupby(["cell_type", "group"]):
        for module_name, genes in MODULES.items():
            present = [gene for gene in genes if gene in frame.columns]
            if not present:
                continue
            reference = pseudobulk.loc[
                pseudobulk["cell_type"] == cell_type,
                present,
            ]
            values = (
                frame[present] - reference.mean()
            ) / reference.std(ddof=0).replace(0, 1)
            for sample, score in zip(frame["sample"], values.mean(axis=1)):
                module_rows.append(
                    {
                        "sample": sample,
                        "group": group,
                        "cell_type": cell_type,
                        "module": module_name,
                        "module_score": score,
                    }
                )
    modules = pd.DataFrame(module_rows)
    modules.to_csv(
        OUT / "virtual_perturbation_module_scores.csv",
        index=False,
        encoding="utf-8-sig",
    )
    module_definition_rows = []

    score_rows = []
    rescue_rows = []
    module_effect_rows = []
    pair_module_rows = []
    communication_test_rows = []
    for pair in PAIRS:
        sample_rows = []
        for sample in SAMPLES:
            sender = pseudobulk[
                (pseudobulk["sample"] == sample)
                & (pseudobulk["cell_type"] == pair["sender"])
            ]
            receiver = pseudobulk[
                (pseudobulk["sample"] == sample)
                & (pseudobulk["cell_type"] == pair["receiver"])
            ]
            if sender.empty or receiver.empty:
                continue
            ligand = float(sender.iloc[0].get(pair["ligand"], np.nan))
            receptor = float(receiver.iloc[0].get(pair["receptor"], np.nan))
            score_rows.append(
                {
                    "pair": pair["pair"],
                    "sample": sample,
                    "group": sender.iloc[0]["group"],
                    "sender": pair["sender"],
                    "receiver": pair["receiver"],
                    "ligand_expression": ligand,
                    "receptor_expression": receptor,
                    "communication_score": np.expm1(ligand) * np.expm1(receptor),
                }
            )
            sample_rows.append(score_rows[-1])
        pair_scores = pd.DataFrame(sample_rows)
        if pair_scores.empty:
            continue
        disease = pair_scores[pair_scores["group"] == "Disease"]
        control = pair_scores[pair_scores["group"] == "Control"]
        control_ligand = control["ligand_expression"].mean()
        control_receptor = control["receptor_expression"].mean()
        control_score = control["communication_score"].mean()
        disease_score = disease["communication_score"].mean()
        rescue_score = (
            np.expm1(control_ligand) * np.expm1(control_receptor)
        )
        communication_difference, communication_ci_low, communication_ci_high = (
            bootstrap_mean_difference(
                control["communication_score"].to_numpy(float),
                disease["communication_score"].to_numpy(float),
            )
        )
        communication_permutation_p = exact_permutation_mean_difference(
            control["communication_score"].to_numpy(float),
            disease["communication_score"].to_numpy(float),
        )
        denominator = control_score - disease_score
        gap_closure = (
            (rescue_score - disease_score) / denominator
            if abs(denominator) > 1e-12
            else np.nan
        )
        rescue_rows.append(
            {
                "pair": pair["pair"],
                "control_score": control_score,
                "disease_score": disease_score,
                "communication_restoration_proxy": rescue_score,
                "legacy_rescue_to_control_score": rescue_score,
                "control_minus_disease": denominator,
                "gap_closure_fraction": gap_closure,
                "ligand_KO_delta": disease_score,
                "receptor_KO_delta": disease_score,
            }
        )
        communication_test_rows.append(
            {
                "pair": pair["pair"],
                "n_control": int(len(control)),
                "n_disease": int(len(disease)),
                "control_mean": control_score,
                "disease_mean": disease_score,
                "difference_disease_minus_control": communication_difference,
                "bootstrap_ci_low": communication_ci_low,
                "bootstrap_ci_high": communication_ci_high,
                "exact_permutation_p": communication_permutation_p,
            }
        )

        module_genes = [
            gene
            for gene in MODULES[pair["receiver_module"]]
            if gene not in {pair["ligand"], pair["receptor"]}
            and gene in pseudobulk.columns
        ]
        module_cell_frame = pseudobulk[
            pseudobulk["cell_type"] == pair["receiver"]
        ].copy()
        module_reference = pseudobulk[
            pseudobulk["cell_type"] == pair["receiver"]
        ][module_genes]
        module_values = (
            module_cell_frame[module_genes] - module_reference.mean()
        ) / module_reference.std(ddof=0).replace(0, 1)
        receiver_module = pd.DataFrame(
            {
                "sample": module_cell_frame["sample"].to_numpy(),
                "module_score": module_values.mean(axis=1).to_numpy(),
            }
        )
        for row in module_cell_frame.itertuples(index=False):
            pair_module_rows.append(
                {
                    "pair": pair["pair"],
                    "receiver_module": pair["receiver_module"],
                    "sample": row.sample,
                    "group": row.group,
                    "cell_type": pair["receiver"],
                    "module_genes": ";".join(module_genes),
                    "module_score": float(
                        receiver_module.loc[
                            receiver_module["sample"] == row.sample,
                            "module_score",
                        ].iloc[0]
                    ),
                }
            )
        module_definition_rows.append(
            {
                "pair": pair["pair"],
                "receiver_module": pair["receiver_module"],
                "cell_type": pair["receiver"],
                "module_genes": ";".join(module_genes),
                "removed_ligand": pair["ligand"],
                "removed_receptor": pair["receptor"],
            }
        )
        merged = pair_scores.merge(receiver_module, on="sample", how="inner")
        if (
            len(merged) >= 4
            and merged["communication_score"].nunique() > 1
            and merged["module_score"].nunique() > 1
        ):
            x = merged["communication_score"].to_numpy(float)
            y = merged["module_score"].to_numpy(float)
            slope = stats.linregress(x, y)
            correlation = permutation_correlation(x, y)
            module_effect_rows.append(
                {
                    "pair": pair["pair"],
                    "receiver_module": pair["receiver_module"],
                    "module_genes": ";".join(module_genes),
                    "slope": slope.slope,
                    "parametric_p_value": slope.pvalue,
                    **correlation,
                    "predicted_KO_module_change": -slope.slope * disease_score,
                    "predicted_rescue_module_change": slope.slope
                    * (rescue_score - disease_score),
                    "n": len(merged),
                }
            )

    scores = pd.DataFrame(score_rows)
    scores.to_csv(
        OUT / "virtual_perturbation_communication_scores.csv",
        index=False,
        encoding="utf-8-sig",
    )
    rescue = pd.DataFrame(rescue_rows)
    rescue.to_csv(
        OUT / "virtual_perturbation_rescue_summary.csv",
        index=False,
        encoding="utf-8-sig",
    )
    communication_tests = pd.DataFrame(communication_test_rows)
    communication_tests.to_csv(
        OUT / "virtual_perturbation_communication_group_tests.csv",
        index=False,
        encoding="utf-8-sig",
    )
    module_effects = pd.DataFrame(module_effect_rows)
    module_effects.to_csv(
        OUT / "virtual_perturbation_module_coupling.csv",
        index=False,
        encoding="utf-8-sig",
    )
    pd.DataFrame(module_definition_rows).to_csv(
        OUT / "virtual_perturbation_module_definitions.csv",
        index=False,
        encoding="utf-8-sig",
    )
    pd.DataFrame(pair_module_rows).to_csv(
        OUT / "virtual_perturbation_pair_specific_module_scores.csv",
        index=False,
        encoding="utf-8-sig",
    )

    summary = {
        "samples": SAMPLES,
        "target_genes": TARGET_GENES,
        "modules": MODULES,
        "pair_results": rescue.to_dict(orient="records"),
        "communication_group_tests": communication_tests.to_dict(orient="records"),
        "module_coupling": module_effects.to_dict(orient="records"),
        "module_definitions": module_definition_rows,
        "pair_specific_module_scores_file": str(
            OUT / "virtual_perturbation_pair_specific_module_scores.csv"
        ),
        "inference": {
            "bootstrap_iterations": BOOTSTRAP_ITERATIONS,
            "permutation_iterations": PERMUTATION_ITERATIONS,
            "communication_test": (
                "Two-sided exact donor-label permutation test of the difference "
                "in mean communication score."
            ),
            "module_coupling_test": (
                "Two-sided permutation test of Pearson and Spearman correlations. "
                "Each pair uses the receptor-specific module after removing both "
                "ligand and receptor genes. The parametric regression p value is "
                "retained only as a sensitivity result."
            ),
        },
        "interpretation_boundary": (
            "Communication-level perturbation changes ligand or receptor expression "
            "and recomputes a mass-action score. It is not a gene-regulatory-network "
            "KO, a causal experiment, or a validated signalling measurement. "
            "Module coupling uses donor-level scores and is exploratory. "
            "With six donors, permutation p values are descriptive rather than "
            "confirmatory."
        ),
    }
    (OUT / "virtual_perturbation_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(json.dumps({"pairs": len(rescue), "modules": len(module_effects)}))


if __name__ == "__main__":
    main()
