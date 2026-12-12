from __future__ import annotations

import gzip
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.miscmodels.ordinal_model import OrderedModel


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
OUT = RESULTS / "algorithm_upgrade_v2"
OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(20261210)

STAGES = {"Control": 0, "Early_DN": 1, "Advanced_DN": 2}
STAGE_LABELS = ["Control", "Early_DN", "Advanced_DN"]
PAIRS = {
    "VEGFA_KDR": ("VEGFA", "KDR"),
    "VEGFA_FLT1": ("VEGFA", "FLT1"),
    "FGF1_FGFR3": ("FGF1", "FGFR3"),
    "EDN1_EDNRA": ("EDN1", "EDNRA"),
    "SEMA6A_PLXNA2": ("SEMA6A", "PLXNA2"),
}
PODOCYTE_MARKERS = ["NPHS1", "NPHS2", "PODXL", "WT1"]
ENDOTHELIAL_MARKERS = ["PECAM1", "EMCN", "FLT1", "KDR"]


def read_sample(path: Path) -> dict[str, float]:
    values: dict[str, float] = {}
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
    if code.startswith("N"):
        return "Control"
    raise ValueError(name)


def hedges_g(disease: np.ndarray, control: np.ndarray) -> float:
    n1, n0 = len(disease), len(control)
    pooled_variance = (
        (n1 - 1) * disease.var(ddof=1) + (n0 - 1) * control.var(ddof=1)
    ) / (n1 + n0 - 2)
    if pooled_variance <= 0:
        return float("nan")
    correction = 1 - 3 / (4 * (n1 + n0) - 9)
    return correction * (disease.mean() - control.mean()) / np.sqrt(pooled_variance)


def hedges_g_variance(effect: float, n_disease: int, n_control: int) -> float:
    return (
        (n_disease + n_control) / (n_disease * n_control)
        + effect**2 / (2 * (n_disease + n_control))
    )


def bootstrap_ci(
    statistic,
    data,
    *,
    paired: bool | None = None,
) -> tuple[float, float, str]:
    try:
        result = stats.bootstrap(
            data,
            statistic,
            n_resamples=5000,
            method="BCa",
            paired=paired,
            random_state=RNG,
            vectorized=False,
        )
        return float(result.confidence_interval.low), float(
            result.confidence_interval.high
        ), "BCa"
    except Exception:
        method = "percentile"
        if paired:
            result = stats.bootstrap(
                data,
                statistic,
                n_resamples=5000,
                method="percentile",
                paired=True,
                random_state=RNG,
                vectorized=False,
            )
        else:
            result = stats.bootstrap(
                data,
                statistic,
                n_resamples=5000,
                method="percentile",
                random_state=RNG,
                vectorized=False,
            )
        return float(result.confidence_interval.low), float(
            result.confidence_interval.high
        ), method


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


def dersimonian_laird(effects: np.ndarray, ses: np.ndarray) -> dict[str, float]:
    weights = 1.0 / np.square(ses)
    fixed = float(np.sum(weights * effects) / np.sum(weights))
    q = float(np.sum(weights * np.square(effects - fixed)))
    df = len(effects) - 1
    c = float(np.sum(weights) - np.sum(np.square(weights)) / np.sum(weights))
    tau2 = max(0.0, (q - df) / c) if c > 0 and df > 0 else 0.0
    random_weights = 1.0 / (np.square(ses) + tau2)
    pooled = float(np.sum(random_weights * effects) / np.sum(random_weights))
    se = float(math.sqrt(1.0 / np.sum(random_weights)))
    i2 = max(0.0, (q - df) / q) if q > 0 and df > 0 else 0.0
    return {
        "pooled_effect": pooled,
        "pooled_se": se,
        "ci_low": pooled - 1.96 * se,
        "ci_high": pooled + 1.96 * se,
        "tau2": tau2,
        "i2": i2,
        "q": q,
        "n_cohorts": len(effects),
    }


def main() -> None:
    samples = []
    for path in sorted((DATA / "GSE142025_samples").glob("*.txt.gz")):
        group = group_from_name(path.name)
        samples.append({"sample": path.name.split("_", 1)[0], "group": group, "values": read_sample(path)})
    samples.sort(key=lambda row: (STAGES[row["group"]], row["sample"]))

    podocyte_program = np.array(
        [np.mean([row["values"][gene] for gene in PODOCYTE_MARKERS]) for row in samples]
    )
    endothelial_program = np.array(
        [np.mean([row["values"][gene] for gene in ENDOTHELIAL_MARKERS]) for row in samples]
    )
    stage = np.array([STAGES[row["group"]] for row in samples], dtype=int)

    rows = []
    for pair_name, (ligand, receptor) in PAIRS.items():
        if not all(
            ligand in row["values"] and receptor in row["values"] for row in samples
        ):
            continue
        score = np.array(
            [
                (row["values"][ligand] + row["values"][receptor]) / 2.0
                for row in samples
            ]
        )
        control = score[stage == 0]
        advanced = score[stage == 2]
        noncontrol = score[stage > 0]
        effect = hedges_g(advanced, control)
        effect_ci_low, effect_ci_high, ci_method = bootstrap_ci(
            hedges_g,
            (advanced, control),
            paired=False,
        )
        all_noncontrol_effect = hedges_g(noncontrol, control)
        all_noncontrol_ci_low, all_noncontrol_ci_high, all_noncontrol_ci_method = bootstrap_ci(
            hedges_g,
            (noncontrol, control),
            paired=False,
        )

        def stage_correlation(x, y):
            return float(np.corrcoef(x, y)[0, 1])

        stage_r = stage_correlation(score, stage)
        corr_ci_low, corr_ci_high, corr_method = bootstrap_ci(
            lambda x, y: stage_correlation(np.asarray(x), np.asarray(y)),
            (score, stage),
            paired=True,
        )

        frame = pd.DataFrame(
            {
                "stage": stage,
                "pair": score,
                "podocyte": podocyte_program,
                "endothelial": endothelial_program,
            }
        )
        ordered = OrderedModel.from_formula(
            "stage ~ pair + podocyte + endothelial",
            frame,
            distr="logit",
        ).fit(method="bfgs", disp=False)
        ordered_coef = float(ordered.params.get("pair", np.nan))
        ordered_p = float(ordered.pvalues.get("pair", np.nan))
        rows.append(
            {
                "dataset": "GSE142025",
                "pair": pair_name,
                "n_control": len(control),
                "n_advanced": len(advanced),
                "n_all_noncontrol": len(noncontrol),
                "hedges_g": effect,
                "hedges_g_bca_low": effect_ci_low,
                "hedges_g_bca_high": effect_ci_high,
                "hedges_g_ci_method": ci_method,
                "hedges_g_all_noncontrol": all_noncontrol_effect,
                "hedges_g_all_noncontrol_bca_low": all_noncontrol_ci_low,
                "hedges_g_all_noncontrol_bca_high": all_noncontrol_ci_high,
                "hedges_g_all_noncontrol_ci_method": all_noncontrol_ci_method,
                "stage_pearson_r": stage_r,
                "stage_pearson_bca_low": corr_ci_low,
                "stage_pearson_bca_high": corr_ci_high,
                "stage_pearson_ci_method": corr_method,
                "ordered_logit_pair_coef": ordered_coef,
                "ordered_logit_pair_pvalue": ordered_p,
                "ordered_logit_aic": float(ordered.aic),
                "ordered_logit_flag": (
                    "quasi_separation"
                    if abs(ordered_coef) > 5
                    else "stable_enough_for_sensitivity_only"
                ),
            }
        )
    gse142025 = pd.DataFrame(rows)
    gse142025.to_csv(OUT / "GSE142025_BCa_ordered_logit.csv", index=False, encoding="utf-8-sig")

    external = pd.read_csv(RESULTS / "external_bulk_validation.csv")
    external = external[external["metric_type"] == "candidate_pair"].copy()
    external["pair_key"] = (
        external["metric"].str.replace(">", "_", regex=False)
    )
    meta_rows = []
    for pair in sorted(set(external["pair_key"]).union(gse142025["pair"])):
        effects = []
        ses = []
        labels = []
        external_pair = external[
            (external["pair_key"] == pair)
            & (external["dataset"] != "GSE30529")
        ]
        for _, row in external_pair.iterrows():
            effects.append(float(row["hedges_g"]))
            ses.append(
                math.sqrt(
                    hedges_g_variance(
                        float(row["hedges_g"]),
                        int(row["n_disease"]),
                        int(row["n_control"]),
                    )
                )
            )
            labels.append(row["dataset"])
        own = gse142025[gse142025["pair"] == pair]
        if not own.empty:
            row = own.iloc[0]
            effects.append(float(row["hedges_g"]))
            ses.append(
                math.sqrt(
                    hedges_g_variance(
                        float(row["hedges_g"]),
                        int(row["n_advanced"]),
                        int(row["n_control"]),
                    )
                )
            )
            labels.append("GSE142025")
        if len(effects) < 2:
            continue
        meta = dersimonian_laird(np.asarray(effects), np.asarray(ses))
        meta_rows.append(
            {
                "pair": pair,
                "cohorts": ";".join(labels),
                **meta,
            }
        )
    meta = pd.DataFrame(meta_rows)
    meta.to_csv(OUT / "bulk_random_effects_meta.csv", index=False, encoding="utf-8-sig")

    all_noncontrol_rows = []
    for pair in sorted(set(external["pair_key"]).union(gse142025["pair"])):
        effects = []
        ses = []
        labels = []
        external_pair = external[
            (external["pair_key"] == pair)
            & (external["dataset"] != "GSE30529")
        ]
        for _, row in external_pair.iterrows():
            effects.append(float(row["hedges_g"]))
            ses.append(
                math.sqrt(
                    hedges_g_variance(
                        float(row["hedges_g"]),
                        int(row["n_disease"]),
                        int(row["n_control"]),
                    )
                )
            )
            labels.append(row["dataset"])
        own = gse142025[gse142025["pair"] == pair]
        if not own.empty:
            row = own.iloc[0]
            effects.append(float(row["hedges_g_all_noncontrol"]))
            ses.append(
                math.sqrt(
                    hedges_g_variance(
                        float(row["hedges_g_all_noncontrol"]),
                        int(row["n_all_noncontrol"]),
                        int(row["n_control"]),
                    )
                )
            )
            labels.append("GSE142025_all_noncontrol")
        if len(effects) < 2:
            continue
        estimate = dersimonian_laird(np.asarray(effects), np.asarray(ses))
        all_noncontrol_rows.append(
            {
                "pair": pair,
                "cohorts": ";".join(labels),
                **estimate,
            }
        )
    pd.DataFrame(all_noncontrol_rows).to_csv(
        OUT / "bulk_random_effects_meta_all_noncontrol_sensitivity.csv",
        index=False,
        encoding="utf-8-sig",
    )

    sensitivity_rows = []
    for pair in sorted(set(external["pair_key"])):
        glm = external[
            (external["pair_key"] == pair)
            & external["dataset"].isin(["GSE30528", "GSE96804"])
        ]
        if len(glm) != 2:
            continue
        effects = glm["hedges_g"].to_numpy(float)
        ses = np.sqrt(
            np.asarray(
                [
                    hedges_g_variance(
                        float(row["hedges_g"]),
                        int(row["n_disease"]),
                        int(row["n_control"]),
                    )
                    for _, row in glm.iterrows()
                ],
                dtype=float,
            )
        )
        estimate = dersimonian_laird(effects, ses)
        sensitivity_rows.append(
            {
                "pair": pair,
                "cohorts": ";".join(glm["dataset"].tolist()),
                **estimate,
            }
        )
    pd.DataFrame(sensitivity_rows).to_csv(
        OUT / "bulk_glomerular_sensitivity_meta.csv",
        index=False,
        encoding="utf-8-sig",
    )

    summary = {
        "gse142025_pairs": gse142025.to_dict(orient="records"),
        "random_effects_meta": meta.to_dict(orient="records"),
        "notes": [
            "BCa confidence intervals use 5,000 resamples and fall back to percentile intervals only when BCa is numerically undefined.",
            "Ordered logistic models use the three ordered stages with podocyte and endothelial program covariates.",
            "Random-effects meta-analysis uses the DerSimonian-Laird estimator; heterogeneity is summarized by I2 and tau2.",
            "Primary and sensitivity meta-analyses use the analytic large-sample Hedges g variance; individual-cohort confidence intervals remain bootstrap-based for display.",
        ],
    }
    (OUT / "bulk_statistics_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(json.dumps({"rows": len(gse142025), "meta_rows": len(meta)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
