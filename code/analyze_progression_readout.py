from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, roc_auc_score
from sklearn.model_selection import LeaveOneOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "algorithm_upgrade_v2"
OUT = RESULTS / "progression_readout"
OUT.mkdir(parents=True, exist_ok=True)

RANDOM_SEED = 20261213
RNG = np.random.default_rng(RANDOM_SEED)

FULL_FEATURES = [
    "VEGFA_KDR",
    "EDN1_EDNRA",
    "fraction_Myeloid",
    "fraction_B_Plasma",
    "fraction_T_NK",
]
NO_B_FEATURES = [
    "VEGFA_KDR",
    "EDN1_EDNRA",
    "fraction_Myeloid",
    "fraction_T_NK",
]
COMPARISON_MODELS = {
    "vascular": [
        "VEGFA_KDR",
        "EDN1_EDNRA",
    ],
    "immune_deconvolution": [
        "fraction_Myeloid",
        "fraction_B_Plasma",
        "fraction_T_NK",
    ],
    "combined_deconvolution": FULL_FEATURES,
}


def make_model() -> object:
    return make_pipeline(
        StandardScaler(),
        LogisticRegression(
            C=0.5,
            solver="liblinear",
            random_state=20261210,
        ),
    )


def logit(values: np.ndarray) -> np.ndarray:
    values = np.clip(np.asarray(values, dtype=float), 1e-7, 1 - 1e-7)
    return np.log(values / (1 - values))


def nested_loo_platt(
    x: np.ndarray,
    outcomes: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    base_probability = np.zeros(len(outcomes))
    decision_score = np.zeros(len(outcomes))
    calibrated_probability = np.zeros(len(outcomes))
    for outer_train, outer_test in LeaveOneOut().split(x):
        x_train = x[outer_train]
        y_train = outcomes[outer_train]
        inner_probability = np.zeros(len(outer_train))
        for inner_train, inner_test in LeaveOneOut().split(x_train):
            inner_model = make_model().fit(
                x_train[inner_train],
                y_train[inner_train],
            )
            inner_probability[inner_test] = inner_model.predict_proba(
                x_train[inner_test]
            )[:, 1]
        calibrator = LogisticRegression(
            C=1e6,
            solver="lbfgs",
            random_state=20261210,
        ).fit(
            logit(inner_probability).reshape(-1, 1),
            y_train,
        )
        outer_model = make_model().fit(x_train, y_train)
        outer_probability = outer_model.predict_proba(x[outer_test])[:, 1]
        base_probability[outer_test] = outer_probability
        decision_score[outer_test] = outer_model.decision_function(
            x[outer_test]
        )
        calibrated_probability[outer_test] = calibrator.predict_proba(
            logit(outer_probability).reshape(-1, 1)
        )[:, 1]
    return (
        base_probability,
        calibrated_probability,
        decision_score,
    )


def bootstrap_auc(
    outcomes: np.ndarray,
    scores: np.ndarray,
    n_boot: int = 2000,
) -> tuple[float, float]:
    values = []
    n = len(outcomes)
    rng = np.random.default_rng(RANDOM_SEED)
    for _ in range(n_boot):
        indices = rng.integers(0, n, n)
        if len(np.unique(outcomes[indices])) < 2:
            continue
        values.append(roc_auc_score(outcomes[indices], scores[indices]))
    return float(np.quantile(values, 0.025)), float(np.quantile(values, 0.975))


def bootstrap_spearman(
    x: np.ndarray,
    y: np.ndarray,
    n_boot: int = 3000,
) -> tuple[float, float, float]:
    values = []
    n = len(x)
    for _ in range(n_boot):
        indices = RNG.integers(0, n, n)
        if np.ptp(x[indices]) == 0 or np.ptp(y[indices]) == 0:
            continue
        values.append(stats.spearmanr(x[indices], y[indices]).statistic)
    point = float(stats.spearmanr(x, y).statistic)
    return (
        point,
        float(np.quantile(values, 0.025)),
        float(np.quantile(values, 0.975)),
    )


def partial_spearman_rank(
    x: np.ndarray,
    y: np.ndarray,
    adjustment: np.ndarray,
) -> float:
    x_rank = stats.rankdata(x)
    y_rank = stats.rankdata(y)
    adjustment_rank = stats.rankdata(adjustment)
    design = np.column_stack([np.ones(len(adjustment_rank)), adjustment_rank])
    x_residual = x_rank - design @ np.linalg.lstsq(design, x_rank, rcond=None)[0]
    y_residual = y_rank - design @ np.linalg.lstsq(design, y_rank, rcond=None)[0]
    return float(np.corrcoef(x_residual, y_residual)[0, 1])


def bootstrap_auc_difference(
    outcomes: np.ndarray,
    score_a: np.ndarray,
    score_b: np.ndarray,
    n_boot: int = 5000,
) -> tuple[float, float, float, float]:
    values = []
    n = len(outcomes)
    rng = np.random.default_rng(RANDOM_SEED)
    for _ in range(n_boot):
        indices = rng.integers(0, n, n)
        if len(np.unique(outcomes[indices])) < 2:
            continue
        values.append(
            roc_auc_score(outcomes[indices], score_a[indices])
            - roc_auc_score(outcomes[indices], score_b[indices])
        )
    values = np.asarray(values)
    point = roc_auc_score(outcomes, score_a) - roc_auc_score(outcomes, score_b)
    lower, upper = np.quantile(values, [0.025, 0.975])
    p_value = 2 * min(
        (np.sum(values <= 0) + 1) / (len(values) + 1),
        (np.sum(values >= 0) + 1) / (len(values) + 1),
    )
    p_value = min(1.0, float(p_value))
    return float(point), float(lower), float(upper), float(p_value)


def wilson_interval(successes: int, total: int, z: float = 1.959963984540054) -> tuple[float, float]:
    if total == 0:
        return np.nan, np.nan
    proportion = successes / total
    denominator = 1 + z**2 / total
    center = (proportion + z**2 / (2 * total)) / denominator
    half = (
        z
        * np.sqrt(
            proportion * (1 - proportion) / total
            + z**2 / (4 * total**2)
        )
        / denominator
    )
    return float(max(0, center - half)), float(min(1, center + half))


def make_quantile_bins(probabilities: np.ndarray, n_bins: int = 3) -> list[np.ndarray]:
    order = np.argsort(probabilities, kind="mergesort")
    return [part.astype(int) for part in np.array_split(order, n_bins)]


def calibration_table(
    outcomes: np.ndarray,
    probabilities: np.ndarray,
) -> pd.DataFrame:
    rows = []
    for index, indices in enumerate(make_quantile_bins(probabilities)):
        observed_events = int(outcomes[indices].sum())
        observed_rate = float(outcomes[indices].mean())
        low, high = wilson_interval(observed_events, len(indices))
        rows.append(
            {
                "bin": index + 1,
                "n": len(indices),
                "mean_predicted": float(probabilities[indices].mean()),
                "observed": observed_rate,
                "observed_ci_low": low,
                "observed_ci_high": high,
            }
        )
    return pd.DataFrame(rows)


def calibration_metrics(
    outcomes: np.ndarray,
    probabilities: np.ndarray,
) -> dict[str, float]:
    linear_predictor = logit(probabilities)
    model = sm.GLM(
        outcomes,
        sm.add_constant(linear_predictor),
        family=sm.families.Binomial(),
    ).fit()
    intercept, slope = model.params
    bins = calibration_table(outcomes, probabilities)
    ece = float(
        np.sum(
            bins["n"]
            / bins["n"].sum()
            * np.abs(bins["observed"] - bins["mean_predicted"])
        )
    )
    return {
        "brier_score": float(brier_score_loss(outcomes, probabilities)),
        "calibration_intercept": float(intercept),
        "calibration_slope": float(slope),
        "calibration_slope_p": float(model.pvalues[1]),
        "expected_calibration_error": ece,
    }


def bootstrap_calibration_metrics(
    outcomes: np.ndarray,
    probabilities: np.ndarray,
    n_boot: int = 2000,
) -> dict[str, float]:
    rng = np.random.default_rng(RANDOM_SEED + 137)
    records: dict[str, list[float]] = {
        "brier_score": [],
        "calibration_intercept": [],
        "calibration_slope": [],
        "expected_calibration_error": [],
    }
    n = len(outcomes)
    for _ in range(n_boot):
        indices = rng.integers(0, n, n)
        if len(np.unique(outcomes[indices])) < 2:
            continue
        try:
            values = calibration_metrics(outcomes[indices], probabilities[indices])
        except Exception:
            continue
        for key in records:
            value = values.get(key, np.nan)
            if np.isfinite(value):
                records[key].append(float(value))
    output: dict[str, float] = {}
    for key, values in records.items():
        if not values:
            output[f"{key}_ci_low"] = np.nan
            output[f"{key}_ci_high"] = np.nan
            continue
        lower, upper = np.quantile(values, [0.025, 0.975])
        output[f"{key}_ci_low"] = float(lower)
        output[f"{key}_ci_high"] = float(upper)
    return output


def jonckheere_statistic(values: np.ndarray, groups: np.ndarray) -> tuple[float, float]:
    ordered = np.unique(groups)
    concordant = 0.0
    possible = 0
    for left_index, left_group in enumerate(ordered[:-1]):
        left = values[groups == left_group]
        for right_group in ordered[left_index + 1 :]:
            right = values[groups == right_group]
            possible += len(left) * len(right)
            for left_value in left:
                concordant += np.sum(right > left_value) + 0.5 * np.sum(right == left_value)
    return float(concordant / possible), int(possible)


def ordinal_trend_test(
    values: np.ndarray,
    stages: np.ndarray,
    n_permutations: int = 20000,
) -> dict[str, object]:
    observed, possible = jonckheere_statistic(values, stages)
    null = np.empty(n_permutations)
    for index in range(n_permutations):
        null[index] = jonckheere_statistic(values, RNG.permutation(stages))[0]
    p_value = float((1 + np.sum(null >= observed)) / (n_permutations + 1))
    spearman = stats.spearmanr(values, stages)
    group_values = {
        str(stage): values[stages == stage]
        for stage in [0, 1, 2]
    }
    medians = {
        key: float(np.median(group))
        for key, group in group_values.items()
    }
    return {
        "statistic": observed,
        "possible_pairs": possible,
        "permutation_p": p_value,
        "null_mean": float(null.mean()),
        "standardized_z": float((observed - null.mean()) / null.std(ddof=1)),
        "spearman_rho": float(spearman.statistic),
        "spearman_p": float(spearman.pvalue),
        "group_n": {key: len(group) for key, group in group_values.items()},
        "group_medians": medians,
        "monotonic_medians": bool(medians["0"] < medians["1"] < medians["2"]),
    }


def decision_curve(
    outcomes: np.ndarray,
    probabilities: np.ndarray,
) -> pd.DataFrame:
    prevalence = float(outcomes.mean())
    rows = []
    for threshold in np.round(np.arange(0.05, 0.801, 0.01), 2):
        predicted = probabilities >= threshold
        true_positive = np.sum(predicted & (outcomes == 1))
        false_positive = np.sum(predicted & (outcomes == 0))
        odds = threshold / (1 - threshold)
        model_nb = true_positive / len(outcomes) - false_positive / len(outcomes) * odds
        treat_all_nb = prevalence - (1 - prevalence) * odds
        rows.append(
            {
                "threshold": threshold,
                "model_net_benefit": float(model_nb),
                "treat_all_net_benefit": float(treat_all_nb),
                "treat_none_net_benefit": 0.0,
                "model_advantage": float(
                    model_nb - max(treat_all_nb, 0.0)
                ),
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    features = pd.read_csv(
        RESULTS / "bulk_progression_risk_features.csv",
        encoding="utf-8-sig",
    )
    summary = json.loads(
        (RESULTS / "bulk_immune_risk_summary.json").read_text(encoding="utf-8")
    )
    training = features[features["dataset"] == "GSE142025"].copy()
    outcomes = (training["group"] != "Control").astype(int).to_numpy()
    stages = training["group"].map(
        {"Control": 0, "Early": 1, "Advanced": 2}
    ).to_numpy(dtype=int)

    readout_rows = []
    metric_rows = []
    b_association_rows = []
    calibration_outputs = []
    dca_outputs = []
    comparison_rows = []
    comparison_scores: dict[str, dict[str, np.ndarray]] = {}

    for model_name, model_features in COMPARISON_MODELS.items():
        final_model = make_model().fit(
            training[model_features].to_numpy(),
            outcomes,
        )
        for dataset, frame in features[
            features["dataset"] != "GSE142025"
        ].groupby("dataset"):
            external_outcomes = (
                frame["group"] != "Control"
            ).astype(int).to_numpy()
            decision = final_model.decision_function(
                frame[model_features].to_numpy()
            )
            probability = final_model.predict_proba(
                frame[model_features].to_numpy()
            )[:, 1]
            external_auc = roc_auc_score(external_outcomes, decision)
            low, high = bootstrap_auc(external_outcomes, decision)
            comparison_rows.append(
                {
                    "model": model_name,
                    "dataset": dataset,
                    "n": len(frame),
                    "auc": float(external_auc),
                    "ci_low": low,
                    "ci_high": high,
                    "probability_min": float(probability.min()),
                    "probability_max": float(probability.max()),
                    "probability_saturated": bool(
                        np.ptp(probability) < 1e-6
                    ),
                }
            )
            comparison_scores.setdefault(dataset, {})[model_name] = decision

    comparison_difference_rows = []
    for dataset, scores in comparison_scores.items():
        frame = features[features["dataset"] == dataset]
        outcomes_for_comparison = (
            frame["group"] != "Control"
        ).astype(int).to_numpy()
        for left, right in [
            ("immune_deconvolution", "combined_deconvolution"),
            ("vascular", "combined_deconvolution"),
            ("vascular", "immune_deconvolution"),
        ]:
            point, lower, upper, p_value = bootstrap_auc_difference(
                outcomes_for_comparison,
                scores[left],
                scores[right],
            )
            comparison_difference_rows.append(
                {
                    "dataset": dataset,
                    "left_model": left,
                    "right_model": right,
                    "auc_difference": point,
                    "ci_low": lower,
                    "ci_high": upper,
                    "bootstrap_p": p_value,
                }
            )

    for model_name, model_features in [
        ("five_feature", FULL_FEATURES),
        ("leave_B_plasma_out", NO_B_FEATURES),
    ]:
        x_training = training[model_features].to_numpy()
        final_model = make_model().fit(x_training, outcomes)

        (
            base_loo_probability,
            calibrated_loo_probability,
            loo_decision,
        ) = nested_loo_platt(x_training, outcomes)

        training_auc = roc_auc_score(
            outcomes,
            calibrated_loo_probability,
        )
        training_low, training_high = bootstrap_auc(
            outcomes,
            calibrated_loo_probability,
        )
        ordinal = ordinal_trend_test(calibrated_loo_probability, stages)
        metrics = {
            "model": model_name,
            "features": model_features,
            "training_loo_auc": float(training_auc),
            "training_loo_auc_ci_low": training_low,
            "training_loo_auc_ci_high": training_high,
            "ordinal_validation": ordinal,
        }
        if model_name == "five_feature":
            calibration = calibration_metrics(
                outcomes,
                calibrated_loo_probability,
            )
            metrics.update(calibration)
            metrics.update(
                bootstrap_calibration_metrics(
                    outcomes,
                    calibrated_loo_probability,
                )
            )
            calibration_bins = calibration_table(
                outcomes,
                calibrated_loo_probability,
            )
            calibration_bins.insert(0, "model", model_name)
            calibration_outputs.append(calibration_bins)
            dca = decision_curve(
                outcomes,
                calibrated_loo_probability,
            )
            dca.insert(0, "model", model_name)
            dca_outputs.append(dca)
            advantage = dca[dca["model_advantage"] > 1e-12]
            metrics["decision_curve_advantage_threshold_min"] = float(
                advantage["threshold"].min()
            )
            metrics["decision_curve_advantage_threshold_max"] = float(
                advantage["threshold"].max()
            )

        training_lookup = training.set_index("sample")
        for sample, probability, calibrated_probability, decision in zip(
            training["sample"],
            base_loo_probability,
            calibrated_loo_probability,
            loo_decision,
        ):
            readout_rows.append(
                {
                    "model": model_name,
                    "dataset": "GSE142025",
                    "sample": sample,
                    "group": training_lookup.loc[sample, "group"],
                    "stage": int(
                        {"Control": 0, "Early": 1, "Advanced": 2}[
                            training_lookup.loc[sample, "group"]
                        ]
                    ),
                    "observed": int(
                        training_lookup.loc[sample, "group"] != "Control"
                    ),
                    "base_probability": probability,
                    "calibrated_probability": calibrated_probability,
                    "decision_score": decision,
                    "probability_scale": (
                        "nested_leave_one_out_platt"
                    ),
                }
            )

        external_rows = []
        for dataset, frame in features[
            features["dataset"] != "GSE142025"
        ].groupby("dataset"):
            external_outcomes = (
                frame["group"] != "Control"
            ).astype(int).to_numpy()
            decision = final_model.decision_function(
                frame[model_features].to_numpy()
            )
            probability = final_model.predict_proba(
                frame[model_features].to_numpy()
            )[:, 1]
            external_auc = roc_auc_score(external_outcomes, decision)
            low, high = bootstrap_auc(external_outcomes, decision)
            metrics.setdefault("external_transport", []).append(
                {
                    "dataset": dataset,
                    "n": len(frame),
                    "auc": float(external_auc),
                    "auc_ci_low": low,
                    "auc_ci_high": high,
                    "probability_min": float(probability.min()),
                    "probability_max": float(probability.max()),
                    "probability_saturated": bool(
                        np.ptp(probability) < 1e-6
                    ),
                }
            )
            for sample, group, observed, probability_value, decision_value in zip(
                frame["sample"],
                frame["group"],
                external_outcomes,
                probability,
                decision,
            ):
                external_rows.append(
                    {
                        "model": model_name,
                        "dataset": dataset,
                        "sample": sample,
                        "group": group,
                        "stage": 0 if group == "Control" else 1,
                        "observed": int(observed),
                        "base_probability": float(probability_value),
                        "calibrated_probability": np.nan,
                        "decision_score": float(decision_value),
                        "probability_scale": "external_frozen",
                    }
                )
        readout_rows.extend(external_rows)
        metric_rows.append(metrics)

    readout = pd.DataFrame(readout_rows)
    readout["within_cohort_percentile"] = readout.groupby(
        ["model", "dataset"]
    )["decision_score"].rank(pct=True, method="average")
    readout["within_cohort_percentile"] *= 100

    b_values = features.set_index(["dataset", "sample"])[
        "fraction_B_Plasma"
    ]
    readout["fraction_B_Plasma"] = [
        float(b_values.loc[(dataset, sample)])
        for dataset, sample in zip(
            readout["dataset"],
            readout["sample"],
        )
    ]
    for (model_name, dataset), frame in readout.groupby(
        ["model", "dataset"]
    ):
        point, low, high = bootstrap_spearman(
            frame["within_cohort_percentile"].to_numpy(float),
            frame["fraction_B_Plasma"].to_numpy(float),
        )
        b_association_rows.append(
            {
                "model": model_name,
                "dataset": dataset,
                "n": len(frame),
                "spearman_rho": point,
                "ci_low": low,
                "ci_high": high,
                "partial_rho_adjusted_for_stage": partial_spearman_rank(
                    frame["within_cohort_percentile"].to_numpy(float),
                    frame["fraction_B_Plasma"].to_numpy(float),
                    (
                        frame["stage"].to_numpy(float)
                        if dataset == "GSE142025"
                        else frame["observed"].to_numpy(float)
                    ),
                ),
            }
        )

    readout.to_csv(
        OUT / "progression_readout_predictions.csv",
        index=False,
        encoding="utf-8-sig",
    )
    calibration = pd.concat(calibration_outputs, ignore_index=True)
    calibration.to_csv(
        OUT / "progression_readout_calibration_bins.csv",
        index=False,
        encoding="utf-8-sig",
    )
    dca = pd.concat(dca_outputs, ignore_index=True)
    dca.to_csv(
        OUT / "progression_readout_decision_curve.csv",
        index=False,
        encoding="utf-8-sig",
    )
    b_association = pd.DataFrame(b_association_rows)
    b_association.to_csv(
        OUT / "progression_readout_B_plasma_association.csv",
        index=False,
        encoding="utf-8-sig",
    )
    comparison = pd.DataFrame(comparison_rows)
    comparison.to_csv(
        OUT / "progression_readout_external_auc.csv",
        index=False,
        encoding="utf-8-sig",
    )
    comparison_difference = pd.DataFrame(comparison_difference_rows)
    comparison_difference.to_csv(
        OUT / "progression_readout_auc_differences.csv",
        index=False,
        encoding="utf-8-sig",
    )

    model_metrics = {
        row["model"]: row
        for row in metric_rows
    }
    coefficient_stability = summary["risk_coefficient_bootstrap"]
    output_summary = {
        "release": "v1.0.21",
        "random_seed": RANDOM_SEED,
        "outcome_definition": (
            "GSE142025 any non-control stage versus control; used for a "
            "cross-sectional progression-associated readout, not a "
            "time-to-event clinical outcome."
        ),
        "training_n": len(training),
        "probability_scale": (
            "Nested leave-one-out Platt calibration. For each outer "
            "leave-one-out fold, inner leave-one-out predictions from the "
            "outer-training samples fit the Platt calibrator, which is then "
            "applied to the held-out sample."
        ),
        "comparison_external_auc": comparison.to_dict(orient="records"),
        "comparison_auc_differences": comparison_difference.to_dict(
            orient="records"
        ),
        "models": model_metrics,
        "B_plasma_association": b_association.to_dict(orient="records"),
        "coefficient_stability": coefficient_stability,
        "external_probability_policy": (
            "Absolute probabilities were not recalibrated in independent "
            "cohorts. Frozen training-scale probabilities saturated at 1 in "
            "GSE30528 and GSE30529. External performance is therefore reported "
            "as within-cohort rank discrimination."
        ),
        "interpretation_boundary": (
            "The readout is a cross-sectional progression-associated index. "
            "Calibration and decision-curve estimates are exploratory and are "
            "reported only for the GSE142025 binary progression label. They do "
            "not establish calibration for incident progression, eGFR decline, "
            "kidney failure or treatment benefit."
        ),
    }
    (OUT / "progression_readout_summary.json").write_text(
        json.dumps(output_summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(json.dumps(output_summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
