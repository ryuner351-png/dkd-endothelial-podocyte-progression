from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "algorithm_upgrade_v2"
HARMONIZED = RESULTS / "D9_MR_harmonized_variants.csv"
MR_RESULTS = RESULTS / "D9_exploratory_MR_results.csv"

# GRCh37 gene windows used only to annotate whether an instrument is within
# +/-1 Mb of the encoded protein. This does not replace formal conditional or
# colocalization analysis.
GENE_WINDOWS = {
    "VEGFA": ("6", 43_738_000, 43_755_000),
    "KDR": ("4", 55_944_000, 55_992_000),
    "FGF1": ("5", 141_971_000, 142_077_000),
    "FGFR3": ("4", 1_799_000, 1_815_000),
    "SEMA6A": ("5", 115_780_000, 115_930_000),
}


def ivw(ratio: np.ndarray, ratio_se: np.ndarray) -> tuple[float, float, float]:
    weights = 1.0 / np.square(ratio_se)
    beta = float(np.sum(weights * ratio) / np.sum(weights))
    se = float(math.sqrt(1.0 / np.sum(weights)))
    p_value = float(2 * stats.norm.sf(abs(beta / se)))
    return beta, se, p_value


def annotate_cis_trans(row: pd.Series) -> tuple[str, int]:
    chromosome, start, end = GENE_WINDOWS[row["exposure"]]
    distance = (
        abs(int(row["POS"]) - round((start + end) / 2))
        if str(row["CHR"]) == chromosome
        else 10**12
    )
    return ("cis" if distance <= 1_000_000 else "trans", distance)


def main() -> None:
    harmonized = pd.read_csv(HARMONIZED)
    results = pd.read_csv(MR_RESULTS)
    instrument_rows = []
    leave_one_out_rows = []

    for (exposure, outcome), frame in harmonized.groupby(["exposure", "outcome"]):
        frame = frame.copy()
        annotations = frame.apply(annotate_cis_trans, axis=1)
        frame["instrument_class"] = [item[0] for item in annotations]
        frame["distance_to_gene_bp"] = [int(item[1]) for item in annotations]
        for row in frame.itertuples(index=False):
            instrument_rows.append(
                {
                    "exposure": exposure,
                    "outcome": outcome,
                    "SNP": row.SNP,
                    "CHR": row.CHR,
                    "POS": row.POS,
                    "instrument_class": row.instrument_class,
                    "distance_to_gene_bp": row.distance_to_gene_bp,
                    "beta_exposure": row.beta_exposure,
                    "se_exposure": row.se_exposure,
                    "beta_outcome_aligned": row.beta_outcome_aligned,
                    "se_outcome": row.se_outcome,
                    "f_statistic": row.f_statistic,
                    "wald_ratio": row.ratio,
                    "wald_ratio_se": row.ratio_se,
                    "ivw_weight": 1.0 / row.ratio_se**2,
                }
            )

        ratio = frame["ratio"].to_numpy(float)
        ratio_se = frame["ratio_se"].to_numpy(float)
        if len(frame) < 2:
            continue
        full_beta, _, _ = ivw(ratio, ratio_se)
        for omitted in range(len(frame)):
            keep = np.arange(len(frame)) != omitted
            beta, se, p_value = ivw(ratio[keep], ratio_se[keep])
            leave_one_out_rows.append(
                {
                    "exposure": exposure,
                    "outcome": outcome,
                    "omitted_SNP": frame.iloc[omitted]["SNP"],
                    "remaining_n_instruments": int(keep.sum()),
                    "loo_ivw_beta": beta,
                    "loo_ivw_se": se,
                    "loo_ivw_p": p_value,
                    "full_ivw_beta": full_beta,
                    "same_sign_as_full": bool(np.sign(beta) == np.sign(full_beta)),
                }
            )

    instruments = pd.DataFrame(instrument_rows).sort_values(
        ["exposure", "outcome", "instrument_class", "wald_ratio"]
    )
    loo = pd.DataFrame(leave_one_out_rows).sort_values(
        ["exposure", "outcome", "omitted_SNP"]
    )
    instruments.to_csv(
        RESULTS / "D9_MR_instrument_level.csv",
        index=False,
        encoding="utf-8-sig",
    )
    loo.to_csv(
        RESULTS / "D9_MR_leave_one_out.csv",
        index=False,
        encoding="utf-8-sig",
    )

    audit_rows = []
    for row in results.itertuples(index=False):
        subset = instruments[
            (instruments["exposure"] == row.exposure)
            & (instruments["outcome"] == row.outcome)
        ]
        loo_subset = loo[
            (loo["exposure"] == row.exposure)
            & (loo["outcome"] == row.outcome)
        ]
        cis_count = int((subset["instrument_class"] == "cis").sum())
        trans_count = int((subset["instrument_class"] == "trans").sum())
        same_direction = bool(
            len(subset) > 1
            and (
                subset["wald_ratio"].gt(0).all()
                or subset["wald_ratio"].lt(0).all()
            )
        )
        loo_stable = bool(
            loo_subset.empty or loo_subset["same_sign_as_full"].all()
        )
        robust = bool(
            row.n_instruments >= 2
            and cis_count >= 1
            and same_direction
            and loo_stable
            and np.isfinite(row.ivw_i2)
            and row.ivw_i2 < 0.5
            and row.bh_q < 0.05
        )
        if row.n_instruments == 1:
            classification = "single_instrument_exploratory"
        elif robust:
            classification = "directionally_robust_exploratory"
        else:
            classification = "fragile_exploratory"
        audit_rows.append(
            {
                "exposure": row.exposure,
                "outcome": row.outcome,
                "n_instruments": row.n_instruments,
                "n_cis": cis_count,
                "n_trans": trans_count,
                "all_wald_ratios_same_direction": same_direction,
                "leave_one_out_direction_stable": loo_stable,
                "ivw_i2": row.ivw_i2,
                "bh_q": row.bh_q,
                "robustness_classification": classification,
            }
        )
    audit = pd.DataFrame(audit_rows).sort_values(
        ["outcome", "exposure"]
    )
    audit.to_csv(
        RESULTS / "D9_MR_robustness_audit.csv",
        index=False,
        encoding="utf-8-sig",
    )
    summary = {
        "definitions": {
            "cis": "Within 1 Mb of the GRCh37 gene window.",
            "fragile_exploratory": (
                "Not robust by at least one of: fewer than two instruments, "
                "no cis instrument, discordant Wald ratios, leave-one-out sign "
                "change, I2 >= 0.5, or FDR q >= 0.05."
            ),
            "directionally_robust_exploratory": (
                "All prespecified descriptive criteria pass; this remains "
                "exploratory and is not confirmatory causal evidence."
            ),
        },
        "audit": audit.to_dict(orient="records"),
        "interpretation_boundary": (
            "Trans-pQTL instruments can reflect vertical pleiotropy or linkage "
            "rather than a target-specific effect. Formal colocalization and "
            "conditional analysis were not performed."
        ),
    }
    (RESULTS / "D9_MR_robustness_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "instrument_rows": len(instruments),
                "leave_one_out_rows": len(loo),
                "audit": audit.to_dict(orient="records"),
            },
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
