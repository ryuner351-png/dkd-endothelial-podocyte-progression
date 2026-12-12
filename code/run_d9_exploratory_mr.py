from __future__ import annotations

import gzip
import json
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats


ROOT = Path(__file__).resolve().parents[1]
D9 = ROOT / "data" / "D9"
OUT = ROOT / "results" / "algorithm_upgrade_v2"
OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(20261210)

EXPOSURES = {
    "VEGFA": D9 / "pqtl" / "VEGFA_prot-a-3198.vcf.gz",
    "KDR": D9 / "pqtl" / "KDR_prot-a-1622.vcf.gz",
    "FGF1": D9 / "pqtl" / "FGF1_prot-a-1088.vcf.gz",
    "FGFR3": D9 / "pqtl" / "FGFR3_prot-a-1103.vcf.gz",
    "SEMA6A": D9 / "pqtl" / "SEMA6A_prot-a-2678.vcf.gz",
}
OUTCOMES = {
    "CKD": D9 / "ckdgen" / "ckd_wuttke2019.txt.gz",
    "eGFR": D9 / "ckdgen" / "egfr_wuttke2019.txt.gz",
    "eGFR_diabetes": D9 / "ckdgen" / "egfr_diabetes_winkler2022.txt.gz",
}


def read_exposure_ivs(gene: str, path: Path) -> pd.DataFrame:
    records = []
    format_fields = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            fmt = fields[8].split(":")
            values = fields[9].split(":")
            data = dict(zip(fmt, values))
            try:
                lp = float(data.get("LP", "nan"))
                effect = float(data.get("ES", "nan"))
                se = float(data.get("SE", "nan"))
                af = float(data.get("AF", "nan"))
            except ValueError:
                continue
            if not np.isfinite([lp, effect, se, af]).all() or se <= 0:
                continue
            if lp < 7.30103:
                continue
            records.append(
                {
                    "exposure": gene,
                    "CHR": fields[0],
                    "POS": int(fields[1]),
                    "SNP": fields[2],
                    "REF": fields[3],
                    "ALT": fields[4],
                    "beta_exposure": effect,
                    "se_exposure": se,
                    "p_exposure": 10 ** (-lp),
                    "eaf": af,
                }
            )
    frame = pd.DataFrame(records)
    if frame.empty:
        return frame
    frame = frame.sort_values("p_exposure")
    selected = []
    for row in frame.itertuples(index=False):
        independent = all(
            row.CHR != chosen.CHR or abs(row.POS - chosen.POS) >= 1_000_000
            for chosen in selected
        )
        if independent:
            selected.append(row)
        if len(selected) >= 20:
            break
    return pd.DataFrame(selected)


def read_outcome(path: Path, needed_snps: set[str]) -> pd.DataFrame:
    rows = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        header_line = next(handle).rstrip("\n")
        if path.name.startswith("egfr_diabetes"):
            header = header_line.split("\t")
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                row = dict(zip(header, fields))
                if row.get("rsid") not in needed_snps:
                    continue
                try:
                    rows.append(
                        {
                            "SNP": row["rsid"],
                            "allele1": row["Allele1"].upper(),
                            "allele2": row["Allele2"].upper(),
                            "beta_outcome": float(row["Effect.dm"]),
                            "se_outcome": float(row["StdErr.dm"]),
                            "p_outcome": float(row["P.value.dm"]),
                        }
                    )
                except (KeyError, ValueError):
                    continue
        else:
            header = header_line.replace("P-value", "P_value").split()
            for line in handle:
                fields = line.split()
                if len(fields) != len(header):
                    continue
                row = dict(zip(header, fields))
                if row.get("RSID") not in needed_snps:
                    continue
                try:
                    rows.append(
                        {
                            "SNP": row["RSID"],
                            "allele1": row["Allele1"].upper(),
                            "allele2": row["Allele2"].upper(),
                            "beta_outcome": float(row["Effect"]),
                            "se_outcome": float(row["StdErr"]),
                            "p_outcome": float(row["P_value"]),
                        }
                    )
                except (KeyError, ValueError):
                    continue
    return pd.DataFrame(rows)


def harmonize(exposure: pd.DataFrame, outcome: pd.DataFrame) -> pd.DataFrame:
    merged = exposure.merge(outcome, on="SNP", how="inner")
    rows = []
    for row in merged.itertuples(index=False):
        ref = row.REF.upper()
        alt = row.ALT.upper()
        a1 = row.allele1.upper()
        a2 = row.allele2.upper()
        if {ref, alt} == {"A", "T"} or {ref, alt} == {"C", "G"}:
            continue
        if a1 == alt and a2 == ref:
            beta_outcome = row.beta_outcome
        elif a1 == ref and a2 == alt:
            beta_outcome = -row.beta_outcome
        else:
            continue
        rows.append(
            {
                **row._asdict(),
                "beta_outcome_aligned": beta_outcome,
                "ratio": beta_outcome / row.beta_exposure,
                "ratio_se": row.se_outcome / abs(row.beta_exposure),
                "f_statistic": (row.beta_exposure / row.se_exposure) ** 2,
            }
        )
    return pd.DataFrame(rows)


def weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    order = np.argsort(values)
    values = values[order]
    weights = weights[order]
    cumulative = np.cumsum(weights)
    cutoff = cumulative[-1] / 2.0
    return float(values[np.searchsorted(cumulative, cutoff)])


def mr_methods(hr: pd.DataFrame) -> dict:
    x = hr["beta_exposure"].to_numpy(float)
    y = hr["beta_outcome_aligned"].to_numpy(float)
    se_y = hr["se_outcome"].to_numpy(float)
    ratio = y / x
    ratio_se = se_y / np.abs(x)
    weights = 1.0 / np.square(ratio_se)
    fixed_beta = float(np.sum(weights * ratio) / np.sum(weights))
    fixed_se = float(math.sqrt(1.0 / np.sum(weights)))
    fixed_p = float(2 * stats.norm.sf(abs(fixed_beta / fixed_se)))
    if len(ratio) >= 2:
        q = float(np.sum(weights * np.square(ratio - fixed_beta)))
        q_df = len(ratio) - 1
        q_p = float(stats.chi2.sf(q, q_df))
        i2 = max(0.0, (q - q_df) / q) if q > 0 else 0.0
        c_dl = float(np.sum(weights) - np.sum(np.square(weights)) / np.sum(weights))
        tau2 = max(0.0, (q - q_df) / c_dl) if c_dl > 0 else 0.0
        random_weights = 1.0 / (np.square(ratio_se) + tau2)
        random_beta = float(
            np.sum(random_weights * ratio) / np.sum(random_weights)
        )
        random_se = float(math.sqrt(1.0 / np.sum(random_weights)))
        random_p = float(
            2 * stats.norm.sf(abs(random_beta / random_se))
        )
        multiplicative_se = float(
            fixed_se * math.sqrt(max(1.0, q / q_df))
        )
        multiplicative_p = float(
            2 * stats.norm.sf(abs(fixed_beta / multiplicative_se))
        )
    else:
        q = np.nan
        q_p = np.nan
        i2 = np.nan
        tau2 = np.nan
        random_beta = fixed_beta
        random_se = fixed_se
        random_p = fixed_p
        multiplicative_se = np.nan
        multiplicative_p = np.nan

    if len(ratio) >= 3:
        boot = []
        for _ in range(2000):
            sample = RNG.integers(0, len(ratio), len(ratio))
            boot.append(weighted_median(ratio[sample], weights[sample]))
        wm_low, wm_high = np.quantile(boot, [0.025, 0.975])
        wm_beta = weighted_median(ratio, weights)
    else:
        wm_beta = np.nan
        wm_low = np.nan
        wm_high = np.nan

    egger_intercept = np.nan
    egger_intercept_p = np.nan
    egger_slope = np.nan
    egger_slope_p = np.nan
    if len(ratio) >= 3 and np.std(x) > 0:
        design = sm.add_constant(x)
        egger = sm.WLS(y, design, weights=1.0 / np.square(se_y)).fit()
        egger_intercept = float(egger.params[0])
        egger_intercept_p = float(egger.pvalues[0])
        egger_slope = float(egger.params[1])
        egger_slope_p = float(egger.pvalues[1])

    return {
        "n_instruments": len(ratio),
        "primary_method": (
            "Wald ratio"
            if len(ratio) == 1
            else "random-effects IVW (DL)"
        ),
        "mean_f_statistic": float(hr["f_statistic"].mean()),
        "ivw_beta": random_beta,
        "ivw_se": random_se,
        "ivw_p": random_p,
        "ivw_ci_low": random_beta - 1.96 * random_se,
        "ivw_ci_high": random_beta + 1.96 * random_se,
        "ivw_q": q,
        "ivw_q_p": q_p,
        "ivw_i2": i2,
        "tau2_dl": tau2,
        "fixed_ivw_beta": fixed_beta,
        "fixed_ivw_se": fixed_se,
        "fixed_ivw_p": fixed_p,
        "fixed_ivw_ci_low": fixed_beta - 1.96 * fixed_se,
        "fixed_ivw_ci_high": fixed_beta + 1.96 * fixed_se,
        "multiplicative_re_beta": fixed_beta,
        "multiplicative_re_se": multiplicative_se,
        "multiplicative_re_p": multiplicative_p,
        "multiplicative_re_ci_low": (
            fixed_beta - 1.96 * multiplicative_se
            if np.isfinite(multiplicative_se)
            else np.nan
        ),
        "multiplicative_re_ci_high": (
            fixed_beta + 1.96 * multiplicative_se
            if np.isfinite(multiplicative_se)
            else np.nan
        ),
        "weighted_median_beta": wm_beta,
        "weighted_median_ci_low": float(wm_low),
        "weighted_median_ci_high": float(wm_high),
        "mr_egger_intercept": egger_intercept,
        "mr_egger_intercept_p": egger_intercept_p,
        "mr_egger_slope": egger_slope,
        "mr_egger_slope_p": egger_slope_p,
    }


def main() -> None:
    exposure_path = OUT / "D9_MR_exposure_instruments.csv"
    if exposure_path.exists():
        all_ivs = pd.read_csv(exposure_path)
    else:
        with ThreadPoolExecutor(max_workers=5) as pool:
            futures = {
                gene: pool.submit(read_exposure_ivs, gene, path)
                for gene, path in EXPOSURES.items()
            }
            exposure_ivs = {gene: future.result() for gene, future in futures.items()}
        all_ivs = pd.concat(exposure_ivs.values(), ignore_index=True)
        all_ivs.to_csv(exposure_path, index=False, encoding="utf-8-sig")
    exposure_ivs = {
        gene: frame.copy()
        for gene, frame in all_ivs.groupby("exposure", sort=False)
    }
    needed_snps = set(all_ivs["SNP"].astype(str))

    with ThreadPoolExecutor(max_workers=3) as pool:
        futures = {
            name: pool.submit(read_outcome, path, needed_snps)
            for name, path in OUTCOMES.items()
        }
        outcome_data = {name: future.result() for name, future in futures.items()}

    result_rows = []
    harmonized_rows = []
    for gene, exposure in exposure_ivs.items():
        for outcome_name, outcome in outcome_data.items():
            harmonized = harmonize(exposure, outcome)
            if harmonized.empty:
                continue
            harmonized["outcome"] = outcome_name
            harmonized["exposure"] = gene
            harmonized_rows.append(harmonized)
            methods = mr_methods(harmonized)
            result_rows.append(
                {
                    "exposure": gene,
                    "outcome": outcome_name,
                    "pqtl_source": "Sun et al. 2018 OpenGWAS prot-a",
                    "ukbppp_2023": 0,
                    **methods,
                }
            )
    results = pd.DataFrame(result_rows).sort_values(
        ["outcome", "exposure"]
    )
    results["bh_q"] = stats.false_discovery_control(
        results["ivw_p"].to_numpy(float),
        method="bh",
    )
    results.to_csv(OUT / "D9_exploratory_MR_results.csv", index=False, encoding="utf-8-sig")
    harmonized_output = (
        pd.concat(harmonized_rows, ignore_index=True)
        if harmonized_rows
        else pd.DataFrame()
    )
    harmonized_output.to_csv(
        OUT / "D9_MR_harmonized_variants.csv",
        index=False,
        encoding="utf-8-sig",
    )
    summary = {
        "method": [
            "Genome-wide significant pQTL instruments: P < 5e-8.",
            "Physical distance pruning: 1 Mb.",
            (
                "Primary MR method: Wald ratio for one instrument and "
                "DerSimonian-Laird additive random-effects IVW for two or more "
                "instruments."
            ),
            (
                "Fixed-effect IVW and multiplicative random-effects IVW are "
                "reported as sensitivity analyses. Weighted median and MR-Egger "
                "were not used to define significance because instrument counts "
                "were too small for reliable pleiotropy-robust inference."
            ),
            "Palindromic A/T and C/G variants were excluded.",
            "The exposure source is the OpenGWAS Sun et al. 2018 pQTL subset, not the inaccessible UKB-PPP 2023 release.",
            "Benjamini-Hochberg q values use all 15 exposure-outcome estimates.",
        ],
        "outcome_sources": {
            "CKD": {
                "citation": "Wuttke et al. 2019, Nature Genetics",
                "doi": "10.1038/s41588-019-0407-x",
                "sample_size": (
                    "Public trans-ancestry CKD meta-analysis: n = 625,219 "
                    "(64,164 cases); European subset: n = 480,698 "
                    "(41,395 cases)"
                ),
            },
            "eGFR": {
                "citation": "Wuttke et al. 2019, Nature Genetics",
                "doi": "10.1038/s41588-019-0407-x",
                "sample_size": (
                    "Public trans-ancestry eGFR meta-analysis: n = 765,348; "
                    "European discovery subset: n = 567,460"
                ),
            },
            "eGFR_diabetes": {
                "citation": "Winkler et al. 2022, Communications Biology",
                "doi": "10.1038/s42003-022-03448-z",
                "sample_size": "eGFR among 178,691 individuals with diabetes",
            },
        },
        "instruments_by_exposure": {
            gene: len(frame) for gene, frame in exposure_ivs.items()
        },
        "results": results.to_dict(orient="records"),
        "interpretation_boundary": (
            "These analyses are exploratory. Physical-distance pruning without an "
            "LD reference panel is approximate, the pQTL source is not UKB-PPP 2023, "
            "and the European pQTL discovery population is not ancestry-matched to "
            "the multi-ancestry outcome meta-analyses."
        ),
    }
    (OUT / "D9_exploratory_MR_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
