from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
PAIRS = [
    "VEGFA>KDR",
    "VEGFA>FLT1",
    "FGF1>FGFR3",
    "EDN1>EDNRA",
    "SEMA6A>PLXNA2",
]


def pair_column(pair: str, suffix: str) -> str:
    return f"{pair.replace('>', '_')}_{suffix}"


bulk = pd.read_csv(RESULTS / "omnipath_adjusted_cross_screen.csv")
external = pd.read_csv(RESULTS / "external_bulk_validation.csv")
spatial_261 = pd.read_csv(RESULTS / "GSE261545_direction_support_ci.csv")
spatial_307 = pd.read_csv(RESULTS / "GSE307817_group_summary.csv")
single_131 = pd.read_csv(RESULTS / "GSE131882_direction_group_summary.csv")
single_209 = pd.read_csv(RESULTS / "GSE209781_direction_group_summary.csv")
single_195 = pd.read_csv(RESULTS / "GSE195460_direction_indices.csv")

rows = []
for pair in PAIRS:
    pair_underscore = pair.replace(">", "_")
    bulk_row = bulk.loc[bulk["pair"] == pair].iloc[0]
    spatial_row = spatial_261.loc[spatial_261["pair"] == pair].iloc[0]
    metric_307 = pair_column(pair, "direction_preference")
    spatial_307_row = spatial_307.loc[spatial_307["metric"] == metric_307]
    metric_131 = pair_column(pair, "direction_index")
    metric_209 = pair_column(pair, "direction_index")
    row_131 = single_131.loc[single_131["direction_metric"] == metric_131]
    row_209 = single_209.loc[single_209["direction_metric"] == metric_209]
    external_rows = external[external["metric"] == pair].set_index("dataset")
    col_195 = f"{pair}_direction_index"
    control_195 = single_195.loc[single_195["group"] == "Control", col_195].dropna()
    dkd_195 = single_195.loc[single_195["group"] == "DKD", col_195].dropna()

    rows.append(
        {
            "pair": pair,
            "bulk_stage_corr_adjusted": bulk_row["adjusted_stage_corr"],
            "bulk_fdr": bulk_row["fdr_adjusted"],
            "external_GSE30528_hedges_g": (
                external_rows.loc["GSE30528", "hedges_g"]
                if "GSE30528" in external_rows.index
                else np.nan
            ),
            "external_GSE30528_fdr": (
                external_rows.loc["GSE30528", "fdr"]
                if "GSE30528" in external_rows.index
                else np.nan
            ),
            "external_GSE96804_hedges_g": (
                external_rows.loc["GSE96804", "hedges_g"]
                if "GSE96804" in external_rows.index
                else np.nan
            ),
            "external_GSE96804_fdr": (
                external_rows.loc["GSE96804", "fdr"]
                if "GSE96804" in external_rows.index
                else np.nan
            ),
            "spatial_GSE261545_direction_preference": spatial_row[
                "direction_preference"
            ],
            "spatial_GSE261545_ci_low": spatial_row[
                "direction_preference_bootstrap_ci_low"
            ],
            "spatial_GSE261545_ci_high": spatial_row[
                "direction_preference_bootstrap_ci_high"
            ],
            "spatial_GSE307817_dkd_minus_ref": (
                spatial_307_row["difference_dkd_minus_reference"].iloc[0]
                if not spatial_307_row.empty
                else np.nan
            ),
            "spatial_GSE307817_fdr": (
                spatial_307_row["fdr_slice"].iloc[0]
                if not spatial_307_row.empty
                else np.nan
            ),
            "spatial_GSE307817_exact_p": (
                spatial_307_row["p_perm_slice"].iloc[0]
                if not spatial_307_row.empty
                else np.nan
            ),
            "spatial_GSE307817_n_exact_assignments": (
                spatial_307_row["n_exact_combinations"].iloc[0]
                if not spatial_307_row.empty
                else np.nan
            ),
            "singlecell_GSE131882_dkd_minus_control": (
                row_131["difference_dkd_minus_control"].iloc[0]
                if not row_131.empty
                else np.nan
            ),
            "singlecell_GSE131882_ci_low": (
                row_131["bootstrap_ci_low"].iloc[0] if not row_131.empty else np.nan
            ),
            "singlecell_GSE131882_ci_high": (
                row_131["bootstrap_ci_high"].iloc[0] if not row_131.empty else np.nan
            ),
            "singlecell_GSE209781_dkd_minus_control": (
                row_209["difference_dkd_minus_control"].iloc[0]
                if not row_209.empty
                else np.nan
            ),
            "singlecell_GSE209781_ci_low": (
                row_209["bootstrap_ci_low"].iloc[0] if not row_209.empty else np.nan
            ),
            "singlecell_GSE209781_ci_high": (
                row_209["bootstrap_ci_high"].iloc[0] if not row_209.empty else np.nan
            ),
            "singlecell_GSE195460_control_mean": float(control_195.mean()),
            "singlecell_GSE195460_dkd_mean": float(dkd_195.mean()),
        }
    )

output = pd.DataFrame(rows)
output.to_csv(
    RESULTS / "integrated_axis_evidence.csv",
    index=False,
    encoding="utf-8-sig",
)
print(output.to_string(index=False))
