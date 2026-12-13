from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

FIGURE_SKILL = Path(r"C:\Users\yunar\.codex\skills\nature-figure")
sys.path.insert(0, str(FIGURE_SKILL / "scripts"))
from audit_panel_alignment import require_matplotlib_panel_alignment

from figure_utils import PALETTE, add_panel_label, apply_style


ROOT = Path(r"C:\Users\yunar\Desktop\1206\work\dkd_study_run")
RESULTS = ROOT / "results" / "algorithm_upgrade_v2"
READOUT = RESULTS / "progression_readout"
OUTPUT = Path(__file__).resolve().parent / "Figure3_progression_readout_v6"

apply_style()
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams.update({"svg.fonttype": "none", "pdf.fonttype": 42})

summary = json.loads(
    (READOUT / "progression_readout_summary.json").read_text(encoding="utf-8")
)
external_auc = pd.read_csv(READOUT / "progression_readout_external_auc.csv")
readout = pd.read_csv(READOUT / "progression_readout_predictions.csv")
calibration = pd.read_csv(READOUT / "progression_readout_calibration_bins.csv")
decision = pd.read_csv(READOUT / "progression_readout_decision_curve.csv")
b_association = pd.read_csv(READOUT / "progression_readout_B_plasma_association.csv")
immune_meta = pd.read_csv(
    RESULTS / "bulk_immune_disease_random_effects.csv"
).set_index("fraction")

fig, axes = plt.subplots(
    2,
    3,
    figsize=(183 / 25.4, 122 / 25.4),
    gridspec_kw={"height_ratios": [1, 1], "width_ratios": [1, 1, 1]},
)
ax_a, ax_b, ax_c, ax_d, ax_e, ax_f = axes.ravel()

# a. External discrimination from the linear predictor. Probability-scale
# transport saturated on two platforms, so ranking uses the decision score.
model_order = [
    ("vascular", "Vascular", PALETTE["blue"]),
    ("immune_deconvolution", "Immune", PALETTE["green"]),
    ("combined_deconvolution", "Combined", PALETTE["violet"]),
]
cohorts = ["GSE30528", "GSE30529", "GSE96804"]
x = np.arange(len(cohorts))
for model_index, (model_name, label, color) in enumerate(model_order):
    rows = (
        external_auc[external_auc["model"] == model_name]
        .set_index("dataset")
        .reindex(cohorts)
    )
    offset = (model_index - 1) * 0.16
    ax_a.errorbar(
        x + offset,
        rows["auc"],
        yerr=np.vstack(
            [
                rows["auc"] - rows["ci_low"],
                rows["ci_high"] - rows["auc"],
            ]
        ),
        fmt="o",
        ms=4,
        lw=1.0,
        capsize=2,
        color=color,
        label=label,
    )
ax_a.axhline(0.5, color=PALETTE["neutral_light"], ls="--", lw=0.8)
ax_a.set_xticks(x)
ax_a.set_xticklabels(
    ["GSE30528\nGlomerular", "GSE30529\nTubular", "GSE96804\nGlomerular"]
)
ax_a.set_ylim(0.30, 1.02)
ax_a.set_ylabel("External AUC (95% CI)")
ax_a.set_title("External model transport", loc="left", fontweight="bold", pad=12)
ax_a.legend(loc="lower right", fontsize=5.4, handlelength=1.0)
add_panel_label(ax_a, "a")

# b. Cross-cohort immune effects and marker-score sensitivity.
immune_rows = [
    ("fraction_B_Plasma", "B/plasma\nNNLS", PALETTE["green"]),
    ("marker_B_Plasma", "B/plasma\nmarker", "#AADCA9"),
    ("fraction_Myeloid", "Myeloid\nNNLS", PALETTE["red"]),
    ("marker_Myeloid", "Myeloid\nmarker", PALETTE["red_light"]),
    ("fraction_T_NK", "T/NK\nNNLS", PALETTE["neutral"]),
    ("marker_T_NK", "T/NK\nmarker", PALETTE["neutral_light"]),
]
y = np.arange(len(immune_rows))[::-1]
for yi, (key, label, color) in zip(y, immune_rows):
    row = immune_meta.loc[key]
    ax_b.plot(
        [row["ci_low"], row["ci_high"]],
        [yi, yi],
        lw=1.4,
        color=color,
        solid_capstyle="round",
    )
    ax_b.plot(row["pooled_effect"], yi, "o", ms=3.5, color=color)
ax_b.axvline(0, color=PALETTE["neutral"], ls="--", lw=0.8)
ax_b.set_xlim(-0.6, 2.2)
ax_b.set_yticks(y)
ax_b.set_yticklabels([row[1] for row in immune_rows], fontsize=5.7)
ax_b.set_xlabel("Hedges' g (DKD − control)")
ax_b.set_title("Immune remodeling", loc="left", fontweight="bold", pad=12)
add_panel_label(ax_b, "b")

# c. Ordinal validation of the calibrated readout in GSE142025.
stage_frame = readout[
    (readout["model"] == "five_feature")
    & (readout["dataset"] == "GSE142025")
].copy()
stage_labels = ["Control", "Early", "Advanced"]
stage_colors = [PALETTE["blue"], PALETTE["gold"], PALETTE["red"]]
for index, (stage_label, color) in enumerate(zip(stage_labels, stage_colors)):
    values = stage_frame.loc[stage_frame["group"] == stage_label, "calibrated_probability"].to_numpy(float)
    jitter = np.linspace(-0.075, 0.075, len(values))
    ax_c.scatter(
        index + jitter,
        values,
        s=11,
        color=color,
        alpha=0.78,
        edgecolor="white",
        linewidth=0.3,
        zorder=3,
    )
    median = np.median(values)
    ax_c.plot(
        [index - 0.18, index + 0.18],
        [median, median],
        color=color,
        lw=1.5,
    )
ordinal = summary["models"]["five_feature"]["ordinal_validation"]
ax_c.set_xticks(range(3))
ax_c.set_xticklabels(["Control\n(n=9)", "Early\n(n=6)", "Advanced\n(n=21)"])
ax_c.set_ylim(-0.03, 1.03)
ax_c.set_ylabel("Calibrated progression readout")
ax_c.set_title(
    (
        "Ordinal progression readout\n"
        f"ρ={ordinal['spearman_rho']:.2f}; JT P<0.001"
    ),
    loc="left",
    fontweight="bold",
    pad=12,
)
add_panel_label(ax_c, "c")

# d. Cross-validated calibration in the development cohort.
metric = summary["models"]["five_feature"]
ax_d.plot([0, 1], [0, 1], color=PALETTE["neutral_light"], ls="--", lw=0.8)
ax_d.errorbar(
    calibration["mean_predicted"],
    calibration["observed"],
    yerr=np.vstack(
        [
            calibration["observed"] - calibration["observed_ci_low"],
            calibration["observed_ci_high"] - calibration["observed"],
        ]
    ),
    fmt="o",
    ms=4,
    lw=1.1,
    capsize=2,
    color=PALETTE["blue"],
)
ax_d.text(
    0.04,
    0.96,
    (
        f"Slope {metric['calibration_slope']:.2f} "
        f"({metric['calibration_slope_ci_low']:.2f}–{metric['calibration_slope_ci_high']:.2f})\n"
        f"Intercept {metric['calibration_intercept']:.2f} "
        f"({metric['calibration_intercept_ci_low']:.2f}–{metric['calibration_intercept_ci_high']:.2f})\n"
        f"Brier {metric['brier_score']:.2f} "
        f"({metric['brier_score_ci_low']:.2f}–{metric['brier_score_ci_high']:.2f}); "
        f"ECE {metric['expected_calibration_error']:.2f} "
        f"({metric['expected_calibration_error_ci_low']:.2f}–{metric['expected_calibration_error_ci_high']:.2f})"
    ),
    transform=ax_d.transAxes,
    ha="left",
    va="top",
    fontsize=5.7,
)
ax_d.set_xlim(0, 1.02)
ax_d.set_ylim(0, 1.02)
ax_d.set_xlabel("Mean calibrated readout")
ax_d.set_ylabel("Observed DKD proportion")
ax_d.set_title("Calibration in GSE142025", loc="left", fontweight="bold", pad=12)
add_panel_label(ax_d, "d")

# e. Decision-curve analysis for the binary progression label.
dca = decision[decision["model"] == "five_feature"]
advantage = dca["model_advantage"].to_numpy(float) > 0
ax_e.fill_between(
    dca["threshold"],
    0,
    dca["model_net_benefit"],
    where=advantage,
    color=PALETTE["blue_light"],
    alpha=0.24,
    linewidth=0,
)
ax_e.plot(
    dca["threshold"],
    dca["model_net_benefit"],
    color=PALETTE["blue"],
    lw=1.6,
    label="Readout",
)
ax_e.plot(
    dca["threshold"],
    dca["treat_all_net_benefit"],
    color=PALETTE["neutral"],
    ls="--",
    lw=1.0,
    label="Treat all",
)
ax_e.axhline(0, color=PALETTE["neutral_dark"], lw=0.8, label="Treat none")
ax_e.set_xlim(0.05, 0.82)
ax_e.set_ylim(-0.05, 0.80)
ax_e.set_xticks([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7])
ax_e.set_yticks([0, 0.2, 0.4, 0.6])
ax_e.set_xlabel("Threshold probability")
ax_e.set_ylabel("Net benefit")
ax_e.set_title(
    "Exploratory decision utility",
    loc="left",
    fontweight="bold",
    pad=12,
)
add_panel_label(ax_e, "e")

# f. B/plasma association with the full and leave-B/plasma-out readouts.
cohort_labels = {
    "GSE142025": "GSE142025",
    "GSE30528": "GSE30528",
    "GSE30529": "GSE30529",
    "GSE96804": "GSE96804",
}
series = [
    ("five_feature", "Five-feature readout", PALETTE["green"]),
    ("leave_B_plasma_out", "B/plasma removed", PALETTE["gold"]),
]
cohorts = list(cohort_labels)
x = np.arange(len(cohorts))
for series_index, (model_name, label, color) in enumerate(series):
    rows = (
        b_association[b_association["model"] == model_name]
        .set_index("dataset")
        .reindex(cohorts)
    )
    offset = (series_index - 0.5) * 0.16
    ax_f.errorbar(
        x + offset,
        rows["spearman_rho"],
        yerr=np.vstack(
            [
                rows["spearman_rho"] - rows["ci_low"],
                rows["ci_high"] - rows["spearman_rho"],
            ]
        ),
        fmt="o" if series_index == 0 else "s",
        ms=3.8,
        lw=1.0,
        capsize=2,
        color=color,
        label=label,
    )
ax_f.axhline(0, color=PALETTE["neutral"], ls="--", lw=0.8)
ax_f.set_xticks(x)
ax_f.set_xticklabels(cohorts, rotation=25, ha="right", rotation_mode="anchor")
ax_f.set_ylim(-0.55, 1.0)
ax_f.set_ylabel("Spearman ρ with B/plasma")
ax_f.legend(loc="upper right", fontsize=5.2, handlelength=1.0)
ax_f.set_title(
    "Immune-context coupling",
    loc="left",
    fontweight="bold",
    pad=12,
)
add_panel_label(ax_f, "f")

fig.tight_layout(pad=1.15, w_pad=1.3, h_pad=1.4)
require_matplotlib_panel_alignment(
    fig,
    axes=[ax_a, ax_b, ax_c, ax_d, ax_e, ax_f],
    panel_ids=["a", "b", "c", "d", "e", "f"],
    row_groups=[["a", "b", "c"], ["d", "e", "f"]],
    column_groups=[["a", "d"], ["b", "e"], ["c", "f"]],
    require_panel_labels=True,
    json_out=str(OUTPUT) + ".alignment.json",
    overlay_svg=str(OUTPUT) + ".alignment.svg",
    tolerance_pt=1.5,
    gutter_tolerance_pt=1.5,
    strict=True,
)
fig.savefig(OUTPUT.with_suffix(".svg"), bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".pdf"), bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".tiff"), dpi=600, bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".png"), dpi=300, bbox_inches="tight")
plt.close(fig)
