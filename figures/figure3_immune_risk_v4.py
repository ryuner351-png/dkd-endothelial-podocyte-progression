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
OUTPUT = Path(__file__).resolve().parent / "Figure3_immune_progression_risk"
apply_style()
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42
# svg.fonttype='none'
# pdf.fonttype=42

summary = json.loads(
    (RESULTS / "bulk_immune_risk_summary.json").read_text(encoding="utf-8")
)
performance = pd.read_csv(RESULTS / "bulk_progression_risk_performance.csv")
features = pd.read_csv(RESULTS / "bulk_progression_risk_features.csv")
immune_meta = pd.read_csv(
    RESULTS / "bulk_immune_disease_random_effects.csv"
).set_index("fraction")

fig, axes = plt.subplots(
    2,
    2,
    figsize=(158 / 25.4, 108 / 25.4),
    gridspec_kw={"height_ratios": [1.05, 1], "width_ratios": [1.1, 1]},
)
ax_a, ax_b, ax_c, ax_d = axes.ravel()

# a. External discrimination of vascular, immune and combined models.
model_order = [
    ("vascular", "Vascular", PALETTE["blue"]),
    ("immune_deconvolution", "Immune", PALETTE["green"]),
    ("combined_deconvolution", "Combined", PALETTE["violet"]),
]
cohorts = ["GSE30528", "GSE30529", "GSE96804"]
x = np.arange(len(cohorts))
for model_index, (model_name, label, color) in enumerate(model_order):
    rows = (
        performance[performance["model"] == model_name]
        .set_index("dataset")
        .reindex(cohorts)
    )
    offset = (model_index - 1) * 0.16
    xpos = x + offset
    ax_a.errorbar(
        xpos,
        rows["auc"],
        yerr=np.vstack(
            [
                rows["auc"] - rows["ci_low"],
                rows["ci_high"] - rows["auc"],
            ]
        ),
        fmt="o",
        ms=4.2,
        lw=1.2,
        capsize=2,
        color=color,
        label=label,
    )
ax_a.axhline(0.5, color=PALETTE["neutral_light"], ls="--", lw=0.8)
ax_a.set_xticks(x)
ax_a.set_xticklabels(
    [
        "GSE30528\n(glomerular)",
        "GSE30529\n(tubular)",
        "GSE96804\n(glomerular)",
    ]
)
ax_a.set_ylim(0.30, 1.02)
ax_a.set_ylabel("External AUC (95% bootstrap CI)")
for label_index, (_, label, color) in enumerate(model_order):
    legend_x = 0.03 + label_index * 0.31
    ax_a.scatter(
        legend_x,
        1.055,
        transform=ax_a.transAxes,
        s=14,
        color=color,
        clip_on=False,
    )
    ax_a.text(
        legend_x + 0.035,
        1.055,
        label,
        transform=ax_a.transAxes,
        va="center",
        fontsize=5.8,
        color=PALETTE["neutral_dark"],
        clip_on=False,
    )
ax_a.set_title("Model transport across independent cohorts", loc="left", fontweight="bold", pad=13)
add_panel_label(ax_a, "a")

# b. Cross-cohort immune effects and marker-score sensitivity.
immune_rows = [
    ("fraction_B_Plasma", "B/plasma\n(deconvolution)", PALETTE["green"]),
    ("marker_B_Plasma", "B/plasma\n(marker score)", "#AADCA9"),
    ("fraction_Myeloid", "Myeloid\n(deconvolution)", PALETTE["red"]),
    ("marker_Myeloid", "Myeloid\n(marker score)", PALETTE["red_light"]),
    ("fraction_T_NK", "T/NK\n(deconvolution)", PALETTE["neutral"]),
    ("marker_T_NK", "T/NK\n(marker score)", PALETTE["neutral_light"]),
]
y = np.arange(len(immune_rows))[::-1]
for yi, (key, label, color) in zip(y, immune_rows):
    row = immune_meta.loc[key]
    ax_b.plot(
        [row["ci_low"], row["ci_high"]],
        [yi, yi],
        lw=1.5,
        color=color,
        solid_capstyle="round",
    )
    ax_b.plot(row["pooled_effect"], yi, "o", ms=4, color=color)
    ax_b.text(
        row["ci_high"] + 0.08,
        yi,
        f"I²={row['i2']:.2f}",
        va="center",
        fontsize=5.5,
        color=PALETTE["neutral_dark"],
    )
ax_b.axvline(0, color=PALETTE["neutral"], ls="--", lw=0.8)
ax_b.set_xlim(-0.6, 2.72)
ax_b.set_yticks(y)
ax_b.set_yticklabels([row[1] for row in immune_rows])
ax_b.set_xlabel("Hedges g (DKD − control)")
ax_b.set_title("Immune signals across four cohorts", loc="left", fontweight="bold", pad=13)
add_panel_label(ax_b, "b")

# c. Distribution of the combined progression-associated linear predictor.
# A probability is not plotted because external-platform coefficients produced
# numerical saturation at 1.0. The linear predictor preserves ranking while
# avoiding the misleading appearance of complete separation.
cohort_order = ["GSE142025", "GSE30528", "GSE30529", "GSE96804"]
risk_features = summary["risk_features"]
risk_coefficients = summary["risk_coefficients"]
training = features[features["dataset"] == "GSE142025"].copy()
training_means = training[risk_features].mean()
training_sds = training[risk_features].std(ddof=0).replace(0, 1.0)
features["linear_predictor"] = sum(
    risk_coefficients[feature]
    * ((features[feature] - training_means[feature]) / training_sds[feature])
    for feature in risk_features
)
features["linear_predictor_display"] = (
    features.groupby("dataset")["linear_predictor"]
    .transform(lambda values: (values - values.mean()) / values.std(ddof=0))
)
group_colors = {"Control": PALETTE["blue"], "Disease": PALETTE["red"]}
for index, dataset in enumerate(cohort_order):
    frame = features[features["dataset"] == dataset]
    for group in ["Control", "Disease"]:
        if group == "Control":
            selected = frame["group"] == "Control"
        elif dataset == "GSE142025":
            selected = frame["group"] != "Control"
        else:
            selected = frame["group"] == "Disease"
        values = frame.loc[selected, "linear_predictor_display"].to_numpy(float)
        center = index + (-0.14 if group == "Control" else 0.14)
        jitter = np.linspace(-0.045, 0.045, len(values))
        ax_c.scatter(
            np.full(len(values), center) + jitter,
            values,
            s=9,
            color=group_colors[group],
            alpha=0.75,
            edgecolor="white",
            linewidth=0.25,
            zorder=3,
        )
        ax_c.plot(
            [center - 0.09, center + 0.09],
            [np.median(values), np.median(values)],
            color=group_colors[group],
            lw=1.5,
        )
combined = (
    performance[performance["model"] == "combined_deconvolution"]
    .set_index("dataset")
    .reindex(cohort_order)
)
for index, dataset in enumerate(cohort_order):
    ax_c.text(
        index,
        1.02,
        f"AUC {combined.loc[dataset, 'auc']:.2f}",
        transform=ax_c.get_xaxis_transform(),
        ha="center",
        va="bottom",
        fontsize=5.8,
        color=PALETTE["neutral_dark"],
    )
ax_c.set_xticks(np.arange(len(cohort_order)))
ax_c.set_xticklabels(["GSE142025\n(training)", "GSE30528", "GSE30529", "GSE96804"])
ax_c.minorticks_off()
ax_c.tick_params(axis="x", which="both", length=0, pad=12)
ax_c.set_ylabel("Within-cohort standardized\nlinear predictor")
ax_c.set_title("Transport of the linear predictor", loc="left", fontweight="bold", pad=13)
add_panel_label(ax_c, "c")

# d. Bootstrap stability of combined-model coefficients.
coef = summary["risk_coefficient_bootstrap"]
feature_order = [
    ("VEGFA_KDR", "VEGFA–KDR"),
    ("EDN1_EDNRA", "EDN1–EDNRA"),
    ("fraction_Myeloid", "Myeloid"),
    ("fraction_B_Plasma", "B/plasma"),
    ("fraction_T_NK", "T/NK"),
]
y = np.arange(len(feature_order))[::-1]
for yi, (key, label) in zip(y, feature_order):
    row = coef[key]
    crosses = row["bootstrap_ci_low"] <= 0 <= row["bootstrap_ci_high"]
    color = PALETTE["neutral"] if crosses else PALETTE["blue"]
    ax_d.plot(
        [row["bootstrap_ci_low"], row["bootstrap_ci_high"]],
        [yi, yi],
        color=color,
        lw=1.5,
        solid_capstyle="round",
    )
    ax_d.plot(row["bootstrap_median"], yi, "o", color=color, ms=4)
    ax_d.text(
        row["bootstrap_ci_high"] + 0.06,
        yi,
        f"{row['same_sign_fraction'] * 100:.0f}%",
        va="center",
        fontsize=5.6,
        color=PALETTE["neutral_dark"],
    )
ax_d.axvline(0, color=PALETTE["neutral"], ls="--", lw=0.8)
ax_d.set_xlim(-1.75, 0.98)
ax_d.set_yticks(y)
ax_d.set_yticklabels([row[1] for row in feature_order])
ax_d.set_xlabel("Bootstrap coefficient (95% interval)")
ax_d.set_title("Composite-score feature stability", loc="left", fontweight="bold", pad=13)
add_panel_label(ax_d, "d")

fig.tight_layout(pad=1.2)
require_matplotlib_panel_alignment(
    fig,
    axes=[ax_a, ax_b, ax_c, ax_d],
    panel_ids=["a", "b", "c", "d"],
    row_groups=[["a", "b"], ["c", "d"]],
    column_groups=[["a", "c"], ["b", "d"]],
    require_panel_labels=True,
    json_out=str(OUTPUT) + ".alignment.json",
    overlay_svg=str(OUTPUT) + ".alignment.svg",
    tolerance_pt=1.5,
    gutter_tolerance_pt=1.5,
    strict=True,
)
OUTPUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUTPUT.with_suffix(".svg"), bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".pdf"), bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".tiff"), dpi=600, bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".png"), dpi=300, bbox_inches="tight")
plt.close(fig)
