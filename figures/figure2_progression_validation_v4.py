from __future__ import annotations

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

from figure_utils import PALETTE, add_panel_label, apply_style, forest_plot


ROOT = Path(r"C:\Users\yunar\Desktop\1206\work\dkd_study_run")
RESULTS = ROOT / "results"
UPGRADE = RESULTS / "algorithm_upgrade_v2"
OUTPUT = Path(__file__).resolve().parent / "Figure2_progression_validation"
apply_style()
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42
# svg.fonttype='none'
# pdf.fonttype=42
RNG = np.random.default_rng(20261210)

stage = pd.read_csv(RESULTS / "GSE142025_stage_results.csv").set_index("test_id")
external = pd.read_csv(RESULTS / "external_bulk_validation.csv")
features = pd.read_csv(UPGRADE / "bulk_progression_risk_features.csv")

pairs = ["VEGFA>KDR", "VEGFA>FLT1", "FGF1>FGFR3", "EDN1>EDNRA", "SEMA6A>PLXNA2"]
labels = [
    "VEGFA–KDR",
    "VEGFA–FLT1",
    "FGF1–FGFR3",
    "EDN1–EDNRA",
    "SEMA6A–PLXNA2",
]


def hedges_g(disease: np.ndarray, control: np.ndarray) -> float:
    n1, n0 = len(disease), len(control)
    pooled = np.sqrt(
        ((n1 - 1) * disease.var(ddof=1) + (n0 - 1) * control.var(ddof=1))
        / max(n1 + n0 - 2, 1)
    )
    if pooled == 0:
        return 0.0
    correction = 1.0 - 3.0 / max(4 * (n1 + n0) - 9, 1)
    return float((disease.mean() - control.mean()) / pooled * correction)


def bootstrap_effect(
    disease: np.ndarray,
    control: np.ndarray,
) -> tuple[float, float, float]:
    # Bootstrap resampling uses only the observed empirical samples.
    observed = hedges_g(disease, control)
    values = []
    for _ in range(5000):
        d = RNG.choice(disease, len(disease), replace=True)
        c = RNG.choice(control, len(control), replace=True)
        values.append(hedges_g(d, c))
    return tuple(np.quantile(values, [0.025, 0.975]).tolist()) + (observed,)


fig, axes = plt.subplots(
    2,
    2,
    figsize=(158 / 25.4, 120 / 25.4),
    gridspec_kw={"width_ratios": [1.15, 1], "height_ratios": [1, 1]},
)
ax_stage, ax_30528, ax_96804, ax_30529 = axes.ravel()

# a. Stage-resolved progression trajectory.
stage_pairs = ["VEGFA>KDR", "EDN1>EDNRA", "SEMA6A>PLXNA2"]
stage_labels = ["VEGFA–KDR", "EDN1–EDNRA", "SEMA6A–PLXNA2"]
colors = [PALETTE["blue"], PALETTE["red"], PALETTE["neutral"]]
stage_x = np.arange(3)
for pair, label, color in zip(stage_pairs, stage_labels, colors):
    row = stage.loc[pair]
    values = np.asarray(
        [row["mean_control"], row["mean_early"], row["mean_advanced"]], float
    )
    values -= values[0]
    ax_stage.plot(stage_x, values, marker="o", ms=3.5, lw=1.4, color=color)
    ax_stage.text(
        2.08,
        values[-1] + (0.08 if pair == "SEMA6A>PLXNA2" else 0),
        label,
        color=color,
        fontsize=5.8,
        va="center",
    )
ax_stage.axhline(0, color=PALETTE["neutral_light"], lw=0.7)
ax_stage.set_xticks(stage_x)
ax_stage.set_xticklabels(["Control", "Early DKD", "Advanced DKD"])
ax_stage.set_xlim(-0.12, 3.25)
ax_stage.set_ylabel("Change from control\n(expression-score units)")
ax_stage.set_title("GSE142025 progression trajectory", loc="left", fontweight="bold", pad=11)
add_panel_label(ax_stage, "a")

# b,c. Independent glomerular cohorts.
for axis, dataset, panel, title in [
    (ax_30528, "GSE30528", "b", "GSE30528 (glomerular)"),
    (ax_96804, "GSE96804", "c", "GSE96804 (glomerular)"),
]:
    rows = external[external["dataset"] == dataset].set_index("metric")
    estimates = np.asarray([rows.loc[pair, "hedges_g"] for pair in pairs], float)
    low = np.asarray([rows.loc[pair, "bootstrap_ci_low"] for pair in pairs], float)
    high = np.asarray([rows.loc[pair, "bootstrap_ci_high"] for pair in pairs], float)
    forest_plot(axis, labels, estimates, low, high, "Hedges g (DKD − control)")
    axis.set_title(title, loc="left", fontweight="bold", pad=11)
    add_panel_label(axis, panel)
    axis.set_xlabel("Hedges g (DKD − control)")

# d. Compartment-complementary tubulointerstitial cohort.
tubular = features[features["dataset"] == "GSE30529"]
pairs_tubular = [("VEGFA_KDR", "VEGFA–KDR"), ("EDN1_EDNRA", "EDN1–EDNRA")]
estimates, lows, highs, tubular_labels = [], [], [], []
for column, label in pairs_tubular:
    disease = tubular.loc[tubular["group"] != "Control", column].to_numpy(float)
    control = tubular.loc[tubular["group"] == "Control", column].to_numpy(float)
    low, high, estimate = bootstrap_effect(disease, control)
    estimates.append(estimate)
    lows.append(low)
    highs.append(high)
    tubular_labels.append(label)
forest_plot(
    ax_30529,
    tubular_labels,
    np.asarray(estimates),
    np.asarray(lows),
    np.asarray(highs),
    "Hedges g (DKD − control)",
)
ax_30529.set_title("GSE30529 (tubulointerstitial)", loc="left", fontweight="bold", pad=11)
add_panel_label(ax_30529, "d")

fig.tight_layout(pad=1.2)
require_matplotlib_panel_alignment(
    fig,
    axes=[ax_stage, ax_30528, ax_96804, ax_30529],
    panel_ids=["a", "b", "c", "d"],
    row_groups=[["a", "b"], ["c", "d"]],
    column_groups=[["a", "c"], ["b", "d"]],
    require_panel_labels=True,
    json_out=str(OUTPUT) + ".alignment.json",
    overlay_svg=str(OUTPUT) + ".alignment.svg",
    tolerance_pt=1.5,
    gutter_tolerance_pt=1.5,
    exemptions=[
        {
            "panels": ["a"],
            "checks": ["panel-width"],
            "reason": "trajectory panel carries direct labels and intentionally uses more width",
        }
    ],
    strict=True,
)
OUTPUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUTPUT.with_suffix(".svg"), bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".pdf"), bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".tiff"), dpi=600, bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".png"), dpi=300, bbox_inches="tight")
plt.close(fig)
