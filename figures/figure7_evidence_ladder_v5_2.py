from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch

FIGURE_SKILL = Path(r"C:\Users\yunar\.codex\skills\nature-figure")
import sys

sys.path.insert(0, str(FIGURE_SKILL / "scripts"))
from audit_panel_alignment import require_matplotlib_panel_alignment

from figure_utils import (
    PALETTE,
    add_panel_label,
    apply_style,
)


ROOT = Path(r"C:\Users\yunar\Desktop\1206\work\dkd_study_run")
V2 = ROOT / "results" / "algorithm_upgrade_v2"
OUTPUT = Path(__file__).resolve().parent / "Figure7_evidence_ladder_v5_3"
SOURCE = Path(__file__).resolve().parent / "Figure7_v5_3_source_data"
apply_style()
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams.update({"svg.fonttype": "none", "pdf.fonttype": 42})

instruments = pd.read_csv(V2 / "D9_MR_instrument_level.csv")
mr_audit = pd.read_csv(V2 / "D9_MR_robustness_audit.csv")
communication = pd.read_csv(
    V2 / "virtual_perturbation_communication_scores.csv"
)
coupling = pd.read_csv(V2 / "virtual_perturbation_module_coupling.csv")
pair_modules = pd.read_csv(
    V2 / "virtual_perturbation_pair_specific_module_scores.csv"
)
communication_tests = pd.read_csv(
    V2 / "virtual_perturbation_communication_group_tests.csv"
)

fig, axes = plt.subplots(
    2,
    2,
    figsize=(183 / 25.4, 136 / 25.4),
    gridspec_kw={"width_ratios": [1.08, 1], "height_ratios": [0.92, 1]},
)
ax_ladder, ax_mr, ax_comm, ax_couple = axes.ravel()

# a. Evidence ladder: distinct layers and the strongest statement each layer supports.
ladder_rows = [
    ("Genetic", "KDR → eGFR", "Fragile", "#F1D7D5"),
    ("Genetic", "SEMA6A → diabetic eGFR", "ABO-dependent", "#F5EDD8"),
    ("Bulk", "VEGFA–KDR lower in DKD", "Heterogeneous", "#DCE8F3"),
    ("Single-cell /\nnucleus", "Podocyte → endothelial", "Imprecise", "#F5EDD8"),
    ("Perturbation", "Expression-restoration proxy", "Unresolved", "#F5EDD8"),
    ("Docking", "KDR ATP-site occupancy", "Structural only", "#F1D7D5"),
    ("Experimental\nvalidation", "KDR axis and compounds", "Protocol only", "#EEEEEE"),
]
y_positions = np.arange(len(ladder_rows))[::-1]
for y, (layer, finding, status, color) in zip(y_positions, ladder_rows):
    ax_ladder.add_patch(
        FancyBboxPatch(
            (0.01, y - 0.32),
            0.98,
            0.64,
            boxstyle="round,pad=0.01,rounding_size=0.025",
            facecolor=color,
            edgecolor="#FFFFFF",
            linewidth=0.8,
        )
    )
    ax_ladder.text(0.035, y, layer, fontsize=6.1, fontweight="bold", va="center")
    ax_ladder.text(0.23, y, finding, fontsize=5.7, va="center")
    ax_ladder.text(
        0.73,
        y,
        status,
        fontsize=5.8,
        color=PALETTE["neutral_dark"],
        va="center",
    )
ax_ladder.set_xlim(0, 1)
ax_ladder.set_ylim(-0.7, len(ladder_rows) - 0.3)
ax_ladder.axis("off")
ax_ladder.set_title("Evidence ladder and claim ceiling", loc="left", fontweight="bold", pad=11)
add_panel_label(ax_ladder, "a")

# b. Instrument-level MR shows why KDR is fragile and SEMA6A is direction-stable.
mr_rows = [
    (
        "KDR–eGFR\ncis rs34231037",
        instruments[
            (instruments["exposure"] == "KDR")
            & (instruments["outcome"] == "eGFR")
            & (instruments["SNP"] == "rs34231037")
        ].iloc[0],
    ),
    (
        "KDR–eGFR\ntrans rs635634",
        instruments[
            (instruments["exposure"] == "KDR")
            & (instruments["outcome"] == "eGFR")
            & (instruments["SNP"] == "rs635634")
        ].iloc[0],
    ),
    (
        "SEMA6A–diabetic eGFR\ncis rs3733724",
        instruments[
            (instruments["exposure"] == "SEMA6A")
            & (instruments["outcome"] == "eGFR_diabetes")
            & (instruments["SNP"] == "rs3733724")
        ].iloc[0],
    ),
    (
        "SEMA6A–diabetic eGFR\ntrans rs8176743",
        instruments[
            (instruments["exposure"] == "SEMA6A")
            & (instruments["outcome"] == "eGFR_diabetes")
            & (instruments["SNP"] == "rs8176743")
        ].iloc[0],
    ),
]
labels = [label for label, _ in mr_rows]
estimates = np.asarray([row["wald_ratio"] for _, row in mr_rows], dtype=float)
errors = np.asarray([1.96 * row["wald_ratio_se"] for _, row in mr_rows], dtype=float)
y = np.arange(len(mr_rows))[::-1]
colors = [
    PALETTE["green"] if "KDR–eGFR" in label else PALETTE["violet"]
    for label in labels
]
for estimate, error, yi, color in zip(estimates, errors, y, colors):
    ax_mr.errorbar(
        estimate,
        yi,
        xerr=error,
        fmt="o",
        ms=4.5,
        lw=1.1,
        capsize=2.5,
        color=color,
    )
ax_mr.axvline(0, color=PALETTE["neutral"], ls="--", lw=0.8)
ax_mr.set_yticks(y)
ax_mr.set_yticklabels(labels)
ax_mr.set_xlabel("Wald ratio (log(eGFR) per genetically predicted protein SD)")
ax_mr.grid(axis="x", color="#E7E7E7", lw=0.5)
ax_mr.set_title(
    "MR direction is instrument-dependent",
    loc="left",
    fontweight="bold",
    pad=11,
)
add_panel_label(ax_mr, "b")

# c. Communication proxy with donor points and exact donor-label permutation.
vegfa_kdr = communication[communication["pair"] == "VEGFA>KDR"].copy()
vegfa_kdr_test = communication_tests[
    communication_tests["pair"] == "VEGFA>KDR"
].iloc[0]
group_order = ["Control", "Disease"]
for x_position, group in enumerate(group_order):
    values = vegfa_kdr.loc[
        vegfa_kdr["group"] == group,
        "communication_score",
    ].to_numpy(float)
    jitter = np.linspace(-0.045, 0.045, len(values))
    ax_comm.scatter(
        x_position + jitter,
        values,
        s=24,
        color=PALETTE["blue"] if group == "Control" else PALETTE["red"],
        edgecolor="white",
        linewidth=0.5,
        zorder=3,
    )
    ax_comm.hlines(
        np.mean(values),
        x_position - 0.22,
        x_position + 0.22,
        color=PALETTE["neutral_dark"],
        lw=1.2,
        zorder=2,
    )
ax_comm.set_xticks([0, 1])
ax_comm.set_xticklabels(["Control\n(n = 3)", "Disease\n(n = 3)"])
ax_comm.set_ylabel("VEGFA–KDR communication score")
ax_comm.set_ylim(0, 2.7)
ax_comm.set_xlim(-0.45, 1.45)
ax_comm.set_title(
    "Donor-level communication score is unresolved",
    loc="left",
    fontweight="bold",
    pad=11,
)
ax_comm.text(
    0.97,
    0.98,
    f"Exact permutation P = {vegfa_kdr_test['exact_permutation_p']:.3f}",
    transform=ax_comm.transAxes,
    ha="right",
    va="top",
    fontsize=6.1,
)
add_panel_label(ax_comm, "c")

# d. Module coupling at donor level.
endothelial_module = pair_modules[
    (pair_modules["pair"] == "VEGFA>KDR")
    & (pair_modules["receiver_module"] == "Endothelial_identity")
    & (pair_modules["cell_type"] == "Endothelial")
][["sample", "module_score"]]
merged = vegfa_kdr.merge(endothelial_module, on="sample", how="inner")
vegfa_kdr_coupling = coupling[coupling["pair"] == "VEGFA>KDR"].iloc[0]
for group, color in [("Control", PALETTE["blue"]), ("Disease", PALETTE["red"])]:
    subset = merged[merged["group"] == group]
    ax_couple.scatter(
        subset["communication_score"],
        subset["module_score"],
        s=28,
        color=color,
        edgecolor="white",
        linewidth=0.5,
        label=group,
        zorder=3,
    )
slope, intercept = np.polyfit(
    merged["communication_score"].to_numpy(float),
    merged["module_score"].to_numpy(float),
    1,
)
x_line = np.linspace(
    merged["communication_score"].min(),
    merged["communication_score"].max(),
    100,
)
ax_couple.plot(
    x_line,
    intercept + slope * x_line,
    color=PALETTE["neutral_dark"],
    lw=1.0,
    ls="--",
)
ax_couple.set_xlabel("Communication score")
ax_couple.set_ylabel("Endothelial identity module\n(leave-target-out)")
ax_couple.legend(loc="upper left", fontsize=5.8, handlelength=1.0)
ax_couple.set_title(
    "Donor-level coupling is not resolved",
    loc="left",
    fontweight="bold",
    pad=11,
)
ax_couple.text(
    0.97,
    0.04,
    (
        f"Pearson r = {vegfa_kdr_coupling['pearson_r']:.2f}; "
        f"P = {vegfa_kdr_coupling['pearson_permutation_p']:.3f}\n"
        f"Spearman ρ = {vegfa_kdr_coupling['spearman_rho']:.2f}; "
        f"P = {vegfa_kdr_coupling['spearman_permutation_p']:.3f}"
    ),
    transform=ax_couple.transAxes,
    ha="right",
    va="bottom",
    fontsize=5.8,
)
add_panel_label(ax_couple, "d")

SOURCE.mkdir(parents=True, exist_ok=True)
pd.DataFrame(
    [
        {"layer": layer, "finding": finding, "status": status}
        for layer, finding, status, _ in ladder_rows
    ]
).to_csv(SOURCE / "evidence_ladder.csv", index=False, encoding="utf-8-sig")
pd.DataFrame(
    {
        "instrument": labels,
        "wald_ratio": estimates,
        "ci_half_width": errors,
    }
).to_csv(SOURCE / "mr_instrument_level.csv", index=False, encoding="utf-8-sig")
vegfa_kdr.to_csv(SOURCE / "communication_scores.csv", index=False, encoding="utf-8-sig")
merged.to_csv(SOURCE / "module_coupling.csv", index=False, encoding="utf-8-sig")

fig.tight_layout(pad=1.2)
require_matplotlib_panel_alignment(
    fig,
    axes=[ax_ladder, ax_mr, ax_comm, ax_couple],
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
fig.savefig(OUTPUT.with_suffix(".svg"), bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".pdf"), bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".tiff"), dpi=600, bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".png"), dpi=300, bbox_inches="tight")
plt.close(fig)
