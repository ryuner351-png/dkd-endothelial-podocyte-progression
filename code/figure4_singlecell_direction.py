from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from pathlib import Path

from figure_utils import PALETTE, add_panel_label, apply_style, forest_plot
from audit_panel_alignment import require_matplotlib_panel_alignment


ROOT = Path(r"C:\Users\yunar\Desktop\1206\work\dkd_study_run")
RESULTS = ROOT / "results"
OUTPUT = Path(__file__).resolve().parent / "Figure5_singlecell_direction_v4"
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42
# svg.fonttype='none'
# pdf.fonttype=42
apply_style()

composition = pd.read_csv(
    RESULTS
    / "algorithm_upgrade_v2"
    / "GSE131882_HarmonyLeiden_marker_only_cell_composition.csv"
).rename(columns={"cell_type_marker_only": "cell_type"})
direction = pd.read_csv(
    RESULTS
    / "algorithm_upgrade_v2"
    / "GSE131882_Harmony_Leiden_marker_only_direction_indices.csv"
)
sensitivity = pd.read_csv(
    RESULTS / "algorithm_upgrade_v2" / "GSE131882_direction_sensitivity.csv"
)
group_summary = (
    sensitivity[sensitivity["variant"] == "Harmony_Leiden_marker_only"]
    .rename(
        columns={
            "metric": "direction_metric",
            "difference": "difference_dkd_minus_control",
            "ci_low": "bootstrap_ci_low",
            "ci_high": "bootstrap_ci_high",
        }
    )
)
validation_209 = pd.read_csv(RESULTS / "GSE209781_direction_indices.csv")
validation_195 = pd.read_csv(RESULTS / "GSE195460_direction_indices.csv")

sample_order = [
    "control.s1",
    "control.s2",
    "control.s3",
    "diabetes.s1",
    "diabetes.s2",
    "diabetes.s3",
]
cell_types = [
    "ProximalTubule",
    "LoopOfHenle",
    "DistalTubule",
    "CollectingDuct",
    "Fibroblast",
    "Immune",
    "Endothelial",
    "Mesangial",
    "Podocyte",
]
cell_type_labels = [
    "Proximal tubule",
    "Loop of Henle",
    "Distal tubule",
    "Collecting duct",
    "Fibroblast",
    "Immune",
    "Endothelial",
    "Mesangial",
    "Podocyte",
]
cell_colors = [
    "#D9E4F0",
    "#C9DEDC",
    "#E8D2E6",
    "#F0E0C8",
    "#D8C7E8",
    "#D6D6D6",
    "#42949E",
    "#9A4D8E",
    "#B64342",
]
proportion = (
    composition.pivot(index="sample", columns="cell_type", values="proportion")
    .reindex(index=sample_order, columns=cell_types)
    .fillna(0)
)
display_units = np.floor(proportion.to_numpy(float) * 1000).astype(int)
for row_index in range(display_units.shape[0]):
    remainder = proportion.iloc[row_index, :].to_numpy(float) * 1000 - display_units[row_index, :]
    difference = 1000 - int(display_units[row_index, :].sum())
    if difference > 0:
        order = np.argsort(-remainder)
        display_units[row_index, order[:difference]] += 1
    elif difference < 0:
        order = np.argsort(remainder)
        display_units[row_index, order[: abs(difference)]] -= 1
displayed_proportion = pd.DataFrame(
    display_units / 1000,
    index=proportion.index,
    columns=proportion.columns,
)

pair_order = [
    "VEGFA_KDR_direction_index",
    "VEGFA_FLT1_direction_index",
    "FGF1_FGFR3_direction_index",
    "EDN1_EDNRA_direction_index",
    "SEMA6A_PLXNA2_direction_index",
]
pair_labels = [
    "VEGFA–KDR",
    "VEGFA–FLT1",
    "FGF1–FGFR3",
    "EDN1–EDNRA",
    "SEMA6A–PLXNA2",
]

fig, axes = plt.subplots(
    2,
    2,
    figsize=(158 / 25.4, 120 / 25.4),
)
ax_a, ax_b, ax_c, ax_d = axes.ravel()

for row_index, cell_type in enumerate(cell_types):
    for col_index, sample in enumerate(sample_order):
        ax_a.add_patch(
            Rectangle(
                (col_index - 0.5, row_index - 0.5),
                1,
                1,
                facecolor=plt.get_cmap("YlGnBu")(
                    matplotlib.colors.Normalize(0, 0.6)(
                        displayed_proportion.loc[sample, cell_type]
                    )
                ),
                edgecolor="none",
            )
        )
        ax_a.text(
            col_index,
            row_index,
            f"{displayed_proportion.loc[sample, cell_type] * 100:.1f}",
            ha="center",
            va="center",
            fontsize=5.4,
            color="white"
            if displayed_proportion.loc[sample, cell_type] > 0.30
            else PALETTE["neutral_dark"],
        )
ax_a.set_xlim(-0.5, len(sample_order) - 0.5)
ax_a.set_ylim(len(cell_types) - 0.5, -0.5)
ax_a.set_xticks(range(len(sample_order)))
ax_a.set_xticklabels(["C1", "C2", "C3", "D1", "D2", "D3"])
ax_a.set_yticks(range(len(cell_types)))
ax_a.set_yticklabels(cell_type_labels)
ax_a.tick_params(length=0)
for spine in ax_a.spines.values():
    spine.set_visible(False)
ax_a.set_title("GSE131882 cell-type composition (%)", loc="left", fontweight="bold", pad=10)
add_panel_label(ax_a, "a")

x_positions = np.asarray([-0.15, 0.0, 0.15, 0.85, 1.0, 1.15])
for index, sample in enumerate(sample_order):
    row = direction[direction["sample"] == sample].iloc[0]
    color = PALETTE["blue"] if row["group"] == "Control" else PALETTE["red"]
    ax_b.plot(
        x_positions[index],
        row["VEGFA_KDR_direction_index"],
        "o",
        color=color,
        ms=4,
        zorder=3,
    )
    ax_b.plot(
        x_positions[index],
        row["VEGFA_FLT1_direction_index"],
        "s",
        color=color,
        ms=3.5,
        zorder=3,
    )
ax_b.set_xticks([0, 1])
ax_b.set_xticklabels(["Control", "DKD"])
ax_b.set_ylim(0.955, 1.003)
ax_b.set_ylabel("Direction index")
ax_b.set_title("Donor-level VEGFA direction", loc="left", fontweight="bold", pad=10)
ax_b.legend(
    handles=[
        Line2D([0], [0], marker="o", ls="", color=PALETTE["blue"], label="Control, KDR"),
        Line2D([0], [0], marker="o", ls="", color=PALETTE["red"], label="DKD, KDR"),
        Line2D([0], [0], marker="s", ls="", color=PALETTE["blue"], label="Control, FLT1"),
        Line2D([0], [0], marker="s", ls="", color=PALETTE["red"], label="DKD, FLT1"),
    ],
    loc="lower left",
    bbox_to_anchor=(0.0, 0.0),
    ncol=2,
    fontsize=4.4,
    frameon=False,
    handletextpad=0.3,
    columnspacing=0.8,
    borderaxespad=0,
)
add_panel_label(ax_b, "b")

rows = group_summary.set_index("direction_metric").loc[pair_order]
estimates = rows["difference_dkd_minus_control"].to_numpy(float)
ci_low = rows["bootstrap_ci_low"].to_numpy(float)
ci_high = rows["bootstrap_ci_high"].to_numpy(float)
forest_plot(ax_c, pair_labels, estimates, ci_low, ci_high, "DKD − control direction index")
ax_c.set_title("GSE131882 group differences", loc="left", fontweight="bold", pad=10)
add_panel_label(ax_c, "c")

cohort_points = [
    ("GSE209781", "Control", validation_209.loc[
        (validation_209["group"] == "Control")
        & validation_209["VEGFA_KDR_direction_index"].notna(),
        "VEGFA_KDR_direction_index",
    ].to_numpy(float), PALETTE["blue"]),
    ("GSE209781", "DKD", validation_209.loc[
        (validation_209["group"] == "DKD")
        & validation_209["VEGFA_KDR_direction_index"].notna(),
        "VEGFA_KDR_direction_index",
    ].to_numpy(float), PALETTE["red"]),
    ("GSE195460", "Control", validation_195.loc[validation_195["group"] == "Control", "VEGFA>KDR_direction_index"].to_numpy(float), PALETTE["blue"]),
    ("GSE195460", "DKD", validation_195.loc[validation_195["group"] == "DKD", "VEGFA>KDR_direction_index"].to_numpy(float), PALETTE["red"]),
]
centers = [0, 1, 2.3, 3.3]
for center, (_, _, values, color) in zip(centers, cohort_points):
    offsets = np.linspace(-0.08, 0.08, len(values)) if len(values) > 1 else np.asarray([0.0])
    ax_d.scatter(
        np.full(len(values), center) + offsets,
        values,
        s=22,
        color=color,
        edgecolor="white",
        linewidth=0.6,
        zorder=3,
    )
    ax_d.plot([center - 0.14, center + 0.14], [np.median(values)] * 2, color=color, lw=1.4)
ax_d.set_xticks(centers)
ax_d.set_xticklabels(["Control", "DKD", "Control", "DKD"])
ax_d.text(0.5, -0.20, "GSE209781", transform=ax_d.transAxes, ha="center", fontsize=6)
ax_d.text(2.8 / 3.3, -0.20, "GSE195460", transform=ax_d.transAxes, ha="center", fontsize=6)
ax_d.set_ylabel("VEGFA–KDR direction index")
ax_d.set_ylim(-0.05, 1.05)
ax_d.set_title("Second-cohort direction", loc="left", fontweight="bold", pad=10)
ax_d.text(
    0.02,
    0.03,
    "GSE209781: NM03 undefined (0 podocytes)",
    transform=ax_d.transAxes,
    ha="left",
    va="bottom",
    fontsize=5.6,
    color=PALETTE["neutral_dark"],
)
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
