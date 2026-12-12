from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from pathlib import Path

from figure_utils import (
    PALETTE,
    add_panel_label,
    apply_style,
    forest_plot,
)
from audit_panel_alignment import require_matplotlib_panel_alignment


ROOT = Path(r"C:\Users\yunar\Desktop\1206\work\dkd_study_run")
RESULTS = ROOT / "results"
OUTPUT = Path(__file__).resolve().parent / "Figure4_spatial_validation_v4"
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42
# svg.fonttype='none'
# pdf.fonttype=42
apply_style()

pairs = ["VEGFA>KDR", "VEGFA>FLT1", "FGF1>FGFR3", "EDN1>EDNRA", "SEMA6A>PLXNA2"]
labels = ["VEGFA–KDR", "VEGFA–FLT1", "FGF1–FGFR3", "EDN1–EDNRA", "SEMA6A–PLXNA2"]
spatial = pd.read_csv(RESULTS / "GSE261545_spatial_pair_results.csv").set_index("pair")
direction = pd.read_csv(RESULTS / "GSE261545_direction_support_ci.csv").set_index("pair")
loo = pd.read_csv(RESULTS / "robustness_spatial_leave_one_out.csv").set_index("pair")
ffpe = pd.read_csv(RESULTS / "GSE307817_sample_metrics.csv")

classes = ["DKDG", "SGS", "GGS"]
spatial_pairs = [pair for pair in pairs if pair in spatial.index]
spatial_labels = [labels[pairs.index(pair)] for pair in spatial_pairs]
pair_values = spatial.loc[
    spatial_pairs, ["mean_DKDG", "mean_SGS", "mean_GGS"]
].to_numpy(float)
row_centered = pair_values - pair_values.mean(axis=1, keepdims=True)
scale = np.maximum(pair_values.std(axis=1, keepdims=True), 1e-9)
relative = row_centered / scale
pair_fdr = spatial.loc[spatial_pairs, "fdr"].to_numpy(float)

fig, axes = plt.subplots(
    2,
    2,
    figsize=(183 / 25.4, 122 / 25.4),
)
ax_a, ax_b, ax_c, ax_d = axes.ravel()

for row in range(pair_values.shape[0]):
    for col in range(pair_values.shape[1]):
        ax_a.add_patch(
            Rectangle(
                (col - 0.5, row - 0.5),
                1,
                1,
                facecolor=plt.get_cmap("RdBu_r")(
                    matplotlib.colors.Normalize(-1.5, 1.5)(relative[row, col])
                ),
                edgecolor="none",
            )
        )
        ax_a.text(
            col,
            row,
            f"{pair_values[row, col]:.2f}",
            ha="center",
            va="center",
            fontsize=5.8,
            color="white" if abs(relative[row, col]) > 0.8 else PALETTE["neutral_dark"],
        )
ax_a.set_xlim(-0.5, pair_values.shape[1] - 0.5)
ax_a.set_ylim(pair_values.shape[0] - 0.5, -0.5)
ax_a.set_xticks(range(3))
ax_a.set_xticklabels(classes)
ax_a.set_yticks(range(len(spatial_labels)))
ax_a.set_yticklabels(spatial_labels)
ax_a.tick_params(length=0)
for spine in ax_a.spines.values():
    spine.set_visible(False)
for row, (pair, fdr_value) in enumerate(zip(spatial_pairs, pair_fdr)):
    if fdr_value >= 0.05:
        ax_a.text(
            2.48,
            row,
            "NS",
            ha="right",
            va="center",
            fontsize=5.8,
            color=(
                "white"
                if abs(relative[row, -1]) > 0.8
                else PALETTE["neutral_dark"]
            ),
            fontstyle="italic",
        )
ax_a.set_title(
    "GSE261545 pair score by class (row-scaled)",
    loc="left",
    fontweight="bold",
    pad=10,
)
ax_a.text(
    0.0,
    -0.28,
    "Colours scale each row separately; printed values are untransformed.",
    transform=ax_a.transAxes,
    ha="left",
    va="top",
    fontsize=5.7,
    color=PALETTE["neutral_dark"],
)
add_panel_label(ax_a, "a")

direction_rows = direction.loc[pairs]
estimates = direction_rows["direction_preference"].to_numpy(float)
ci_low = direction_rows["direction_preference_bootstrap_ci_low"].to_numpy(float)
ci_high = direction_rows["direction_preference_bootstrap_ci_high"].to_numpy(float)
forest_plot(ax_b, labels, estimates, ci_low, ci_high, "P→E − E→P support")
ax_b.set_title("Spatial direction preference", loc="left", fontweight="bold", pad=10)
add_panel_label(ax_b, "b")

loo_pairs = [pair for pair in pairs if pair in loo.index]
loo_values = loo.loc[loo_pairs, "relative_loo_range"].to_numpy(float)
ax_c.barh(
    np.arange(len(loo_pairs)),
    loo_values,
    color=[PALETTE["blue"] if value < 0.25 else PALETTE["red"] for value in loo_values],
    edgecolor="white",
    linewidth=0.6,
)
ax_c.set_yticks(np.arange(len(loo_pairs)))
ax_c.set_yticklabels([labels[pairs.index(pair)] for pair in loo_pairs])
ax_c.invert_yaxis()
ax_c.axvline(0.25, color=PALETTE["neutral"], ls="--", lw=0.8)
ax_c.set_xlabel("Relative leave-one-out range")
ax_c.set_title("Glomerulus-level stability", loc="left", fontweight="bold", pad=10)
add_panel_label(ax_c, "c")

ffpe_metric = "VEGFA_KDR_direction_preference"
for group, color, offset in [
    ("Reference", PALETTE["blue"], -0.12),
    ("DKD", PALETTE["red"], 0.12),
]:
    center = 0 if group == "Reference" else 1
    values = ffpe.loc[ffpe["group"] == group, ffpe_metric].to_numpy(float)
    jitter = np.linspace(-0.03, 0.03, len(values))
    ax_d.scatter(
        np.full(len(values), center) + jitter + offset,
        values,
        s=20,
        color=color,
        edgecolor="white",
        linewidth=0.6,
        zorder=3,
    )
    ax_d.plot(
        [center + offset - 0.16, center + offset + 0.16],
        [np.median(values), np.median(values)],
        color=color,
        lw=1.6,
    )
ax_d.set_xticks([0, 1])
ax_d.set_xticklabels(["Reference\n(nephrectomy)", "DKD\n(biopsy)"])
ax_d.set_ylabel("VEGFA–KDR direction preference")
ax_d.set_xlabel("Group is confounded with tissue source", fontsize=5.8)
ax_d.set_title("GSE307817 slice-level boundary case", loc="left", fontweight="bold", pad=10)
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
