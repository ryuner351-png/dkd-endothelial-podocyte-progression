from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from pathlib import Path

from figure_utils import (
    PALETTE,
    add_panel_label,
    apply_style,
)
from audit_panel_alignment import require_matplotlib_panel_alignment


ROOT = Path(r"C:\Users\yunar\Desktop\1206\work\dkd_study_run")
OUTPUT = ROOT / "figures" / "Figure1_evidence_design"
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42
# svg.fonttype='none'
# pdf.fonttype=42
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42
apply_style()

datasets = [
    ("GSE142025", "Bulk", 36, "36 samples"),
    ("GSE30528", "Bulk", 22, "22"),
    ("GSE96804", "Bulk", 61, "61"),
    ("GSE261545", "Spatial", 82, "82 glomeruli"),
    ("GSE307817", "Spatial", 12, "12 slices"),
    ("GSE131882", "scRNA", 6, "3 vs 3 donors"),
    ("GSE209781", "scRNA", 6, "3 vs 3 donors"),
    ("GSE195460", "scRNA", 3, "3 libraries"),
    ("TCMSP 2.3", "Formula", 6, "6/7 herbs"),
]
modalities = ["Bulk", "Spatial", "scRNA", "Formula"]
dataset_names = [row[0] for row in datasets]
y_map = {name: len(datasets) - index - 1 for index, name in enumerate(dataset_names)}
x_map = {name: index for index, name in enumerate(modalities)}
modality_colors = {
    "Bulk": PALETTE["blue"],
    "Spatial": PALETTE["green"],
    "scRNA": PALETTE["violet"],
    "Formula": PALETTE["gold"],
}

fig, axes = plt.subplots(
    1,
    2,
    figsize=(183 / 25.4, 95 / 25.4),
    gridspec_kw={"width_ratios": [1, 1]},
)
ax, ax_b = axes

for dataset, modality, count, label in datasets:
    ax.scatter(
        x_map[modality],
        y_map[dataset],
        s=40 + 18 * np.sqrt(count),
        color=modality_colors[modality],
        edgecolor="white",
        linewidth=0.8,
        zorder=3,
    )
    ax.text(
        x_map[modality] + 0.26,
        y_map[dataset],
        label,
        va="center",
        fontsize=6,
        color=PALETTE["neutral_dark"],
    )
ax.set_xlim(-0.5, 3.9)
ax.set_ylim(-0.6, len(datasets) - 0.4)
ax.set_xticks(range(len(modalities)))
ax.set_xticklabels(modalities)
ax.set_yticks([y_map[name] for name in dataset_names])
ax.set_yticklabels(dataset_names)
ax.set_xlabel("Evidence modality")
ax.grid(axis="x", color="#ECECEC", lw=0.6)
ax.set_title("Data modalities and cohort sizes", loc="left", fontweight="bold", pad=12)
add_panel_label(ax, "a", x=0, y=1.01, x_offset_pt=-12, y_offset_pt=4)

capabilities = [
    "Abundance",
    "Localization",
    "Direction",
    "Case-control",
    "Causal proof",
]
status = {
    "GSE142025": [2, 0, 0, 2, 0],
    "GSE30528": [2, 0, 0, 2, 0],
    "GSE96804": [2, 0, 0, 2, 0],
    "GSE261545": [2, 2, 1, 1, 0],
    "GSE307817": [2, 2, 1, 1, 0],
    "GSE131882": [2, 1, 2, 2, 0],
    "GSE209781": [2, 1, 1, 2, 0],
    "GSE195460": [2, 1, 1, 1, 0],
    "TCMSP 2.3": [0, 0, 0, 0, 0],
}
matrix = np.asarray([status[name] for name in dataset_names], dtype=float)
colors = np.empty((*matrix.shape, 4))
status_colors = {
    0: "#F1F1F1",
    1: "#D7E8F5",
    2: "#6F9FCB",
}
for row in range(matrix.shape[0]):
    for col in range(matrix.shape[1]):
        ax_b.add_patch(
            Rectangle(
                (col - 0.5, row - 0.5),
                1,
                1,
                facecolor=status_colors[int(matrix[row, col])],
                edgecolor="none",
            )
        )
        colors[row, col] = matplotlib.colors.to_rgba(
            status_colors[int(matrix[row, col])]
        )
        symbol = {0: "—", 1: "partial", 2: "yes"}[int(matrix[row, col])]
        ax_b.text(
            col,
            row,
            symbol,
            ha="center",
            va="center",
            fontsize=5.8,
            color=PALETTE["neutral_dark"],
        )
ax_b.set_xlim(-0.5, matrix.shape[1] - 0.5)
ax_b.set_ylim(matrix.shape[0] - 0.5, -0.5)
ax_b.set_xticks(range(len(capabilities)))
ax_b.set_xticklabels(capabilities, rotation=35, ha="right", rotation_mode="anchor")
ax_b.set_yticks(range(len(dataset_names)))
ax_b.set_yticklabels(dataset_names)
ax_b.set_title("What each layer can establish", loc="left", fontweight="bold", pad=12)
ax_b.tick_params(length=0)
for spine in ax_b.spines.values():
    spine.set_visible(False)
add_panel_label(ax_b, "b", x=0, y=1.01, x_offset_pt=-12, y_offset_pt=4)

fig.tight_layout(pad=1.2)
require_matplotlib_panel_alignment(
    fig,
    axes=axes,
    panel_ids=["a", "b"],
    row_groups=[["a", "b"]],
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
