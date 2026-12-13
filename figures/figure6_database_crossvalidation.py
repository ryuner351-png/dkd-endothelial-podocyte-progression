from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from pathlib import Path

from figure_utils import PALETTE, add_panel_label, apply_style


ROOT = Path(r"C:\Users\yunar\Desktop\1206\work\dkd_study_run")
RESULTS = ROOT / "results" / "algorithm_upgrade_v2"
OUTPUT = Path(__file__).resolve().parent / "ExtendedData_Figure1_formula_crossvalidation"
apply_style()
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42
# svg.fonttype='none'
# pdf.fonttype=42

consensus = pd.read_csv(RESULTS / "TCM_three_database_target_consensus.csv")
coverage = pd.read_csv(RESULTS / "TCM_formula_database_herb_coverage.csv")

gene_order = consensus["gene_symbol"].tolist()
database_columns = [
    ("TCMSP", "tcmsp_supported", "tcmsp_edges"),
    ("HERB", "herb_supported", "herb_edges"),
    ("ETCM", "etcm_supported", "etcm_edges"),
]

fig, axes = plt.subplots(
    2,
    2,
    figsize=(158 / 25.4, 120 / 25.4),
    gridspec_kw={"height_ratios": [1, 1]},
)
ax_a, ax_b, ax_c, ax_d = axes.ravel()

# Panel a: herb coverage.
coverage = coverage.set_index("database").loc[["TCMSP 2.3", "HERB 2.0", "ETCM 2.0"]]
y = np.arange(len(coverage))
fractions = coverage["herbs_mapped"] / coverage["herbs_total"]
colors = [PALETTE["blue_light"], PALETTE["green"], PALETTE["violet"]]
ax_a.barh(y, fractions, color=colors, edgecolor="white", linewidth=0.8)
for yi, (_, row) in zip(y, coverage.iterrows()):
    ax_a.text(
        fractions.loc[row.name] - 0.04,
        yi,
        f"{int(row['herbs_mapped'])}/{int(row['herbs_total'])}",
        ha="right",
        va="center",
        color="white",
        fontsize=6,
        fontweight="bold",
    )
ax_a.set_yticks(y)
ax_a.set_yticklabels(["TCMSP 2.3", "HERB 2.0", "ETCM 2.0"])
ax_a.invert_yaxis()
ax_a.set_xlim(0, 1.05)
ax_a.set_xticks([0, 0.5, 1.0])
ax_a.set_xticklabels(["0", "3.5", "7"])
ax_a.set_xlabel("Mapped components")
ax_a.set_title("Formula-component coverage", loc="left", fontweight="bold", pad=10)
add_panel_label(ax_a, "a")

# Panel b: database-target presence and edge counts.
supported = np.asarray(
    [
        consensus[flag].to_numpy(int)
        for _, flag, _ in database_columns
    ]
)
edge_counts = np.asarray(
    [
        consensus[count].to_numpy(int)
        for _, _, count in database_columns
    ]
)
for row in range(supported.shape[0]):
    for col in range(supported.shape[1]):
        ax_b.add_patch(
            Rectangle(
                (col - 0.5, row - 0.5),
                1,
                1,
                facecolor=(
                    PALETTE["blue"]
                    if supported[row, col]
                    else "#F1F1F1"
                ),
                edgecolor="white",
                linewidth=0.8,
            )
        )
        ax_b.text(
            col,
            row,
            str(edge_counts[row, col]) if supported[row, col] else "—",
            ha="center",
            va="center",
            fontsize=7.0,
            color="white" if supported[row, col] else PALETTE["neutral_dark"],
        )
ax_b.set_xlim(-0.5, len(gene_order) - 0.5)
ax_b.set_ylim(len(database_columns) - 0.5, -0.5)
ax_b.set_xticks(range(len(gene_order)))
ax_b.set_xticklabels(
    gene_order,
    rotation=65,
    ha="right",
    rotation_mode="anchor",
    fontsize=5.4,
)
ax_b.set_yticks(range(len(database_columns)))
ax_b.set_yticklabels(["TCMSP 2.3", "HERB 2.0", "ETCM 2.0"])
ax_b.tick_params(axis="x", length=0, pad=5)
ax_b.tick_params(axis="y", length=0)
for spine in ax_b.spines.values():
    spine.set_visible(False)
ax_b.set_title("Candidate-target support by database", loc="left", fontweight="bold", pad=10)
add_panel_label(ax_b, "b")

# Panel c: consensus tiers.
tiers = [
    ("3 databases", int((consensus["database_support_count"] == 3).sum())),
    ("2 databases", int((consensus["database_support_count"] == 2).sum())),
    ("1 database", int((consensus["database_support_count"] == 1).sum())),
    ("Not detected", int((consensus["database_support_count"] == 0).sum())),
]
tier_labels = [label for label, _ in tiers]
tier_values = [value for _, value in tiers]
tier_colors = [PALETTE["blue"], "#8FB3D9", "#CFCECE", "#F1F1F1"]
ax_c.barh(
    np.arange(len(tiers)),
    tier_values,
    color=tier_colors,
    edgecolor="white",
    linewidth=0.8,
)
for yi, value in enumerate(tier_values):
    ax_c.text(
        value + 0.08,
        yi,
        str(value),
        va="center",
        ha="left",
        fontsize=6,
    )
ax_c.set_yticks(np.arange(len(tiers)))
ax_c.set_yticklabels(tier_labels)
ax_c.invert_yaxis()
ax_c.set_xlabel("Candidate targets")
ax_c.set_xlim(0, max(tier_values) + 1.0)
ax_c.tick_params(axis="x", labelsize=7.5)
ax_c.set_title("Database consensus tiers", loc="left", fontweight="bold", pad=10)
add_panel_label(ax_c, "c")

# Panel d: support for high-confidence targets.
high = consensus[consensus["database_support_count"] >= 2].copy()
high = high.sort_values("database_support_count", ascending=False)
x = np.arange(len(high))
width = 0.24
source_specs = [
    ("TCMSP", "tcmsp_edges", PALETTE["blue"]),
    ("HERB", "herb_edges", PALETTE["green"]),
    ("ETCM", "etcm_edges", PALETTE["violet"]),
]
for index, (label, column, color) in enumerate(source_specs):
    ax_d.bar(
        x + (index - 1) * width,
        high[column].to_numpy(float),
        width=width,
        color=color,
        label=label,
        edgecolor="white",
        linewidth=0.5,
    )
ax_d.set_xticks(x)
ax_d.set_xticklabels(high["gene_symbol"])
ax_d.set_yscale("symlog", linthresh=1)
ax_d.set_ylabel("Database edges")
ax_d.set_title("Consensus target edges", loc="left", fontweight="bold", pad=12)
ax_d.tick_params(axis="both", labelsize=7.5)
ax_d.legend(
    loc="upper left",
    bbox_to_anchor=(0.0, 0.92),
    ncol=3,
    frameon=False,
    fontsize=5.5,
    handlelength=1.0,
)
add_panel_label(ax_d, "d")

OUTPUT.parent.mkdir(parents=True, exist_ok=True)
fig.tight_layout(pad=1.2)
from audit_panel_alignment import require_matplotlib_panel_alignment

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
fig.savefig(OUTPUT.with_suffix(".svg"), bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".pdf"), bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".tiff"), dpi=600, bbox_inches="tight")
fig.savefig(OUTPUT.with_suffix(".png"), dpi=300, bbox_inches="tight")
plt.close(fig)
