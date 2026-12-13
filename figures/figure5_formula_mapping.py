from __future__ import annotations

import matplotlib
import matplotlib.patches as mpatches

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path

from figure_utils import PALETTE, add_panel_label, apply_style
from audit_panel_alignment import require_matplotlib_panel_alignment


ROOT = Path(r"C:\Users\yunar\Desktop\1206\work\dkd_study_run")
RESULTS = ROOT / "results"
OUTPUT = Path(__file__).resolve().parent / "ExtendedData_Figure2_formula_target_mapping"
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42
# svg.fonttype='none'
# pdf.fonttype=42
apply_style()

status = pd.read_csv(RESULTS / "TCMSP_formula_herb_status.csv")
direct = pd.read_csv(RESULTS / "TCMSP_candidate_direct_hits.csv")
functional = pd.read_csv(RESULTS / "TCMSP_functional_pathway_hits.csv")

herb_order = ["Huangqi", "Danggui", "Chishao", "Chuanxiong", "Taoren", "Honghua", "Dilong"]
status = status.set_index("herb_pinyin").reindex(herb_order)
status["selected_ingredients"] = status["selected_ingredients"].fillna(0)

direct_counts = (
    direct.groupby(["herb_pinyin", "candidate_gene"])
    .size()
    .unstack(fill_value=0)
    .reindex(index=herb_order, columns=["VEGFA", "KDR"], fill_value=0)
)

pathway_summary = (
    functional.groupby("pathway_name")
    .agg(unique_genes=("symbol", "nunique"), edges=("symbol", "size"))
    .sort_values("unique_genes", ascending=True)
)

fig, axes = plt.subplots(
    2,
    2,
    figsize=(158 / 25.4, 118 / 25.4),
)
ax_a, ax_b, ax_c, ax_d = axes.ravel()

bar_colors = [
    PALETTE["blue"] if value > 0 else PALETTE["neutral_light"]
    for value in status["selected_ingredients"]
]
ax_a.barh(
    np.arange(len(herb_order)),
    status["selected_ingredients"].to_numpy(float),
    color=bar_colors,
    edgecolor="white",
    linewidth=0.6,
)
ax_a.set_yticks(np.arange(len(herb_order)))
ax_a.set_yticklabels(herb_order)
ax_a.invert_yaxis()
ax_a.set_xlabel("Ingredients with OB ≥ 30% and DL ≥ 0.18")
ax_a.set_title("Mapped formula-component coverage", loc="left", fontweight="bold", pad=10)
add_panel_label(ax_a, "a")

for row_index, herb in enumerate(herb_order):
    for col_index, gene in enumerate(["VEGFA", "KDR"]):
        count = int(direct_counts.loc[herb, gene])
        if count:
            ax_b.scatter(
                col_index,
                row_index,
                s=30 + 25 * count,
                color=PALETTE["red"] if gene == "VEGFA" else PALETTE["blue"],
                alpha=0.82,
                edgecolor="white",
                linewidth=0.7,
            )
            ax_b.text(
                col_index,
                row_index,
                str(count),
                ha="center",
                va="center",
                fontsize=5.8,
                color="white",
            )
ax_b.set_xlim(-0.5, 1.5)
ax_b.set_ylim(len(herb_order) - 0.5, -0.5)
ax_b.set_xticks([0, 1])
ax_b.set_xticklabels(["VEGFA", "KDR"])
ax_b.set_yticks(range(len(herb_order)))
ax_b.set_yticklabels(herb_order)
ax_b.set_title("Direct candidate-axis hits", loc="left", fontweight="bold", pad=10)
add_panel_label(ax_b, "b")

y_positions = np.arange(len(pathway_summary))
ax_c.barh(
    y_positions - 0.16,
    pathway_summary["unique_genes"],
    height=0.3,
    color=PALETTE["green"],
    label="Unique genes",
)
ax_c.barh(
    y_positions + 0.16,
    pathway_summary["edges"],
    height=0.3,
    color=PALETTE["gold"],
    label="Edges",
)
ax_c.set_yticks(y_positions)
ax_c.set_yticklabels(pathway_summary.index)
ax_c.set_xlabel("Count")
ax_c.legend(loc="lower right", fontsize=5.8)
ax_c.set_title("TCMSP targets in VEGFR-related pathways", loc="left", fontweight="bold", pad=10)
add_panel_label(ax_c, "c")

ladder_rows = [
    "Direct VEGFA/KDR target",
    "VEGFR pathway overlap",
    "DKD expression change",
    "Single-cell/nucleus direction",
    "Agonist/antagonist direction",
]
ladder_cols = ["Evidence", "Boundary"]
ladder_text = [
    ["9 edges", "Accessibility"],
    ["22 genes", "Shared downstream"],
    ["VEGFA axes decline", "Disease association"],
    ["P→E compatible", "Small sample; imprecise"],
    ["Unresolved", "No direction call"],
]
status_color = {
    "9 edges": "#6F9FCB",
    "22 genes": "#6F9FCB",
    "VEGFA axes decline": "#B64342",
    "P→E compatible": "#42949E",
    "Unresolved": "#E5E5E5",
}
for row_index, row in enumerate(ladder_text):
    for col_index, text in enumerate(row):
        color = status_color.get(text, "#F3F3F3")
        ax_d.add_patch(
            mpatches.Rectangle(
                (col_index - 0.5, row_index - 0.5),
                1,
                1,
                facecolor=color,
                edgecolor="white",
                linewidth=1.2,
            )
        )
        ax_d.text(
            col_index,
            row_index,
            text,
            ha="center",
            va="center",
            fontsize=5.8,
            color="white" if text in {"9 edges", "22 genes", "VEGFA axes decline", "P→E compatible"} else PALETTE["neutral_dark"],
        )
ax_d.set_xlim(-0.5, 1.5)
ax_d.set_ylim(len(ladder_rows) - 0.5, -0.5)
ax_d.set_xticks([0, 1])
ax_d.set_xticklabels(ladder_cols)
ax_d.set_yticks(range(len(ladder_rows)))
ax_d.set_yticklabels(ladder_rows)
ax_d.tick_params(length=0)
for spine in ax_d.spines.values():
    spine.set_visible(False)
ax_d.set_title("Evidence ladder and unresolved direction", loc="left", fontweight="bold", pad=10)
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
