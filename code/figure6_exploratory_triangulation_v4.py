from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.ticker import FormatStrFormatter

FIGURE_SKILL = Path(r"C:\Users\yunar\.codex\skills\nature-figure")
sys.path.insert(0, str(FIGURE_SKILL / "scripts"))
from audit_panel_alignment import require_matplotlib_panel_alignment

from figure_utils import PALETTE, add_panel_label, apply_style, forest_plot


ROOT = Path(r"C:\Users\yunar\Desktop\1206\work\dkd_study_run")
RESULTS = ROOT / "results" / "algorithm_upgrade_v2"
OUTPUT = Path(__file__).resolve().parent / "Figure6_exploratory_triangulation"
apply_style()
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42
# svg.fonttype='none'
# pdf.fonttype=42

mr = pd.read_csv(RESULTS / "D9_exploratory_MR_results.csv")
mr_summary = json.loads(
    (RESULTS / "D9_exploratory_MR_summary.json").read_text(encoding="utf-8")
)
consensus = pd.read_csv(RESULTS / "TCM_three_database_target_consensus.csv")
instrument_counts = mr_summary["instruments_by_exposure"]

fig, axes = plt.subplots(
    2,
    2,
    figsize=(158 / 25.4, 122 / 25.4),
    gridspec_kw={"width_ratios": [1.05, 1], "height_ratios": [1, 1]},
)
ax_ckd, ax_egfr, ax_dm, ax_evidence = axes.ravel()

exposure_order = ["VEGFA", "KDR", "SEMA6A", "FGF1", "FGFR3"]
outcome_specs = [
    (ax_ckd, "CKD", "a", "CKD (log OR; random-effects IVW)"),
    (ax_egfr, "eGFR", "b", "eGFR (log(eGFR); random-effects IVW)"),
    (ax_dm, "eGFR_diabetes", "c", "Diabetic eGFR (log(eGFR); random-effects IVW)"),
]
for axis, outcome, panel, xlabel in outcome_specs:
    rows = mr[mr["outcome"] == outcome].set_index("exposure").reindex(exposure_order)
    labels = [
        f"{gene} ({int(rows.loc[gene, 'n_instruments'])} IV)"
        if np.isfinite(rows.loc[gene, "n_instruments"])
        else gene
        for gene in exposure_order
    ]
    estimates = rows["ivw_beta"].to_numpy(float)
    low = rows["ivw_ci_low"].to_numpy(float)
    high = rows["ivw_ci_high"].to_numpy(float)
    forest_plot(axis, labels, estimates, low, high, xlabel)
    axis.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    if outcome == "CKD":
        axis.set_xticks([-0.05, 0.0, 0.05, 0.10])
    elif outcome == "eGFR":
        axis.set_xticks([-0.008, -0.004, 0.0, 0.002])
    else:
        axis.set_xticks([-0.03, -0.02, -0.01, 0.0, 0.01])
    axis.set_title(
        "Exploratory MR: "
        + (
            "diabetic eGFR"
            if outcome == "eGFR_diabetes"
            else outcome
        ),
        loc="left",
        fontweight="bold",
        pad=11,
    )
    add_panel_label(axis, panel)

# d. Candidate evidence map: three formula databases plus MR instrument support.
gene_order = consensus["gene_symbol"].tolist()
db_columns = [
    ("TCMSP", "tcmsp_supported"),
    ("HERB", "herb_supported"),
    ("ETCM", "etcm_supported"),
]
n_cols = 4
n_rows = len(gene_order)
consensus = consensus.set_index("gene_symbol").reindex(gene_order)
for row, gene in enumerate(gene_order):
    for col, (_, column) in enumerate(db_columns):
        supported = int(consensus.loc[gene, column]) == 1
        ax_evidence.add_patch(
            Rectangle(
                (col - 0.5, row - 0.5),
                1,
                1,
                facecolor=PALETTE["blue"] if supported else "#F2F2F2",
                edgecolor="white",
                linewidth=0.8,
            )
        )
        ax_evidence.text(
            col,
            row,
            "●" if supported else "—",
            ha="center",
            va="center",
            fontsize=6.2,
            color="white" if supported else PALETTE["neutral"],
        )
    value = int(instrument_counts.get(gene, 0))
    ax_evidence.add_patch(
        Rectangle(
            (3 - 0.5, row - 0.5),
            1,
            1,
            facecolor="#E7E1F0" if value else "#F7F7F7",
            edgecolor="white",
            linewidth=0.8,
        )
    )
    ax_evidence.text(
        3,
        row,
        str(value),
        ha="center",
        va="center",
        fontsize=6.1,
        fontweight="bold" if value else "normal",
        color=PALETTE["violet"] if value else PALETTE["neutral"],
    )
ax_evidence.set_xlim(-0.5, n_cols - 0.5)
ax_evidence.set_ylim(n_rows - 0.5, -0.5)
ax_evidence.set_xticks(range(n_cols))
ax_evidence.set_xticklabels(["TCMSP", "HERB", "ETCM", "MR IV"])
ax_evidence.set_yticks(range(n_rows))
ax_evidence.set_yticklabels(gene_order)
ax_evidence.tick_params(length=0)
for spine in ax_evidence.spines.values():
    spine.set_visible(False)
ax_evidence.set_title(
    "Formula databases and genetic instruments",
    loc="left",
    fontweight="bold",
    pad=11,
)
add_panel_label(ax_evidence, "d")

fig.tight_layout(pad=1.2)
require_matplotlib_panel_alignment(
    fig,
    axes=[ax_ckd, ax_egfr, ax_dm, ax_evidence],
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
