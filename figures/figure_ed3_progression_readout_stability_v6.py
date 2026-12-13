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
READOUT = ROOT / "results" / "algorithm_upgrade_v2" / "progression_readout"
OUTPUT = Path(__file__).resolve().parent / "ExtendedData_Figure3_readout_stability"

apply_style()
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams.update({"svg.fonttype": "none", "pdf.fonttype": 42})

summary = json.loads(
    (READOUT / "progression_readout_summary.json").read_text(encoding="utf-8")
)

fig, axes = plt.subplots(
    1,
    2,
    figsize=(183 / 25.4, 70 / 25.4),
    gridspec_kw={"width_ratios": [1.0, 1.05]},
)
ax_a, ax_b = axes

# a. Feature stability of the five-feature readout.
coefficient = summary["coefficient_stability"]
feature_order = [
    ("VEGFA_KDR", "VEGFA–KDR"),
    ("EDN1_EDNRA", "EDN1–EDNRA"),
    ("fraction_Myeloid", "Myeloid"),
    ("fraction_B_Plasma", "B/plasma"),
    ("fraction_T_NK", "T/NK"),
]
y = np.arange(len(feature_order))[::-1]
for yi, (key, label) in zip(y, feature_order):
    row = coefficient[key]
    crosses = row["bootstrap_ci_low"] <= 0 <= row["bootstrap_ci_high"]
    color = PALETTE["neutral"] if crosses else PALETTE["blue"]
    ax_a.plot(
        [row["bootstrap_ci_low"], row["bootstrap_ci_high"]],
        [yi, yi],
        color=color,
        lw=1.5,
        solid_capstyle="round",
    )
    ax_a.plot(row["bootstrap_median"], yi, "o", color=color, ms=4)
    ax_a.text(
        row["bootstrap_ci_high"] + 0.06,
        yi,
        f"{row['same_sign_fraction'] * 100:.0f}%",
        va="center",
        fontsize=5.7,
        color=PALETTE["neutral_dark"],
    )
ax_a.axvline(0, color=PALETTE["neutral"], ls="--", lw=0.8)
ax_a.set_xlim(-1.8, 1.0)
ax_a.set_yticks(y)
ax_a.set_yticklabels([row[1] for row in feature_order])
ax_a.set_xlabel("Bootstrap coefficient (95% CI)")
ax_a.set_title("Feature stability", loc="left", fontweight="bold", pad=12)
add_panel_label(ax_a, "a")

# b. External discrimination with and without the B/plasma component.
cohorts = ["GSE30528", "GSE30529", "GSE96804"]
series = [
    ("five_feature", "Five-feature", PALETTE["green"], "o"),
    ("leave_B_plasma_out", "B/plasma removed", PALETTE["gold"], "s"),
]
x = np.arange(len(cohorts))
for series_index, (model_name, _, color, marker) in enumerate(series):
    rows = pd.DataFrame(
        summary["models"][model_name]["external_transport"]
    ).set_index("dataset").reindex(cohorts)
    offset = (series_index - 0.5) * 0.16
    ax_b.errorbar(
        x + offset,
        rows["auc"],
        yerr=np.vstack(
            [
                rows["auc"] - rows["auc_ci_low"],
                rows["auc_ci_high"] - rows["auc"],
            ]
        ),
        fmt=marker,
        ms=4,
        lw=1.0,
        capsize=2,
        color=color,
    )
ax_b.axhline(0.5, color=PALETTE["neutral_light"], ls="--", lw=0.8)
ax_b.set_xticks(x)
ax_b.set_xticklabels(
    ["GSE30528\nGlomerular", "GSE30529\nTubular", "GSE96804\nGlomerular"]
)
ax_b.set_ylim(0.35, 1.02)
ax_b.set_ylabel("External AUC (95% CI)")
ax_b.set_title("Component dependence", loc="left", fontweight="bold", pad=12)
add_panel_label(ax_b, "b")

fig.tight_layout(pad=1.1, w_pad=1.8)
require_matplotlib_panel_alignment(
    fig,
    axes=[ax_a, ax_b],
    panel_ids=["a", "b"],
    row_groups=[["a", "b"]],
    column_groups=None,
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
