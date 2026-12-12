from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize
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
DOCKING = ROOT / "results" / "docking"
OUTPUT = Path(__file__).resolve().parent / "Figure8_docking_prioritization_v5_3"
SOURCE = Path(__file__).resolve().parent / "Figure8_v5_3_source_data"
apply_style()
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams.update({"svg.fonttype": "none", "pdf.fonttype": 42})

seed_summary = pd.read_csv(
    DOCKING / "seed_replicates" / "KDR_seed_replicate_summary.csv"
)
seed_runs = pd.read_csv(
    DOCKING / "seed_replicates" / "KDR_seed_replicate_runs.csv"
)
contacts = pd.read_csv(
    DOCKING / "validation" / "KDR_pose_residue_contacts.csv"
)
top20 = pd.read_csv(
    DOCKING / "formula_screen" / "KDR_formula_virtual_screen_top20.csv"
)
redocking = json.loads(
    (DOCKING / "validation" / "KDR_redocking_validation.json").read_text(
        encoding="utf-8"
    )
)

candidate_order = [
    "GIG_crystal_ligand",
    "Paeoniflorigenone",
    "Baicalin",
    "luteolin",
    "quercetin",
    "kaempferol",
    "baicalein",
]
display_order = [
    "GIG crystal",
    "Paeoniflorigenone",
    "Baicalin",
    "Luteolin",
    "Quercetin",
    "Kaempferol",
    "Baicalein",
]
seed_summary = seed_summary.set_index("name").reindex(candidate_order)

fig, axes = plt.subplots(
    2,
    2,
    figsize=(183 / 25.4, 146 / 25.4),
    gridspec_kw={"width_ratios": [0.92, 1.12], "height_ratios": [0.84, 1.08]},
)
ax_validate, ax_seed, ax_contact, ax_screen = axes.ravel()

# a. Redocking validation and protocol-level boundary.
ax_validate.set_xlim(0, 2.5)
ax_validate.set_ylim(0, 1)
ax_validate.axvspan(0, 2.0, color="#E3F0EA", alpha=0.7)
ax_validate.axvspan(2.0, 2.5, color="#F6E2E0", alpha=0.75)
ax_validate.axvline(2.0, color=PALETTE["neutral_dark"], lw=0.9, ls="--")
rmsd = float(redocking["heavy_atom_symmetry_corrected_rmsd_angstrom"])
ax_validate.scatter([rmsd], [0.62], s=50, color=PALETTE["blue"], zorder=4)
ax_validate.annotate(
    f"{rmsd:.2f} Å",
    (rmsd, 0.62),
    xytext=(10, 0),
    textcoords="offset points",
    va="center",
    fontsize=7,
    fontweight="bold",
    color=PALETTE["blue"],
)
ax_validate.text(
    1.0,
    0.20,
    "Pass: < 2 Å",
    fontsize=6.2,
    color="#2F6E52",
    fontweight="bold",
    ha="center",
)
ax_validate.text(
    2.25,
    0.20,
    "Fail",
    fontsize=6.0,
    color=PALETTE["red"],
    ha="center",
)
ax_validate.set_xticks([0, 0.5, 1.0, 1.5, 2.0, 2.5])
ax_validate.set_xlabel("Symmetry-corrected heavy-atom RMSD (Å)")
ax_validate.set_yticks([])
ax_validate.set_title("2OH4 co-crystal ligand recovery", loc="left", fontweight="bold", pad=11)
ax_validate.text(
    0.03,
    0.88,
    "GIG control: 3 seeds, mean −11.88 kcal/mol",
    transform=ax_validate.transAxes,
    fontsize=5.8,
    va="top",
    color=PALETTE["neutral_dark"],
)
add_panel_label(ax_validate, "a")

# b. Seed-level affinity stability.
y = np.arange(len(candidate_order))[::-1]
for yi, name in zip(y, candidate_order):
    values = seed_runs.loc[
        seed_runs["name"] == name,
        "best_affinity_kcal_mol",
    ].to_numpy(float)
    color = PALETTE["neutral_dark"] if name == "GIG_crystal_ligand" else PALETTE["blue"]
    ax_seed.scatter(
        values,
        np.full(len(values), yi),
        s=18,
        color=color,
        alpha=0.85,
        edgecolor="white",
        linewidth=0.4,
        zorder=3,
    )
    mean = float(seed_summary.loc[name, "mean"])
    sd = float(seed_summary.loc[name, "std"])
    ax_seed.errorbar(
        mean,
        yi,
        xerr=sd,
        fmt="o",
        color=PALETTE["red"] if name != "GIG_crystal_ligand" else PALETTE["neutral_dark"],
        ms=4,
        lw=1.1,
        capsize=2,
        zorder=4,
    )
ax_seed.set_yticks(y)
ax_seed.set_yticklabels(display_order)
ax_seed.set_xlabel("Vina affinity (kcal/mol)")
ax_seed.set_xlim(-12.3, -5.2)
ax_seed.set_xticks([-12, -10, -8, -6])
ax_seed.grid(axis="x", color="#E7E7E7", lw=0.5)
ax_seed.set_title("Three-seed docking stability", loc="left", fontweight="bold", pad=11)
add_panel_label(ax_seed, "b")

# c. ATP-site contact map for the six prespecified candidates.
compound_names = [
    "Paeoniflorigenone",
    "Baicalin",
    "luteolin",
    "quercetin",
    "kaempferol",
    "baicalein",
]
compound_display = [
    "Paeoniflorigenone",
    "Baicalin",
    "Luteolin",
    "Quercetin",
    "Kaempferol",
    "Baicalein",
]
compound_compact = ["PAE", "BCL", "LUT", "QUE", "KAE", "BAI"]
residue_specs = [
    ("A", 883, "GLU"),
    ("A", 846, "VAL"),
    ("A", 838, "LEU"),
    ("A", 916, "PHE"),
    ("A", 917, "CYS"),
    ("A", 915, "GLU"),
    ("A", 866, "LYS"),
    ("A", 1044, "ASP"),
    ("A", 1045, "PHE"),
    ("A", 864, "ALA"),
]
matrix = np.full((len(compound_names), len(residue_specs)), np.nan)
polar_matrix = np.zeros_like(matrix, dtype=bool)
for row_index, compound in enumerate(compound_names):
    pose_id = f"formula_screen_top20:{compound}"
    subset = contacts[contacts["pose_id"] == pose_id]
    for column_index, (chain, residue_number, residue) in enumerate(residue_specs):
        match = subset[
            (subset["chain"] == chain)
            & (subset["residue_number"] == residue_number)
            & (subset["residue"] == residue)
        ]
        if not match.empty:
            matrix[row_index, column_index] = float(
                match.iloc[0]["minimum_distance_angstrom"]
            )
            polar_matrix[row_index, column_index] = (
                int(match.iloc[0]["n_polar_pairs_le_3_5A"]) > 0
            )
above_threshold = np.isfinite(matrix) & (matrix > 4.0)
display_matrix = np.where(np.isfinite(matrix) & (matrix <= 4.0), matrix, np.nan)
masked = np.ma.masked_invalid(display_matrix)
image = ax_contact.imshow(
    masked.T,
    cmap="Blues_r",
    norm=Normalize(vmin=2.0, vmax=4.0),
    aspect="auto",
)
cax = ax_contact.inset_axes([0.60, -0.20, 0.36, 0.055])
colorbar = fig.colorbar(image, cax=cax, orientation="horizontal")
colorbar.set_ticks([2.0, 3.0, 4.0])
colorbar.set_label("Minimum distance (Å; ≤4.0 shown)", fontsize=5.3)
colorbar.ax.tick_params(labelsize=5.2, length=2, pad=1)
for row_index in range(matrix.shape[1]):
    for column_index in range(matrix.shape[0]):
        value = matrix[column_index, row_index]
        if above_threshold[column_index, row_index]:
            ax_contact.text(
                column_index,
                row_index,
                ">4.0",
                ha="center",
                va="center",
                fontsize=4.5,
                color=PALETTE["neutral"],
            )
        elif not np.isfinite(value):
            ax_contact.text(
                column_index,
                row_index,
                "–",
                ha="center",
                va="center",
                fontsize=5,
                color=PALETTE["neutral"],
            )
        elif polar_matrix[column_index, row_index]:
            ax_contact.scatter(
                column_index,
                row_index,
                s=10,
                color=PALETTE["red"],
                zorder=3,
                linewidth=0,
            )
ax_contact.set_xticks(range(len(compound_names)))
ax_contact.set_xticklabels(
    compound_compact,
    ha="center",
)
ax_contact.set_yticks(range(len(residue_specs)))
ax_contact.set_yticklabels(
    [f"{residue}{number}" for _, number, residue in residue_specs]
)
ax_contact.tick_params(length=0)
for spine in ax_contact.spines.values():
    spine.set_visible(False)
ax_contact.set_title(
    "KDR contacts (darker = closer)",
    loc="left",
    fontweight="bold",
    pad=11,
)
ax_contact.text(
    0.01,
    -0.30,
    "Red dot: ≥1 polar N/O pair ≤3.5 Å",
    transform=ax_contact.transAxes,
    ha="left",
    va="top",
    fontsize=5.7,
    color=PALETTE["neutral_dark"],
)
add_panel_label(ax_contact, "c")

# d. Formula virtual-screen top 20 with prespecified candidates highlighted.
top20 = top20.sort_values(
    "affinity_kcal_mol",
    ascending=True,
).head(15).reset_index(drop=True)
highlight = {
    "Paeoniflorigenone",
    "Baicalin",
    "luteolin",
    "quercetin",
    "kaempferol",
    "baicalein",
}
compact_names = {
    "(3S,8S,9S,10R,13R,14S,17R)-10,13-dimethyl-17-[(2R,5S)-5-propan-2-yloctan-2-yl]-2,3,4,7,8,9,11,12,14,15,16,17-dodecahydro-1H-cyclopenta[a]phenanthren-3-ol": "Triterpenoid MOL000033",
    "isomucronulatol-7,2'-di-O-glucosiole": "Isomucronulatol glucoside",
    "campest-5-en-3beta-ol": "Campest-5-en-3β-ol",
    "6-Hydroxynaringenin": "6-Hydroxynaringenin",
}
top20["label"] = top20["molecule_name"].map(
    lambda value: compact_names.get(
        value,
        value[:1].upper() + value[1:] if value else value,
    )
)
y_screen = np.arange(len(top20))[::-1]
for yi, row in zip(y_screen, top20.itertuples()):
    color = PALETTE["red"] if row.molecule_name in highlight else PALETTE["blue_light"]
    ax_screen.hlines(yi, -8.0, row.affinity_kcal_mol, color=color, lw=1.2, alpha=0.9)
    ax_screen.scatter(
        row.affinity_kcal_mol,
        yi,
        s=18 if row.molecule_name in highlight else 12,
        color=color,
        edgecolor="white" if row.molecule_name in highlight else "none",
        linewidth=0.4,
        zorder=3,
    )
ax_screen.set_yticks(y_screen)
ax_screen.set_yticklabels(top20["label"], fontsize=5.6)
ax_screen.set_xlabel("Vina affinity (kcal/mol)")
ax_screen.set_xlim(-10.2, -8.7)
ax_screen.grid(axis="x", color="#E7E7E7", lw=0.5)
ax_screen.set_title("Formula component virtual screen", loc="left", fontweight="bold", pad=11)
add_panel_label(ax_screen, "d")

SOURCE.mkdir(parents=True, exist_ok=True)
pd.DataFrame(
    [
        {
            "redocking_rmsd_angstrom": rmsd,
            "threshold_angstrom": 2.0,
            "gig_seed_mean_affinity": float(
                seed_summary.loc["GIG_crystal_ligand", "mean"]
            ),
        }
    ]
).to_csv(SOURCE / "redocking_validation.csv", index=False, encoding="utf-8-sig")
seed_runs.to_csv(SOURCE / "seed_replicate_runs.csv", index=False, encoding="utf-8-sig")
pd.DataFrame(
    matrix,
    index=compound_display,
    columns=[f"{residue}{number}" for _, number, residue in residue_specs],
).to_csv(SOURCE / "pocket_contact_min_distance.csv", encoding="utf-8-sig")
top20.to_csv(SOURCE / "formula_screen_top20.csv", index=False, encoding="utf-8-sig")

fig.subplots_adjust(
    left=0.09,
    right=0.97,
    bottom=0.10,
    top=0.93,
    wspace=0.42,
    hspace=0.38,
)
require_matplotlib_panel_alignment(
    fig,
    axes=[ax_validate, ax_seed, ax_contact, ax_screen],
    panel_ids=["a", "b", "c", "d"],
    row_groups=[["a", "b"], ["c", "d"]],
    column_groups=[["a", "c"], ["b", "d"]],
    exclude_axes=[],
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
