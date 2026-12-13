from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.transforms import ScaledTranslation


FIGURE_SKILL = Path(r"C:\Users\yunar\.codex\skills\nature-figure")
sys.path.insert(0, str(FIGURE_SKILL / "scripts"))
from audit_panel_alignment import require_matplotlib_panel_alignment  # noqa: E402


PALETTE = {
    "blue": "#0F4D92",
    "blue_light": "#8FB3D9",
    "red": "#B64342",
    "red_light": "#E9A6A1",
    "green": "#42949E",
    "green_light": "#AADCA9",
    "violet": "#9A4D8E",
    "gold": "#D9A441",
    "neutral": "#767676",
    "neutral_light": "#CFCECE",
    "neutral_dark": "#4D4D4D",
}


def apply_style() -> None:
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42
    plt.rcParams.update(
        {
            "font.size": 7,
            "axes.titlesize": 8,
            "axes.labelsize": 7,
            "xtick.labelsize": 6,
            "ytick.labelsize": 6,
            "legend.fontsize": 6,
            "axes.linewidth": 0.7,
            "axes.spines.right": False,
            "axes.spines.top": False,
            "legend.frameon": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )


def add_panel_label(
    ax,
    label: str,
    x: float = 0,
    y: float = 1,
    x_offset_pt: float = -8,
    y_offset_pt: float = 3,
) -> None:
    offset = ScaledTranslation(
        x_offset_pt / 72,
        y_offset_pt / 72,
        ax.figure.dpi_scale_trans,
    )
    ax.text(
        x,
        y,
        label,
        transform=ax.transAxes + offset,
        fontsize=8,
        fontweight="bold",
        ha="left",
        va="bottom",
    )


def save_publication_figure(
    fig,
    output_base: Path,
    panel_ids: list[str],
    axes: list,
    row_groups: list[list[str]] | None = None,
    column_groups: list[list[str]] | None = None,
    exclude_axes: list | None = None,
) -> None:
    output_base.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(pad=1.2)
    require_matplotlib_panel_alignment(
        fig,
        axes=axes,
        panel_ids=panel_ids,
        row_groups=row_groups,
        column_groups=column_groups,
        exclude_axes=exclude_axes or [],
        require_panel_labels=True,
        json_out=str(output_base) + ".alignment.json",
        overlay_svg=str(output_base) + ".alignment.svg",
        tolerance_pt=1.5,
        gutter_tolerance_pt=1.5,
        strict=True,
    )
    fig.savefig(output_base.with_suffix(".svg"), bbox_inches="tight")
    fig.savefig(output_base.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(output_base.with_suffix(".tiff"), dpi=600, bbox_inches="tight")
    fig.savefig(output_base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def forest_plot(
    ax,
    labels: list[str],
    estimates: np.ndarray,
    ci_low: np.ndarray,
    ci_high: np.ndarray,
    xlabel: str,
) -> None:
    y = np.arange(len(labels))[::-1]
    colors = [PALETTE["red"] if value > 0 else PALETTE["blue"] for value in estimates]
    for yi, estimate, low, high, color in zip(
        y, estimates, ci_low, ci_high, colors
    ):
        ax.plot([low, high], [yi, yi], color=color, lw=1.4, solid_capstyle="round")
        ax.plot(estimate, yi, "o", color=color, ms=4)
    ax.axvline(0, color=PALETTE["neutral"], ls="--", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel(xlabel)
    ax.grid(axis="x", color="#E5E5E5", lw=0.5)
