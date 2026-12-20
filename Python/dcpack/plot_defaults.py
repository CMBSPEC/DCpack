"""Matplotlib defaults shared with the Kompaneets Solver figures."""

from __future__ import annotations

from matplotlib import font_manager, pyplot as plt
from matplotlib.axes import Axes


# Keep the notebook portable on systems without Helvetica.
_fonts = set(font_manager.get_font_names())
ANNOTATION_FONT = next((font for font in ("Helvetica", "Arial", "Liberation Sans")
                        if font in _fonts), "DejaVu Sans")
GRID_COLOR = "0.82"


def apply_plot_style() -> None:
    """Apply the project-wide typography, layering, and export defaults."""
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "cm",
            "axes.labelsize": 14,
            "axes.titlesize": 14,
            "xtick.labelsize": 11.5,
            "ytick.labelsize": 11.5,
            "axes.linewidth": 0.8,
            "axes.axisbelow": True,
            "grid.color": GRID_COLOR,
            "grid.alpha": 1.0,
            "grid.linewidth": 0.6,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "savefig.format": "pdf",
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.03,
            "savefig.facecolor": "white",
        }
    )


def apply_grid(axis: Axes) -> None:
    """Draw equally gray solid major and dashed minor grids behind the data."""
    axis.set_axisbelow(True)
    axis.grid(
        which="major", color=GRID_COLOR, linewidth=0.6,
        linestyle="-", zorder=0,
    )
    axis.grid(
        which="minor", color=GRID_COLOR, linewidth=0.45,
        linestyle="--", zorder=0,
    )
