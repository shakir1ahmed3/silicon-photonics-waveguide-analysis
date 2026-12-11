"""Shared matplotlib style: one palette and one set of chart conventions.

Colour follows the entity everywhere: TE is always blue, TM always orange,
and the third series is aqua. The three slots are validated for colour-vision
deficiency on every pair. Orange and aqua are below 3:1 contrast on white, so
lines are also labelled directly.
"""

from __future__ import annotations

import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK_2 = "#191919", "#666666"
GRID, AXIS = "#e7e7e7", "#c2c2c2"
POL_COLOR = {"TE": BLUE, "TM": ORANGE}

# Sequential (single hue, light -> dark) for intensities.
INTENSITY = LinearSegmentedColormap.from_list(
    "intensity", ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#2370cd", "#0f4a96", "#0e3d7e"]
)
# Diverging (blue <-> red, grey midpoint) for signed field components.
SIGNED = LinearSegmentedColormap.from_list(
    "signed", ["#0e3d7e", "#338ced", "#9dc8f7", "#efefef", "#f5a3a3", "#ec4647", "#9b1c1d"]
)


def apply() -> None:
    mpl.rcParams.update({
        "figure.dpi": 110,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "font.family": ["Segoe UI", "DejaVu Sans", "sans-serif"],
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.titleweight": "semibold",
        "axes.titlelocation": "left",
        "axes.labelcolor": INK_2,
        "axes.edgecolor": AXIS,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "xtick.color": INK_2,
        "ytick.color": INK_2,
        "text.color": INK,
        "lines.linewidth": 2.0,
        "lines.markersize": 6,
        "legend.frameon": False,
        "legend.fontsize": 9,
        "mathtext.default": "regular",
    })


def label_end(ax, x, y, text, color, dx=4, dy=0, ha="left"):
    """Direct label next to a line end, in ink colour (marker carries identity)."""
    ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points",
                color=INK, fontsize=9, va="center", ha=ha)
    ax.plot([x], [y], "o", color=color, ms=6, mec="white", mew=1.5, zorder=5)
