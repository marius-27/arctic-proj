"""Shared look of the figures: colours, fonts and the source line.

Colours are assigned by role. Magnitudes use one hue from light to dark;
missing data and land are greys, never a step of the colour scale. The
categorical order is fixed and was checked for colour-blind readers.
"""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

from matplotlib import rc_context
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure

INK = "#191919"
INK_SECONDARY = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"
LAND = "#c2c2c2"
NO_DATA = "#ececec"
SERIES = ("#257de0", "#f47230", "#00b894")
"""Categorical colours in fixed order; at most three share a chart."""

BLUES = LinearSegmentedColormap.from_list(
    "project_blue",
    ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"],
)
ORANGES = LinearSegmentedColormap.from_list(
    "project_orange", ["#fde0cf", "#f9ad84", "#f47230", "#b94c14", "#6f2a07"]
)

RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],  # ships with matplotlib: same everywhere
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.titlelocation": "left",
    "axes.titleweight": "bold",
    "axes.edgecolor": AXIS,
    "axes.labelcolor": INK_SECONDARY,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "text.color": INK,
    "xtick.color": INK_SECONDARY,
    "ytick.color": INK_SECONDARY,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "svg.hashsalt": "arctic-proj",
}

SSS_SOURCE = "SSS: Copernicus Marine, doi.org/10.48670/moi-00051"
SIC_SOURCE = "sea ice: OSI SAF via Copernicus Marine, doi.org/10.48670/moi-00136"
BATHYMETRY_SOURCE = "sea floor: Copernicus Marine GLORYS12 static fields"


def styled():
    """Context in which figures are built and saved with the project style."""
    return rc_context(RC)


def add_source(fig: Figure, sources: Iterable[str]) -> None:
    """Data sources in small print under the figure."""
    fig.text(
        0.01, 0.005, "Data: " + "; ".join(sources) + ".",
        fontsize=6.5, color=INK_SECONDARY, ha="left", va="bottom",
    )  # fmt: skip


def save(fig: Figure, path: Path, dpi: int = 200) -> Path:
    """Write a figure, creating its folder if needed."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with styled():
        fig.savefig(path, dpi=dpi)
    return path
