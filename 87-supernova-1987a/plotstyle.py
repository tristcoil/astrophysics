"""Shared matplotlib styling for the project's figures.

Identical in look to the other projects', so the atlas reads as one portfolio. The categorical colours are the
atlas's validated colourblind-safe set: adjacent slots keep a CVD colour difference of dE >= 8 (OKLab x100), and
scatter plots, where any two colours can meet, use at most the hues that pass the stricter all-pairs check
(blue/orange/aqua, and violet). Aqua, yellow and magenta sit below 3:1 contrast on the page, so anything drawn in
them also carries a direct text label.
"""

from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt

# --- Categorical slots, assigned in fixed order (never cycled past slot 8) ---
BLUE = "#2a78d6"
ORANGE = "#eb6834"
AQUA = "#1baf7a"
YELLOW = "#eda100"
MAGENTA = "#e87ba4"
GREEN = "#008300"
VIOLET = "#4a3aa7"
RED = "#e34948"

# --- Chrome and ink ---
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_SECONDARY = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"

# Semantic roles: one meaning per colour in every panel of every figure.
C_RING = ORANGE          # the ring in red light (mostly hydrogen)
C_OXYGEN = AQUA          # the ring in oxygen light
C_SOFT = VIOLET          # X-rays from gas of a few million degrees
C_HARD = MAGENTA         # X-rays from hotter gas
C_DEBRIS = BLUE          # the debris in the middle
C_AR2 = YELLOW           # singly ionised argon at the centre (Webb)
C_AR6 = GREEN            # argon that has lost five electrons


def use_style() -> None:
    """Apply the project-wide rcParams. Call once at import time in figure code."""
    mpl.rcParams.update(
        {
            "figure.facecolor": SURFACE,
            "axes.facecolor": SURFACE,
            "savefig.facecolor": SURFACE,
            "savefig.bbox": "tight",
            "savefig.dpi": 200,
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans"],
            "font.size": 9,
            "axes.titlesize": 11,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlepad": 10,
            "axes.labelsize": 9,
            "axes.labelcolor": INK_SECONDARY,
            "axes.edgecolor": AXIS,
            "axes.linewidth": 0.8,
            "axes.grid": True,
            "axes.axisbelow": True,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "grid.color": GRID,
            "grid.linewidth": 0.6,
            "grid.linestyle": "-",
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "legend.frameon": False,
            "legend.fontsize": 8,
            "lines.linewidth": 1.6,
            "lines.markersize": 4,
            "text.color": INK,
            "figure.titlesize": 12,
            "figure.titleweight": "bold",
            "image.origin": "lower",
            "svg.hashsalt": "supernova-1987a",
        }
    )


def annotate(ax, text: str, xy, xytext, *, color: str = INK_SECONDARY, **kwargs):
    """A callout with a thin leader line, in the project's annotation style."""
    return ax.annotate(text, xy=xy, xytext=xytext, color=color, fontsize=8,
                       arrowprops={"arrowstyle": "-", "color": color, "linewidth": 0.8,
                                   "shrinkA": 2, "shrinkB": 4}, **kwargs)


def save(fig, path_stem, *, formats=("png", "svg"), dpi: int = 200) -> list:
    """Save a figure to every requested format, returning the paths written. Fixed ids and no date: the same
    numbers give the same file."""
    written = []
    for fmt in formats:
        out = f"{path_stem}.{fmt}"
        fig.savefig(out, format=fmt, dpi=dpi, **({"metadata": {"Date": None}} if fmt == "svg" else {}))
        written.append(out)
    plt.close(fig)
    return written
