"""Shared matplotlib styling: the atlas's validated palette and chrome.

Colour follows the *entity* in every I13 figure:

* our own measurements from the public catalogues -> ink black, filled markers;
* the fast stars -> orange (filled: more than 3 sigma above the escape-speed cut;
  hollow: below that);
* the published results we check against -> Haeberle et al. 2024 (H24) blue,
  Henault-Brunet et al. 2026 (HB26) violet, every other paper muted grey;
* models: a central point mass (the black hole) -> an orange ramp, light to
  dark with mass; an extended dark cluster of stellar remnants -> aqua (always
  named in words: aqua is below 3:1 contrast on the light surface); no central
  mass -> grey dashed.

Blue, orange, violet and aqua pass the dataviz validator for every pair on the
light surface (worst colour-blind dE 9.2, normal vision 16.3; same set as C6/J8).
"""

from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb

BLUE = "#2a78d6"
ORANGE = "#eb6834"
AQUA = "#1baf7a"
VIOLET = "#4a3aa7"

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_SECONDARY = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
WASH = "#e9e8e3"

C_OURS = INK
C_FAST = ORANGE
C_H24 = BLUE
C_HB26 = VIOLET
C_OTHER = MUTED
C_DARK = AQUA
C_NONE = MUTED

#: Orange ramp for black-hole masses (light = small, dark = large).
SEQ_ORANGE = ["#fbd9c9", "#f6ab88", "#eb6834", "#c24a1c", "#8c3212"]
#: Sequential blue ramp (light = little, dark = much).
SEQ_BLUE = ["#eef4fc", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]


def use_style() -> None:
    mpl.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "savefig.bbox": "tight", "savefig.dpi": 200,
        "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "font.size": 9,
        "axes.titlesize": 10.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
        "axes.titlepad": 8, "axes.labelsize": 9, "axes.labelcolor": INK_SECONDARY,
        "axes.edgecolor": AXIS, "axes.linewidth": 0.8, "axes.grid": True,
        "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False,
        "grid.color": GRID, "grid.linewidth": 0.6, "grid.linestyle": "-",
        "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "xtick.labelcolor": INK_SECONDARY, "ytick.labelcolor": INK_SECONDARY,
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "legend.fontsize": 7.5, "lines.linewidth": 1.6,
        "lines.markersize": 4, "text.color": INK, "figure.titlesize": 12,
        "figure.titleweight": "bold", "mathtext.default": "regular",
        "svg.fonttype": "none", "svg.hashsalt": "i13-omega-centauri",
        "image.origin": "lower",
    })


def lighten(color: str, amount: float) -> tuple:
    """Mix a colour toward the surface (amount 0 = unchanged, 1 = surface)."""
    c, s = to_rgb(color), to_rgb(SURFACE)
    return tuple((1 - amount) * a + amount * b for a, b in zip(c, s))


def halo(width: float = 2.2, color: str = SURFACE) -> list:
    """Path effect: a surface-coloured outline so text stays legible over data."""
    from matplotlib import patheffects

    return [patheffects.withStroke(linewidth=width, foreground=color)]


def annotate(ax, text, xy, xytext, *, color=INK_SECONDARY, fontsize=7.5, **kw):
    return ax.annotate(text, xy=xy, xytext=xytext, color=color, fontsize=fontsize,
                       arrowprops={"arrowstyle": "-", "color": color, "linewidth": 0.7,
                                   "shrinkA": 2, "shrinkB": 3}, **kw)


def caption(fig, text: str, y: float = -0.02) -> None:
    fig.text(0.5, y, text, ha="center", va="top", fontsize=7.2, color=MUTED, wrap=True)


def save(fig, path_stem, *, formats=("png", "svg")) -> list:
    written = []
    for fmt in formats:
        out = f"{path_stem}.{fmt}"
        # No date stamp, and fixed SVG ids (svg.hashsalt): a rerun gives identical files.
        fig.savefig(out, format=fmt, metadata={"Date": None} if fmt == "svg" else None)
        written.append(out)
    plt.close(fig)
    return written
