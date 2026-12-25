"""Shared matplotlib styling: the atlas's validated palette and chrome.

Colour follows the *entity* in every J8 figure:

* this project's own measurements (JADES DR5 counts, our fits) -> ink black,
  filled markers; the published JWST results we check against -> Donnan et al.
  2024 blue, Finkelstein et al. 2024 orange, every other paper muted grey;
* spectroscopically confirmed z > 9 galaxies -> blue; interlopers (dusty or
  old low-redshift galaxies, brown dwarfs) -> orange, with a different marker
  shape for brown dwarfs; photometric candidates -> grey;
* models: the pre-JWST literature predictions -> violet; our halo model ->
  aqua (always named in words: aqua is below 3:1 contrast on the light
  surface).

Blue, orange, violet and aqua pass the dataviz validator for every pair on the
light surface (worst colour-blind dE 9.2, normal vision 16.3; same set as C6).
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
C_DONNAN = BLUE
C_FINKELSTEIN = ORANGE
C_OTHER = MUTED
C_CONFIRMED = BLUE
C_INTERLOPER = ORANGE
C_CANDIDATE = MUTED
C_PREJWST = VIOLET
C_HALO = AQUA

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
        "svg.fonttype": "none", "svg.hashsalt": "j8-first-galaxies",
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
