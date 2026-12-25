"""Shared matplotlib styling: the atlas's validated palette and chrome.

Colour follows the *entity* in every figure, and no figure uses more than
three categorical hues (the dataviz validator passes blue, orange and aqua as
a set on the light surface for every pair; more would need shapes or words):

* NICER analysis teams: X-PSI (Amsterdam-led) -> blue, Illinois-Maryland ->
  orange. Inference scenarios built on one team's results take its colour.
* GW170817 (and the scenario that uses only it) -> aqua.
* radio-timing masses, published results and named equations of state ->
  ink and greys, so anything coloured is a measurement or our own fit.
* glitches: one series per figure in blue; the second, where there is one
  (J0537-6910's NICER era), in orange.

Probability regions are one hue stepped light (95%) to dark (68%), never a
rainbow.
"""

from __future__ import annotations

import matplotlib as mpl
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb

BLUE = "#2a78d6"
ORANGE = "#eb6834"
AQUA = "#1baf7a"

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_SECONDARY = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
WASH = "#e9e8e3"

C_XPSI = BLUE
C_IM = ORANGE
C_GW = AQUA
TEAM_COLOR = {"X-PSI": C_XPSI, "IM": C_IM}
TEAM_NAME = {"X-PSI": "X-PSI team", "IM": "Illinois-Maryland team"}
SCENARIO_COLOR = {"gw_lvk": C_GW, "gw_j0740": C_GW, "xpsi_2021": C_XPSI, "xpsi_now": C_XPSI,
                  "xpsi_now_stammler": C_XPSI, "xpsi_now_normpop": C_XPSI,
                  "im_2021": C_IM, "im_now": C_IM, "prior": MUTED}

#: Light/dark steps of each hue for 95% / 68% filled regions.
RAMPS = {
    BLUE: ("#b7d3f6", "#6da7ec"),
    ORANGE: ("#f8c9b4", "#f19a74"),
    AQUA: ("#bfe9d8", "#6fcfa8"),
    INK: ("#c9c8c2", "#6f6e69"),
    MUTED: ("#e1e0d9", "#c3c2b7"),
}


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
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "legend.fontsize": 8, "lines.linewidth": 1.6,
        "lines.markersize": 4, "text.color": INK, "figure.titlesize": 12,
        "figure.titleweight": "bold", "mathtext.default": "regular",
    })


def lighten(color: str, amount: float) -> tuple:
    """Mix a colour toward the surface (amount 0 = unchanged, 1 = surface)."""
    c, s = to_rgb(color), to_rgb(SURFACE)
    return tuple((1 - amount) * a + amount * b for a, b in zip(c, s))


def annotate(ax, text, xy, xytext, *, color=INK_SECONDARY, fontsize=7.5, **kw):
    return ax.annotate(text, xy=xy, xytext=xytext, color=color, fontsize=fontsize,
                       arrowprops={"arrowstyle": "-", "color": color, "linewidth": 0.7,
                                   "shrinkA": 2, "shrinkB": 3}, **kw)


def caption(fig, text: str, y: float = -0.02, width: int | None = None) -> None:
    """A muted note under the figure, wrapped to the figure's width."""
    import textwrap
    width = width or int(fig.get_figwidth() * 17.5)
    fig.text(0.5, y, textwrap.fill(text, width), ha="center", va="top", fontsize=7.2,
             color=MUTED)


#: Where a label may go around its anchor: (dx, dy) in points, ha, va. Near spots first;
#: the far ones get a leader line.
_SPOTS = [((0, 3), "center", "bottom"), ((4, 0), "left", "center"),
          ((-4, 0), "right", "center"), ((0, -3), "center", "top"),
          ((3, 3), "left", "bottom"), ((-3, 3), "right", "bottom"),
          ((3, -3), "left", "top"), ((-3, -3), "right", "top")]
_FAR = [((dx * 5, dy * 5), ha, va) for (dx, dy), ha, va in _SPOTS]


def place_labels(ax, items, obstacles=(), *, fontsize=6.6, color=INK_SECONDARY, far=True,
                 pad_px=1.5):
    """Put each label (x, y, text) at the free spot around (x, y) that touches the
    fewest lines, other labels and the axes edge. ``obstacles`` adds (N, 2) arrays of
    data points (e.g. contour outlines) to the lines already drawn on ``ax``."""
    fig = ax.figure
    renderer = fig.canvas.get_renderer()
    pts = [ln.get_xydata() for ln in ax.lines if len(ln.get_xydata()) > 1]
    pts += [np.asarray(o) for o in obstacles]
    xy = ax.transData.transform(np.vstack(pts)) if pts else np.zeros((0, 2))
    ok = np.all(np.isfinite(xy), axis=1)
    xy = xy[ok]
    axbox = ax.get_window_extent(renderer)
    # boxes of labels already placed on these axes, also by earlier calls
    placed = ax.__dict__.setdefault("_placed_label_boxes", [])
    out = []
    spots = _SPOTS + (_FAR if far else [])
    for x, y, text in items:
        best = None
        for k, (off, ha, va) in enumerate(spots):
            t = ax.annotate(text, (x, y), xytext=off, textcoords="offset points", ha=ha,
                            va=va, fontsize=fontsize, color=color, zorder=8)
            bb = t.get_window_extent(renderer).expanded(1.0, 1.0)
            x0, y0, x1, y1 = bb.x0 - pad_px, bb.y0 - pad_px, bb.x1 + pad_px, bb.y1 + pad_px
            hits = np.count_nonzero((xy[:, 0] > x0) & (xy[:, 0] < x1) & (xy[:, 1] > y0)
                                    & (xy[:, 1] < y1))
            clash = sum(1 for b in placed if not (x1 < b[0] or x0 > b[2] or y1 < b[1]
                                                  or y0 > b[3]))
            outside = (x0 < axbox.x0) or (x1 > axbox.x1) or (y0 < axbox.y0) or (y1 > axbox.y1)
            score = hits + 1000 * clash + 500 * outside + 0.01 * k + (3 if k >= 8 else 0)
            t.remove()
            if best is None or score < best[0]:
                best = (score, off, ha, va, (x0, y0, x1, y1), k)
        score, off, ha, va, box, k = best
        kw = {}
        if k >= 8:
            kw["arrowprops"] = dict(arrowstyle="-", color=color, lw=0.6, shrinkA=0, shrinkB=2)
        t = ax.annotate(text, (x, y), xytext=off, textcoords="offset points", ha=ha, va=va,
                        fontsize=fontsize, color=color, zorder=8, **kw)
        placed.append(box)
        out.append((text, score))
    return out


def save(fig, path_stem, *, formats=("png", "svg")) -> list:
    written = []
    for fmt in formats:
        out = f"{path_stem}.{fmt}"
        fig.savefig(out, format=fmt)
        written.append(out)
    plt.close(fig)
    return written
