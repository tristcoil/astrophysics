"""Shared matplotlib styling: the atlas's palette and chrome, with one ramp per quantity.

Colour follows the quantity in every Q9 map, always from light (little) to dark (much):

* temperature -> heat (yellow to dark red); density -> blue; dust -> violet;
  ionization ([O III]/H beta) -> green; oxygen discrepancy -> magenta.

In charts, colour follows the thermometer: [N II] -> orange, [S III] -> blue, [O III] -> aqua,
recombination (He I, hydrogen) -> violet, always also named in words. Published numbers -> grey.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import matplotlib as mpl  # noqa: E402

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, to_rgb  # noqa: E402

BLUE, ORANGE, AQUA, VIOLET = "#2a78d6", "#eb6834", "#1baf7a", "#4a3aa7"
LILAC = "#9085e9"
SURFACE, INK, INK_SECONDARY, MUTED = "#fcfcfb", "#0b0b0b", "#52514e", "#898781"
GRID, AXIS, WASH = "#e1e0d9", "#c3c2b7", "#e9e8e3"
MISSING = "#dedcd5"                        #: where a map has no value

THERMOMETER = {"T[N II]": ORANGE, "T[S III]": BLUE, "T[O III]": AQUA, "T(He I)": VIOLET,
               "T(Paschen jump)": LILAC}

RAMPS = {
    "temperature": ["#fff3c4", "#fdd98a", "#fbb45c", "#f1853f", "#d9552f", "#a92d24", "#6d1420"],
    "density": ["#eef4fc", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#0d366b"],
    "dust": ["#f4f1fd", "#ddd6f8", "#bdb1f0", "#988ae4", "#7463cf", "#5442a9", "#33246f"],
    "ionization": ["#eefaf4", "#c9efdd", "#93dcbd", "#55c398", "#1fa274", "#0f7753", "#084a34"],
    "discrepancy": ["#fdf0f5", "#f9d0e0", "#f1a3c2", "#e272a1", "#c74682", "#982863", "#5f153d"],
    "difference": ["#184f95", "#3987e5", "#9ec5f4", "#efeeea", "#f5b59c", "#d95926", "#8a2f10"],
    "ink": ["#fcfcfb", "#0b0b0b"],
}


def ramp(name: str):
    """A one-hue colour scale, light to dark; pixels without a value are pale grey."""
    cmap = LinearSegmentedColormap.from_list(name, RAMPS[name], N=512)
    cmap.set_bad(MISSING)
    return cmap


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
        "legend.frameon": False, "legend.fontsize": 7.5, "lines.linewidth": 1.6,
        "lines.markersize": 4, "text.color": INK, "figure.titlesize": 12,
        "figure.titleweight": "bold", "mathtext.default": "regular",
        "svg.fonttype": "none", "svg.hashsalt": "q9-nebula-temperatures",
        "image.origin": "lower", "image.interpolation": "nearest",
    })


def lighten(color, amount: float) -> tuple:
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


def show_map(ax, image, kind: str, lo: float, hi: float, extent, *, label: str = "", log=False,
             bar=True, ticks=None, shrink=0.92):
    """One map with its own scale below it; ``extent`` = (east edge, west, south, north)."""
    norm = mpl.colors.LogNorm(lo, hi, clip=False) if log else mpl.colors.Normalize(lo, hi)
    im = ax.imshow(np.ma.masked_invalid(image), cmap=ramp(kind), norm=norm, extent=extent,
                   aspect="equal")
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    if bar:
        cb = ax.figure.colorbar(im, ax=ax, orientation="horizontal", fraction=0.045, pad=0.025,
                                shrink=shrink, extend="both")
        cb.outline.set_visible(False)
        if ticks is not None:
            cb.set_ticks(ticks)
            cb.set_ticklabels([f"{t:,.0f}" if t >= 10 else f"{t:g}" for t in ticks])
        cb.ax.minorticks_off()
        cb.ax.tick_params(length=0, labelsize=7.5, colors=INK_SECONDARY, pad=3)
        cb.set_label(label, fontsize=8, color=INK_SECONDARY, labelpad=3)
    return im


def scale_bar(ax, arcsec: float, text: str, *, color="white", at=(0.05, 0.06)) -> None:
    """A length scale in axis fractions, for maps drawn in arcseconds."""
    x0, x1 = ax.get_xlim()
    width = arcsec / abs(x1 - x0)
    ax.plot([at[0], at[0] + width], [at[1]] * 2, color=color, lw=1.6, transform=ax.transAxes,
            solid_capstyle="butt", path_effects=halo(2.6, "#00000055") if color == "white" else None)
    ax.text(at[0] + width / 2, at[1] + 0.018, text, color=color, fontsize=7, ha="center",
            va="bottom", transform=ax.transAxes)


def save(fig, path_stem, *, formats=("png",), dpi=None) -> list:
    written = []
    for fmt in formats:
        out = f"{path_stem}.{fmt}"
        # No date stamp, and fixed SVG ids (svg.hashsalt): a rerun gives identical files.
        fig.savefig(out, format=fmt, dpi=dpi, metadata={"Date": None} if fmt == "svg" else None)
        written.append(out)
    plt.close(fig)
    return written


# --- True colour ---------------------------------------------------------------------------------

def _lobe(w, mu, s1, s2):
    return np.exp(-0.5 * ((w - mu) * np.where(w < mu, s1, s2)) ** 2)


def cie_xyz(wave):
    """CIE 1931 2-degree colour-matching functions; analytic fits of Wyman, Sloan & Shirley
    (2013, J. Computer Graphics Techniques 2, 1). ``wave`` in Angstrom."""
    w = np.asarray(wave, float) / 10.0
    x = (1.056 * _lobe(w, 599.8, 0.0264, 0.0323) + 0.362 * _lobe(w, 442.0, 0.0624, 0.0374)
         - 0.065 * _lobe(w, 501.1, 0.0490, 0.0382))
    y = 0.821 * _lobe(w, 568.8, 0.0213, 0.0247) + 0.286 * _lobe(w, 530.9, 0.0613, 0.0322)
    z = 1.217 * _lobe(w, 437.0, 0.0845, 0.0278) + 0.681 * _lobe(w, 459.0, 0.0385, 0.0725)
    return np.stack([x, y, z])


XYZ_TO_SRGB = np.array([[3.2406, -1.5372, -0.4986], [-0.9689, 1.8758, 0.0415],
                        [0.0557, -0.2040, 1.0570]])


def srgb(xyz, white: float, stretch: float = 1.0) -> np.ndarray:
    """Screen colours [..., 3] of CIE tristimulus values [3, ...]; ``white`` is the luminance Y
    shown as full brightness.

    The brightness is compressed (asinh, strength ``stretch``) with the hue kept. Colours purer
    than a screen can show are mixed with just enough grey of the same brightness.
    """
    xyz = np.moveaxis(np.asarray(xyz, float), 0, -1)
    y = np.clip(xyz[..., 1:2], 1e-30, None)
    target = np.arcsinh(stretch * y / white) / np.arcsinh(stretch)
    rgb = (xyz / y) @ XYZ_TO_SRGB.T                       # colour at luminance 1
    low = rgb.min(-1, keepdims=True)
    share = np.where(low < 0, -low / (1 - low + 1e-12), 0.0)   # grey needed to lift the minimum
    rgb = rgb * (1 - share) + share
    out = rgb * np.clip(target, 0, None)
    top = out.max(-1, keepdims=True)                      # too bright: towards white
    over = np.clip(target, 0, 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        k = np.where(top > 1, np.clip((1 - over) / (top - over + 1e-12), 0, 1), 1.0)
    out = np.clip(over + k * (out - over), 0, 1)
    return np.where(out <= 0.0031308, 12.92 * out, 1.055 * out ** (1 / 2.4) - 0.055)
