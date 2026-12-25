"""Shared matplotlib styling: the atlas's validated palette and chrome.

Colour follows the entity in every B7 figure:

* Balmer (hydrogen) lines -> blue; metal lines (Ca, Mg, Na) -> orange; helium -> violet;
  molecules (TiO) -> aqua, always named in words;
* galaxies: star-forming -> blue; accreting black holes (Seyferts) -> orange; LINER-like ->
  violet; composite -> aqua, always named in words;
* our own measurements -> ink black; published numbers -> muted grey;
* absorption features are labelled in ink, the Earth's atmosphere in grey.

Blue, orange, violet and aqua pass the dataviz validator for every pair on the light surface.
"""

from __future__ import annotations

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import to_rgb  # noqa: E402

BLUE = "#2a78d6"
ORANGE = "#eb6834"
AQUA = "#1baf7a"
VIOLET = "#4a3aa7"
LILAC = "#9085e9"                          #: a lighter step of the violet, for neutral helium

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_SECONDARY = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
WASH = "#e9e8e3"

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
        "svg.fonttype": "none", "svg.hashsalt": "b7-reading-starlight",
        "image.origin": "lower",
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


def caption(fig, text: str, y: float = -0.02) -> None:
    fig.text(0.5, y, text, ha="center", va="top", fontsize=7.2, color=MUTED, wrap=True)


def seq_blue():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("seq_blue", SEQ_BLUE)


def save(fig, path_stem, *, formats=("png", "svg")) -> list:
    written = []
    for fmt in formats:
        out = f"{path_stem}.{fmt}"
        # No date stamp, and fixed SVG ids (svg.hashsalt): a rerun gives identical files.
        fig.savefig(out, format=fmt, metadata={"Date": None} if fmt == "svg" else None)
        written.append(out)
    plt.close(fig)
    return written


# --- What a spectrum looks like to the eye -------------------------------------------------------

def _lobe(w, mu, s1, s2):
    t = (w - mu) * np.where(w < mu, s1, s2)
    return np.exp(-0.5 * t * t)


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


def true_colour(wave, flux, *, value: float = 1.0):
    """sRGB colour of a spectrum F_lambda, scaled so that its brightest channel is ``value``."""
    ok = np.isfinite(flux) & (wave > 3800) & (wave < 7600)
    w, f = wave[ok], np.asarray(flux)[ok]
    xyz = np.trapezoid(cie_xyz(w) * f, w, axis=1)
    rgb = XYZ_TO_SRGB @ xyz
    rgb = np.clip(rgb, 0, None)
    rgb = rgb / rgb.max() * value
    return tuple(np.where(rgb <= 0.0031308, 12.92 * rgb, 1.055 * rgb ** (1 / 2.4) - 0.055))


def spectral_rgb(wave):
    """An sRGB colour for each wavelength (A): the hue of pure light, for pictures of spectra.

    Pure spectral colours lie outside what a screen can show; negative channels are set to
    zero. The hue is held fixed outside 4200-6450 A, and fades toward the ends of vision.
    """
    w = np.asarray(wave, float)
    ramp = np.arange(3600.0, 7801.0, 10.0)
    c = np.clip((XYZ_TO_SRGB @ cie_xyz(np.clip(ramp, 4200.0, 6450.0))).T, 0.0, None)
    c = c / c.max(axis=1, keepdims=True)
    from scipy.ndimage import gaussian_filter1d
    c = gaussian_filter1d(c, 5.0, axis=0, mode="nearest")          # soften the corners of the ramp
    rgb = np.stack([np.interp(w, ramp, c[:, k]) for k in range(3)], axis=1)
    rgb = rgb * np.interp(w, [3700, 4250, 6350, 7500], [0.40, 1.0, 1.0, 0.36])[:, None]
    return np.where(rgb <= 0.0031308, 12.92 * rgb, 1.055 * np.clip(rgb, 0, None) ** (1 / 2.4) - 0.055)
