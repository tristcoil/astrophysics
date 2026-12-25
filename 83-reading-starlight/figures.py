"""Every figure of the project. Numbers come from results.json and the cached products.

    python figures.py            # all of them
    python figures.py 1 4        # some of them
"""

from __future__ import annotations

import json
import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import plotstyle as P  # noqa: E402  (first: selects the Agg backend)
import matplotlib.pyplot as plt  # noqa: E402

import blind as B  # noqa: E402
import bpt  # noqa: E402
import config as C  # noqa: E402
import emission as G  # noqa: E402
import library as L  # noqa: E402
import quasars as Q  # noqa: E402
import redshift as Z  # noqa: E402
import saha  # noqa: E402
import spectra as S  # noqa: E402
import stars as St  # noqa: E402
import templates as T  # noqa: E402

LAM = St.LAM
INK, INK2, MUTED = P.INK, P.INK_SECONDARY, P.MUTED


@lru_cache(maxsize=1)
def results() -> dict:
    return json.loads(C.RESULTS_PATH.read_text())


@lru_cache(maxsize=1)
def library():
    """(line table, flux) of MaStar."""
    return St.line_table(), L.load()[1]


def temperature_axis(ax, hot: float, cool: float, ticks=(40_000, 30_000, 20_000, 15_000, 10_000, 8_000, 6_000,
                                                         5_000, 4_000, 3_000), axis: str = "x"):
    """A log temperature axis, hot stars on the left (or top) as astronomers draw it."""
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    ax.set(**{f"{axis}scale": "log"})
    (ax.set_xlim if axis == "x" else ax.set_ylim)(hot, cool)
    a = ax.xaxis if axis == "x" else ax.yaxis
    a.set_major_locator(FixedLocator([v for v in ticks if min(hot, cool) <= v <= max(hot, cool)]))
    a.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    a.set_minor_locator(NullLocator())


CLASS_EDGES = (("O", 31_400, 50_000), ("B", 9_850, 31_400), ("A", 7_300, 9_850), ("F", 5_980, 7_300),
               ("G", 5_310, 5_980), ("K", 3_890, 5_310), ("M", 2_400, 3_890))


# --- 1. The poster --------------------------------------------------------------------------------

#: label, wavelength (vacuum), role
FEATURES = (("Ca II K", 3934.8, "metal"), ("Ca II H", 3970.0, "metal"), ("H\u03b4", 4102.9, "H"),
            ("Ca I", 4227.9, "metal"), ("H\u03b3", 4341.7, "H"), ("He I", 4472.7, "He"),
            ("He II", 4687.0, "He"), ("H\u03b2", 4862.7, "H"), ("Mg b", 5176.7, "metal"),
            ("Na D", 5894.6, "metal"), ("H\u03b1", 6564.6, "H"))
ROLE = {"H": P.BLUE, "metal": P.ORANGE, "He": P.VIOLET, "TiO": P.AQUA}


def figure_1():
    t, flux = library()
    st = St.class_stacks(t, flux)
    fig, ax = plt.subplots(figsize=(11.5, 13.2))
    lo, hi, step = 3720.0, 7480.0, 1.12
    m = (LAM > lo) & (LAM < hi)
    x = LAM[m]
    rgb = P.spectral_rgb(np.linspace(lo, hi, 1800))              # an even axis, unlike the log grid of x
    n = len(st)
    for k, (name, s) in enumerate(st.items()):
        y = s["flux"][m]
        y = y / np.nanmax(S.gaussian_smooth(np.nan_to_num(y), 2)) * 0.96
        base = (n - 1 - k) * step
        from matplotlib.patches import Polygon
        im = ax.imshow(rgb[None], extent=(lo, hi, base, base + 1.1), aspect="auto", origin="lower",
                       interpolation="bilinear", zorder=1)
        poly = Polygon(np.vstack([[lo, base], np.stack([x, base + np.nan_to_num(y)], 1), [hi, base]]),
                       closed=True, transform=ax.transData)
        im.set_clip_path(poly)
        ax.plot(x, base + y, color=INK, lw=0.6, zorder=3)
        ax.plot([lo, hi], [base, base], color=P.AXIS, lw=0.6, zorder=2)
        ax.text(lo - 45, base + 0.44, name.replace("-", "\u2013"), ha="right", va="center", fontsize=13,
                fontweight="bold", color=INK)
        ax.text(lo - 45, base + 0.17, f"{s['teff']:,.0f} K", ha="right", va="center", fontsize=8, color=INK2)
        c = P.true_colour(LAM, s["flux"])
        ax.scatter([hi + 95], [base + 0.42], s=430, color=[c], edgecolor=P.AXIS, linewidth=0.8, clip_on=False, zorder=5)
        ax.text(hi + 95, base + 0.1, f"{s['n']} stars", ha="center", va="center", fontsize=7, color=MUTED)
    top = n * step - 0.02
    for name, w, role in FEATURES:
        ax.plot([w, w], [0, top + 0.02], color=ROLE[role], lw=0.7, ls=(0, (1.5, 2.5)), zorder=4, alpha=0.9)
        dx = {"Ca II K": -22, "Ca II H": 16}.get(name, 0)
        ax.text(w + dx, top + 0.13, name, rotation=60, ha="left", va="bottom", fontsize=8.5, color=INK,
                rotation_mode="anchor")
        ax.plot([w], [top + 0.05], marker="v", ms=4, color=ROLE[role], clip_on=False, zorder=6)
    for a, b in ((4954, 5170), (5448, 5600), (5847, 6060), (6158, 6390), (6651, 6870), (7053, 7270)):
        ax.plot([a, b], [step * 2 + 1.02 + 0.03, step * 2 + 1.02 + 0.03], color=P.AQUA, lw=2.6, solid_capstyle="butt",
                zorder=6)
    ax.annotate("bands of titanium oxide (TiO)", (6260, step * 2 + 1.05), (6260, step * 2 + 1.12), ha="center",
                va="bottom", fontsize=8, color=INK, path_effects=P.halo(2.5), zorder=8)
    ax.set_xlim(lo, hi)
    ax.set_ylim(-0.05, top)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.grid(False)
    ax.set_xlabel("wavelength (\u00c5, in vacuum)")
    from matplotlib.lines import Line2D
    hd = [Line2D([], [], color=c, lw=1.6, ls=(0, (1.5, 1.2)), label=la) for la, c in
          (("hydrogen", P.BLUE), ("helium", P.VIOLET), ("metals", P.ORANGE))]
    ax.legend(handles=hd, loc="upper right", bbox_to_anchor=(1.0, 1.075), ncols=3, fontsize=9)
    fig.text(0.02, 0.985, "What temperature does to a star's light", fontsize=17, fontweight="bold", va="top")
    fig.text(0.02, 0.963, "Median spectra of 14 kinds of main-sequence star. The gas is much the same in all of them; "
             "the temperature is not.\nDiscs on the right: the colour such light would have to the eye.",
             fontsize=9.5, color=INK2, va="top", linespacing=1.4)
    P.caption(fig, "MaStar spectra (SDSS DR17), corrected for interstellar dust; each row scaled to its own maximum in "
              "this range. The colours under the curves are only a guide to wavelength.\nO stars: temperature from "
              "the helium lines, M dwarfs from the TiO bands (the catalogue's values fail there). A trace of dust reddening is left in the O stars.", y=0.032)
    fig.subplots_adjust(left=0.1, right=0.93, top=0.885, bottom=0.092)
    return P.save(fig, C.FIGURE_DIR / "fig1_stellar_sequence")


# --- 2. The sequence as an image ---------------------------------------------------------------------

def sequence_image(n_rows: int, lam):
    """The stars in order of temperature, 40,000 to 3,000 K, on the wavelengths ``lam``.

    Returns (temperature, half width in ln T, spectrum / upper envelope, envelope), one row each.
    The envelope is taken from the smoothed row, so that noisier rows do not come out darker.
    """
    t, flux = library()
    teff, rows, width = St.temperature_image(t, flux, n_rows=n_rows, t_hot=40_000, t_cool=3_000)
    d, env = np.full((n_rows, len(lam)), np.nan), np.zeros((n_rows, len(lam)))
    near = (LAM > lam[0] - 20) & (LAM < lam[-1] + 20)
    y = np.full((n_rows, near.sum()), np.nan)
    for i, r in enumerate(rows):
        g = np.isfinite(r)
        e = St.upper_envelope(S.gaussian_smooth(np.interp(LAM, LAM[g], r[g]), 4), 401, 90)
        y[i], env[i] = (r / e)[near], np.interp(lam, LAM, e)
    for j in range(y.shape[1]):                                   # mend odd missing pixels from the rows around
        g = np.flatnonzero(np.isfinite(y[:, j]))
        if 0 < len(g) < n_rows:
            y[:, j] = np.interp(np.arange(n_rows), g, y[g, j])
    d = np.array([np.interp(lam, LAM[near], np.nan_to_num(r, nan=1.0)) for r in y])
    return teff, width, d, env


def figure_2():
    lo, hi = 3830.0, 7200.0
    lam_even = np.linspace(lo, hi, 2600)                           # linear wavelength axis
    teff, _, d, _ = sequence_image(420, lam_even)
    d = d / np.percentile(d, 80, axis=1, keepdims=True)            # one brightness of continuum for all rows
    shade = np.clip((d - 0.12) / 0.88, 0, 1.05) ** 1.35
    img = np.clip(P.spectral_rgb(lam_even)[None] * shade[..., None], 0, 1)
    fig = plt.figure(figsize=(13, 8.4), facecolor="#0d0d0c")
    ax = fig.add_axes([0.085, 0.115, 0.895, 0.70], facecolor="none")
    ax.imshow(img, extent=(lo, hi, len(d), 0), aspect="auto", origin="upper", interpolation="bilinear")
    ax.set_autoscale_on(False)
    light, dim = "#f3f2ee", "#a9a79e"
    lt = np.log(teff)
    pos = lambda v: np.interp(-np.log(v), -lt, np.arange(len(lt)))                      # noqa: E731
    ticks = [40_000, 30_000, 20_000, 15_000, 10_000, 8_000, 7_000, 6_000, 5_000, 4_000, 3_500, 3_000]
    ax.set_yticks([pos(v) for v in ticks], [f"{v:,}" for v in ticks])
    ax.set_xticks(np.arange(4000, 7200, 500))
    ax.tick_params(colors=dim, labelcolor=light, labelsize=9)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.grid(False)
    ax.set_xlabel("wavelength (\u00c5)", color=light, fontsize=10)
    for name, cool, hot in CLASS_EDGES:
        a, b = pos(min(hot, 40_000)), pos(max(cool, 3_000))
        ax.text(-0.062, 1 - 0.5 * (a + b) / len(lt), name, transform=ax.transAxes, color=light, fontsize=17,
                fontweight="bold", ha="center", va="center")
        ax.plot([-0.076, -0.050], [1 - b / len(lt)] * 2, transform=ax.transAxes, color="#4a4945", lw=0.8, clip_on=False)
    labels = (("Ca II K", 3934.8), ("Ca II H", 3970.0), ("H\u03b4", 4102.9), ("CH", 4305.0), ("H\u03b3", 4341.7),
              ("He I", 4472.7), ("He II", 4687.0), ("H\u03b2", 4862.7), ("Mg b", 5176.0), ("MgH, TiO", 5210.0),
              ("He I", 5877.2), ("Na D", 5894.6), ("TiO", 6190.0), ("H\u03b1", 6564.6), ("TiO", 6700.0), ("TiO", 7075.0))
    shift = {"Ca II K": -12, "Ca II H": 12, "CH": -14, "H\u03b3": 14, "Mg b": -8, "MgH, TiO": 26}
    for k, (n, w) in enumerate(labels):
        dx = shift.get(n, 0) + (-16 if w == 5877.2 else 16 if n == "Na D" else 0)
        ax.plot([w, w + dx], [-2, -9], color=dim, lw=0.7, clip_on=False)
        ax.text(w + dx, -11, n, rotation=60, rotation_mode="anchor", ha="left", va="bottom", fontsize=9, color=light)
    fig.text(0.02, 0.965, "The stars, sorted by temperature", fontsize=18, fontweight="bold", color=light, va="top")
    fig.text(0.02, 0.918, "Each of the 420 rows is the median of real star spectra of one temperature, from 40,000 K (top) to "
             "3,000 K (bottom). Dark = light missing.", fontsize=10.5, color=dim, va="top")
    fig.text(0.02, 0.012, "MaStar (SDSS DR17), main-sequence stars; rows evenly spaced in log T; colour = wavelength. "
             "The hydrogen lines are widest near 8,500 K.\nThe Na D lines of the hottest stars, and the faint lines at "
             "4,430, 5,780 and 6,284 \u00c5, belong to the gas and dust between the stars (figure 6).", fontsize=8, color=dim, linespacing=1.45)
    out = []
    for fmt in ("png",):                                           # an image: SVG would only wrap the bitmap
        f = C.FIGURE_DIR / f"fig2_sequence_image.{fmt}"
        fig.savefig(f, facecolor=fig.get_facecolor(), dpi=170, bbox_inches=None)
        out.append(str(f))
    plt.close(fig)
    return out


# --- 3. Line strength against temperature: measured, and from two equations ------------------------------

#: name in the line table, label, role, temperatures between which the window measures THIS line
#: (outside, neighbours take over: iron near He I in cool stars, TiO near H-beta in M dwarfs)
DIAGRAM = (("HeII 4542", "He II", "He", 25_000, 5e4), ("HeI 4471", "He I", "He", 10_500, 5e4),
           ("Hbeta", "H\u03b2", "H", 4_600, 5e4), ("Ca II K", "Ca II K", "metal", 2e3, 5e4),
           ("Na D", "Na D", "metal", 2e3, 5e4), ("TiO", "TiO", "TiO", 2e3, 5_600))


def sequence_stars():
    """Main-sequence stars for the line diagrams: (mask, temperature). Cool ones: near-solar metals."""
    t, _ = library()
    teff = St.corrected_temperature(t)
    ok = St.clean(t, min_s2n=30.0) | t.index.isin(St.o_stars(t).index)
    ok &= np.isfinite(teff) & ~((teff > 3_700) & (teff < 7_500) & (np.abs(t.feh.to_numpy() + 0.05) > 0.35))
    return ok, teff


def line_medians(name: str, centres, n_min: int = 14):
    """Running median of a line against log T: (median, 16%, 84%, n). Windows widen where stars are few."""
    t, _ = library()
    ok, teff = sequence_stars()
    y = 1.0 - t.TiO5.to_numpy() if name == "TiO" else t[name].to_numpy()
    ok = ok & np.isfinite(y)
    x, y = np.log(teff[ok]), y[ok]
    out = np.full((len(centres), 4), np.nan)
    for i, c in enumerate(np.log(centres)):
        for half in (0.03, 0.045, 0.07, 0.1, 0.13):
            v = y[np.abs(x - c) < half]
            if len(v) >= n_min:
                break
        if len(v) >= 4:
            out[i] = [*np.percentile(v, [50, 16, 84]), len(v)]
    return out


def model_curve(name: str, temps, physics: str = "full", whole: bool = False):
    """The same line from the model atmosphere of saha.py: in our windows, or the ``whole`` line."""
    if name == "TiO":
        out = []
        for x in temps:
            a = saha.atmosphere(float(x), float(saha.main_sequence_logg(x)))
            i = int(np.argmin(np.abs(a["tau"] - 0.1)))
            out.append(float(saha.tio_fraction(a["T"], a["p"])[i]))
        return np.array(out)
    key = {"HeII 4542": "He II 4542", "HeI 4471": "He I 4471"}.get(name, name)
    f = saha.line_strength if whole else saha.index_strength
    return np.array([f(key, float(x), float(saha.main_sequence_logg(x)), physics) for x in temps])


def figure_3():
    hot, cool = 41_000, 2_950
    centres = np.geomspace(cool + 60, 37_500, 110)
    temps = np.geomspace(3_000, 41_000, 90)
    ok, teff = sequence_stars()
    fig, axes = plt.subplots(2, 1, figsize=(10.5, 8.6), sharex=True, gridspec_kw={"hspace": 0.2})
    place = {"HeII 4542": 36_800, "HeI 4471": 19_000, "Hbeta": 8_800, "Ca II K": 4_900, "Na D": 4_000, "TiO": 3_110}
    for name, label, role, t0, t1 in DIAGRAM:
        c = ROLE[role]
        m = line_medians(name, centres)
        use = np.isfinite(m[:, 0]) & (centres > t0) & (centres < t1)
        own = use & ((centres < 11_000) if role == "metal" else use)
        top = np.nanmax(m[own, 0])
        axes[0].fill_between(centres[own], m[own, 1] / top, m[own, 2] / top, color=P.lighten(c, 0.82), lw=0, zorder=1)
        axes[0].plot(centres[own], m[own, 0] / top, color=c, lw=2, zorder=3)
        if role == "metal":                                       # hot stars: gas between the stars
            q = use & (centres >= 10_700)
            axes[0].plot(centres[q], m[q, 0] / top, color=P.lighten(c, 0.25), lw=1.3, ls=(0, (1.5, 1.5)), zorder=2)
        y = model_curve(name, temps)
        axes[1].plot(temps, y / y.max(), color=c, lw=2, zorder=3)
        for ax in axes:
            ax.text(place[name], 1.06, label, color=INK, fontsize=9.5, ha="center", fontweight="bold",
                    path_effects=P.halo(2.5), zorder=6)
    n = int((ok & (teff > cool) & (teff < hot)).sum())
    for ax, title in zip(axes, (f"Measured: {round(n, -2):,} stars of the main sequence",
                                "Calculated: Saha's and Boltzmann's equations in a model atmosphere")):
        ax.set_ylim(0, 1.2)
        ax.set_yticks([0, 0.5, 1.0], ["0", "half", "max"])
        ax.set_ylabel("line strength / its own maximum")
        ax.set_title(title)
        for _, _, h0 in CLASS_EDGES[1:]:
            ax.axvline(h0, color=P.GRID, lw=0.8, zorder=0)
        ax.grid(False)
    temperature_axis(axes[1], hot, cool)
    axes[1].set_xlabel("surface temperature (K)")
    for name, c0, h0 in CLASS_EDGES:
        x = np.sqrt(max(c0, cool) * min(h0, hot))
        axes[0].text(x, -0.105, name, ha="center", va="center", fontsize=13, fontweight="bold", color=INK2, clip_on=False)
    P.annotate(axes[0], "sodium and calcium in hot stars:\nnot the stars' own (figure 6)", (21_500, 0.125), (23_600, 0.6),
               ha="center")
    fig.suptitle("Every line has its temperature", x=0.125, y=0.955, ha="left")
    P.caption(fig, "Top: running medians and 16\u201384% bands; each line drawn only where its window measures it and not a "
              "neighbour; stars of 3,700\u20137,500 K with near-solar metals.\nBottom: a MODEL (grey LTE atmosphere, solar "
              "composition) measured in the same windows; TiO: share of titanium bound in the molecule. Helium violet, "
              "hydrogen blue, metals orange, molecule green.", y=0.035)
    return P.save(fig, C.FIGURE_DIR / "fig3_every_line_its_temperature")


# --- 4. Why lines come and go --------------------------------------------------------------------------------

def figure_4():
    t, _ = library()
    ok, teff = sequence_stars()
    fig = plt.figure(figsize=(12.5, 7.6))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.55, 1, 1], height_ratios=[1.6, 1], hspace=0.32, wspace=0.27,
                          left=0.06, right=0.985, top=0.86, bottom=0.12)
    a, fog = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0])
    small = [fig.add_subplot(gs[i, j]) for i, j in ((0, 1), (0, 2), (1, 1), (1, 2))]
    dots = P.lighten(MUTED, 0.35)
    never = dict(color=P.ORANGE, lw=2.2, ls=(0, (2.2, 2.2)), zorder=5)
    temps = np.geomspace(5_600, 21_000, 60)
    full = model_curve("Hbeta", temps)
    nofog = model_curve("Hbeta", temps, "no hydrogen fog")
    k = ok & (teff > 5_600) & (teff < 21_000)
    a.scatter(teff[k], t.Hbeta[k], s=6, color=dots, lw=0, zorder=1)
    a.plot(temps, full, color=P.BLUE, lw=2.4, zorder=4)
    kept = model_curve("Hbeta", temps, "never ionised")
    a.plot(temps, kept, **never)
    a.plot(temps, nofog, color=P.VIOLET, lw=2, ls=(0, (6, 2)), zorder=4)
    ticks = (20_000, 15_000, 12_000, 10_000, 8_000, 7_000, 6_000)
    temperature_axis(a, 21_000, 5_600, ticks)
    a.set_ylim(0, 24)
    a.set_ylabel("H\u03b2 equivalent width (\u00c5)")
    a.set_title("H\u03b2: hydrogen becomes its own fog")
    P.annotate(a, f"without ionisation:\nthe same within {100 * np.max(np.abs(kept / full - 1)):.0f}%", (12_600, float(np.interp(12_600, temps, full))), (14_600, 1.3),
               color=INK, fontsize=8, ha="center")
    P.annotate(a, "without hydrogen's\npart of the fog", (13_800, float(np.interp(13_800, temps, nofog))), (17_300, 19.2),
               color=INK, fontsize=8, ha="center")
    # the fog
    tt = np.geomspace(5_600, 21_000, 90)
    sh = [saha.fog_share(float(x), float(saha.main_sequence_logg(x))) for x in tt]
    hm, hi = np.array([s["H-"] for s in sh]), np.array([s["H I"] for s in sh])
    fog.fill_between(tt, 0, hm, color=P.lighten(MUTED, 0.5), lw=0)
    fog.fill_between(tt, hm, hm + hi, color=P.lighten(P.VIOLET, 0.55), lw=0)
    fog.fill_between(tt, hm + hi, 1, color=P.lighten(P.AQUA, 0.45), lw=0)
    for y in (hm, hm + hi):
        fog.plot(tt, y, color=P.SURFACE, lw=1.5)
    fog.text(6_500, 0.42, "H\u207b ions", ha="center", fontsize=9)
    fog.text(13_800, 0.48, "hydrogen atoms", ha="center", fontsize=9)
    P.annotate(fog, "free electrons", (18_300, 0.975), (15_800, 0.83), color=INK, fontsize=8, ha="center")
    temperature_axis(fog, 21_000, 5_600, ticks)
    fog.set_ylim(0, 1)
    fog.set_yticks([0, 0.5, 1], ["0", "50%", "100%"])
    fog.set_ylabel("share of the fog")
    fog.set_xlabel("surface temperature (K)")
    fog.set_title("What the fog between the lines is made of")
    fog.grid(False)
    # each line for its own reason
    spec = (("Ca II K", (4_100, 12_500), 16, (12_000, 9_000, 7_000, 5_500, 4_500), "Ca II K: mostly, the fog thickens", False),
            ("Na D", (4_100, 9_500), 16, (9_000, 7_000, 6_000, 5_000, 4_500), "Na D: sodium is ionised", True),
            ("HeI 4471", (10_500, 37_000), 3.0, (30_000, 20_000, 15_000, 12_000), "He I 4471: helium is ionised", True),
            ("HeII 4542", (23_000, 41_500), 1.05, (40_000, 35_000, 30_000, 25_000), "He II 4542: needs O-star heat", True))
    for ax, (n, (c0, h0), ymax, tk, title, whole) in zip(small, spec):
        tt = np.geomspace(c0, h0, 44)
        y = t[n].to_numpy()
        kk = ok & (teff > c0) & (teff < h0)
        ax.scatter(teff[kk], y[kk], s=6 if n in ("Ca II K", "Na D") else 11, color=dots, lw=0, zorder=1)
        ax.plot(tt, model_curve(n, tt, whole=whole), color=P.BLUE, lw=2.2, zorder=4)
        ax.plot(tt, model_curve(n, tt, "never ionised", whole=whole), **never)
        if n == "Ca II K":
            ax.plot(tt, model_curve(n, tt, "the Sun's fog", whole=whole), color=P.AQUA, lw=2.2, ls=(0, (7, 1.8, 1.5, 1.8)), zorder=4)
        temperature_axis(ax, h0, c0, tk)
        ax.set_ylim(0, ymax)
        ax.set_title(title)
    for ax in (small[0], small[2]):
        ax.set_ylabel("equivalent width (\u00c5)")
    for ax in small[2:]:
        ax.set_xlabel("surface temperature (K)")
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], marker="o", ls="", ms=4, color=dots, label="real stars (MaStar)"),
                        Line2D([], [], color=P.BLUE, lw=2.4, label="model"),
                        Line2D([], [], color=P.ORANGE, lw=2.2, ls=(0, (2.2, 2.2)), label="without (further) ionisation of the element"),
                        Line2D([], [], color=P.VIOLET, lw=2, ls=(0, (6, 2)), label="without fog from hydrogen atoms"),
                        Line2D([], [], color=P.AQUA, lw=2.2, ls=(0, (7, 1.8, 1.5, 1.8)), label="with the Sun's thin fog")],
               loc="upper left", bbox_to_anchor=(0.052, 0.945), ncols=5, fontsize=8.5)
    fig.suptitle("Why lines come and go: switch off one cause at a time", x=0.06, y=0.985, ha="left")
    weak = results()["saha"]["hbeta_too_weak_by"]
    P.caption(fig, f"MODEL: grey LTE atmosphere, solar composition, main-sequence gravity; not fitted to the stars (its H\u03b2 is "
              f"{100 * weak:.0f}% too weak at the maximum). Fog = continuous opacity at H\u03b2, optical depth 0.3.\nModel lines are measured in the "
              "same windows as the stars (H\u03b2, Ca II) or as whole lines (Na, He), where the switched-off lines outgrow the window.",
              y=0.045)
    return P.save(fig, C.FIGURE_DIR / "fig4_why_lines_come_and_go")


# --- 5. Twelve O stars ---------------------------------------------------------------------------------------

def figure_5():
    t, flux = library()
    o = pd.read_csv(C.PROJECT_DIR / "tables" / "o_stars.csv")
    row = {m: i for i, m in enumerate(t.mangaid)}
    fig, ax = plt.subplots(figsize=(12, 9.2))
    lo, hi, step = 4372.0, 4735.0, 0.16
    m = (LAM > lo - 60) & (LAM < hi + 60)
    x = LAM[m]
    n = len(o)
    for k, s in enumerate(o.itertuples()):
        y = np.asarray(flux[row[s.mangaid]], float)[m]
        g = np.isfinite(y)
        y = np.interp(np.arange(len(y)), np.flatnonzero(g), y[g])
        c = np.polyval(np.polyfit(x[_continuum(x, y)], y[_continuum(x, y)], 3), x)
        v = (x > lo) & (x < hi)
        ax.plot(x[v], (y / c)[v] - 1 + (n - 1 - k) * step, color=INK, lw=0.9)
    top = (n - 1) * step + 0.10
    for name, w, half, col in (("He I 4388", 4389.2, 5, P.LILAC), ("diffuse band 4430", 4430.0, 17, P.AQUA), ("He I 4471", 4472.7, 5, P.LILAC),
                               ("He II 4542", 4542.9, 5, P.VIOLET), ("C III, N III, O II", 4645.0, 11, MUTED),
                               ("He II 4686", 4687.0, 5, P.VIOLET), ("He I 4713", 4714.5, 4, P.LILAC)):
        ax.axvspan(w - half, w + half, color=P.lighten(col, 0.84), lw=0, zorder=0)
        ax.text(w, top, name, rotation=40, rotation_mode="anchor", ha="left", va="bottom", fontsize=9, color=INK,
                fontweight="bold" if name in ("He I 4471", "He II 4542") else "normal")
    ax.set_xlim(lo, hi)
    ax.set_ylim(-0.2, top - 0.02)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.grid(False)
    ax.set_xlabel("wavelength (\u00c5)")
    cols = (1.02, 1.125, 1.285, 1.43)
    heads = ("our type\n(helium)", "published\ntype", "library's\ntemperature", "temperature\nof our type")
    for c, h in zip(cols, heads):
        ax.text(c, 1.035, h, transform=ax.transAxes, fontsize=8.5, color=INK2, va="bottom", linespacing=1.3)
    for k, s in enumerate(o.itertuples()):
        y = (n - 1 - k) * step
        pub = str(s.sp_type).replace("+O9.5V", " + O9.5V").replace("+B", " + B")
        pub = {"F7:": "F7: (1935)", "B": "B"}.get(pub, pub)
        cells = (s.subtype, pub, f"{s.teff:,.0f} K", f"{s.teff_type:,.0f} K")
        for q, (c, v) in enumerate(zip(cols, cells)):
            ax.text(c, y, v, transform=ax.get_yaxis_transform(), fontsize=9.5 if q == 0 else 8.5, va="center",
                    fontweight="bold" if q == 0 else "normal", color=INK if q != 2 else INK2)
        ax.text(-0.012, y, str(s.main_id).replace("  ", " "), transform=ax.get_yaxis_transform(), fontsize=8, ha="right",
                va="center", color=INK2)
    fig.subplots_adjust(left=0.135, right=0.68, top=0.82, bottom=0.10)
    fig.suptitle("Twelve O stars filed among the B stars", x=0.02, y=0.975, ha="left")
    fig.text(0.02, 0.94, "Hotter stars at the top: ionised helium (He II) gains on neutral helium (He I). Their ratio gives the type; "
             "the library's temperatures, fitted with model grids, miss it.", fontsize=9.5, color=INK2, va="top")
    P.caption(fig, "MaStar spectra divided by a smooth continuum, one step = 16%. Types: ours from EW(4471)/EW(4542) with the "
              "boundaries of Conti & Alschuler (1971) and Mathys (1988); published types from SIMBAD.", y=0.04)
    return P.save(fig, C.FIGURE_DIR / "fig5_o_stars")


def _continuum(x, y, n_iter: int = 6):
    """Pixels without lines: keep what lies above a falling cubic."""
    ok = np.ones(len(x), bool)
    for _ in range(n_iter):
        r = y / np.polyval(np.polyfit(x[ok], y[ok], 3), x) - 1
        s = np.std(r[ok])
        ok = (r > -0.8 * s) & (r < 3 * s)
    return ok


# --- 6. Lines that are not the star's --------------------------------------------------------------------------

def figure_6():
    t, flux = library()
    r = results()["interstellar"]
    k = St.interstellar_lines(t)["index"]
    av = t.av.to_numpy()[k]
    fig = plt.figure(figsize=(12.5, 8.2))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.75, 1], hspace=0.42, wspace=0.2, left=0.05, right=0.985, top=0.85, bottom=0.1)
    ax, vel, ews = fig.add_subplot(gs[:, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1])
    m = (LAM > 5740) & (LAM < 5930)
    x = LAM[m]
    side = ((x > 5762) & (x < 5776)) | ((x > 5815) & (x < 5862)) | ((x > 5908) & (x < 5925))
    bins = ((-9, 0.15), (0.15, 0.5), (0.5, 1.0), (1.0, 1.7), (1.7, 2.5), (2.5, 9))
    for q, (a, b) in enumerate(bins):
        i = k[(av >= a) & (av < b)]
        y = np.asarray(flux[i], float)[:, m]
        y = np.array([v / np.polyval(np.polyfit(x[side & np.isfinite(v)], v[side & np.isfinite(v)], 1), x) for v in y])
        ax.plot(x, St.nanmedian(y) - q * 0.115, color=INK, lw=1.3)
        tag = "dust A$_V$ < 0.15" if a < 0 else f"{a}\u2013{b}" if b < 9 else f"> {a}"
        ax.text(5743, 1.02 - q * 0.115, tag, fontsize=8.5, color=INK2, va="bottom")
        ax.text(5927, 1.02 - q * 0.115, f"{len(i)} stars", fontsize=8, color=MUTED, ha="right", va="bottom")
    for name, w, half, col in (("", 5782.1, 4.5, P.AQUA), ("diffuse bands\n5780, 5797", 5798.7, 3.0, P.AQUA),
                               ("He I 5876\n(the star)", 5877.2, 5.0, P.VIOLET), ("Na D\n(gas)", 5894.6, 7.0, P.ORANGE)):
        ax.axvspan(w - half, w + half, color=P.lighten(col, 0.84), lw=0, zorder=0)
        ax.text(5790 if w < 5800 else w, 1.06, name, ha="center", va="bottom", fontsize=8.5, linespacing=1.25)
    ax.set_xlim(5740, 5930)
    ax.set_ylim(1 - 5 * 0.115 - 0.27, 1.055)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.grid(False)
    ax.set_xlabel("wavelength (\u00c5)")
    # velocity
    v = St.sodium_velocity(t, flux)
    c = St.sodium_velocity(t, flux, control=True)
    vel.axhline(0, color=AXIS_DARK, lw=1)
    vel.plot([-330, 330], [330, -330], color=AXIS_DARK, lw=1)
    vel.scatter(c.v_star, c.v_line, s=11, color=P.lighten(MUTED, 0.3), lw=0, zorder=2, label="5,000\u20135,600 K: the star's own sodium")
    vel.scatter(v.v_star, v.v_line, s=26, color=P.ORANGE, edgecolor=P.SURFACE, lw=0.6, zorder=3, label="hotter than 11,000 K")
    vel.set_xlim(-335, 270)
    vel.set_ylim(-270, 335)
    vel.set_xlabel("speed of the star (km/s)")
    vel.set_ylabel("Na D against the star (km/s)")
    vel.set_title("The star moves, the line stays behind")
    vel.legend(loc="upper right", fontsize=7.5, handletextpad=0.2, borderpad=0.1)
    vel.text(-225, 190, "gas at rest", rotation=-43, fontsize=8, color=INK2, ha="center", va="center")
    vel.text(-300, -14, "line of the star", fontsize=8, color=INK2, va="top")
    # strength against dust
    for name, col, mk, lab in (("DIB 5780", P.AQUA, "o", "diffuse band 5780"), ("Na D", P.ORANGE, "s", "Na D")):
        ews.scatter(av, t[name].to_numpy()[k], s=17, color=col, marker=mk, edgecolor=P.SURFACE, lw=0.5,
                    label=f"{lab} (rank correlation {r[name]['rho_dust']:.2f})", zorder=3 if name != "Na D" else 2)
    ews.set_xlabel("dust in front of the star, A$_V$ (magnitudes)")
    ews.set_ylabel("equivalent width (\u00c5)")
    ews.set_ylim(-0.2, 3.1)
    ews.set_xlim(-0.08, 5.7)
    ews.set_title("More dust, stronger lines")
    ews.legend(loc="upper left", fontsize=7.5, handletextpad=0.2)
    fig.suptitle("Lines that do not belong to the star", x=0.05, y=0.975, ha="left")
    fig.text(0.05, 0.935, f"{r['n']} stars above 11,000 K, sorted by the dust in front of them. Their own sodium is ionised; "
             "what absorbs is gas on the way to us.", fontsize=9.5, color=INK2, va="top")
    P.caption(fig, "Medians of MaStar spectra (left; one step = 11.5%). Dust A$_V$ from the MaStar catalogue. What makes the diffuse "
              "interstellar bands is, for nearly all of the 500 known ones, still unknown.", y=0.035)
    return P.save(fig, C.FIGURE_DIR / "fig6_not_the_stars_lines")


AXIS_DARK = "#a3a197"


# --- 7. Same temperature, another recipe -------------------------------------------------------------------------

def figure_7():
    t, flux = library()
    r = results()
    ok = St.clean(t) & ((t.teff > 5900) & (t.teff < 6200) & np.isfinite(t.feh)).to_numpy()
    fig = plt.figure(figsize=(12.5, 6.9))
    gs = fig.add_gridspec(1, 2, width_ratios=[2.5, 1], wspace=0.13, left=0.02, right=0.985, top=0.80, bottom=0.12)
    ax, bar = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
    lo, hi = 3880.0, 5420.0
    m = (LAM > lo) & (LAM < hi)
    ramp = [P.seq_blue()(v) for v in (0.95, 0.76, 0.58, 0.42)]
    import analysis as A
    names = ("like the Sun", "1/3 of the Sun's metals", "1/10", "1/100")
    for q, ((a, b), c, nm) in enumerate(zip(A.RECIPES, ramp, names)):
        k = np.where(ok & ((t.feh > a) & (t.feh < b)).to_numpy())[0]
        y = St.shape_and_lines(St.normalise(St.dereddened(np.asarray(flux[k]), t.av.to_numpy()[k])))
        g = np.isfinite(y)
        y = y / St.upper_envelope(np.interp(LAM, LAM[g], y[g]), 501, 95)
        ax.plot(LAM[m], y[m] - q * 0.62, color=c, lw=0.9)
        ax.text(5412, 1.10 - q * 0.62, f"{nm}  ({len(k)} stars)", fontsize=9, ha="right", va="center", color=INK,
                path_effects=P.halo(3))
    for name, w, role in (("Ca II K", 3934.8, "metal"), ("Ca II H", 3970.0, "metal"), ("H\u03b4", 4102.9, "H"), ("Ca I", 4227.9, "metal"),
                          ("CH", 4305.0, "metal"), ("H\u03b3", 4341.7, "H"), ("Fe", 4384.8, "metal"), ("H\u03b2", 4862.7, "H"),
                          ("Mg b", 5176.7, "metal"), ("Fe", 5271.5, "metal"), ("Fe", 5329.5, "metal")):
        ax.axvline(w, color=ROLE[role], lw=0.8, ls=(0, (1.5, 2.5)), zorder=0)
        ax.text(w + {"CH": -12, "H\u03b3": 6, "Ca II K": -10, "Ca II H": 6}.get(name, 0), 1.22, name, rotation=60, rotation_mode="anchor",
                ha="left", va="bottom", fontsize=8.5)
    ax.set_xlim(lo, hi)
    ax.set_ylim(-1.8, 1.2)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.grid(False)
    ax.set_xlabel("wavelength (\u00c5)")
    # bars
    P_ = r["payne"]
    rows = (("temperature", "T"), ("composition", "[Fe/H] alone"), ("temperature, gravity and composition", "T + log g + [Fe/H]"))
    for g, (key, lab) in enumerate((("all", "all types,\n3,400\u201325,000 K"), ("FG", "only 5,500\u20136,500 K"))):
        for j, (nm, kk) in enumerate(rows):
            y = -(g * 4.4 + j)
            v = P_[key][kk]
            bar.barh(y, v, height=0.5, color=(P.BLUE, P.ORANGE, P.lighten(MUTED, 0.35))[j], lw=0)
            bar.text(v + 0.02, y, f"{100 * v:.0f}%", va="center", fontsize=9, color=INK)
            bar.text(0, y + 0.27, nm, va="bottom", ha="left", fontsize=8.5, color=INK2)
        bar.text(0, -(g * 4.4) + 0.72, lab.replace("\n", " "), fontsize=9.5, fontweight="bold", va="bottom")
    bar.set_xlim(0, 1.08)
    bar.set_ylim(-6.9, 1.5)
    bar.set_yticks([])
    bar.set_xticks([0, 0.5, 1], ["0", "50%", "100%"])
    bar.grid(axis="y", visible=False)
    bar.set_xlabel("share of the differences between\nstar spectra that it predicts")
    fig.suptitle("Same temperature, another recipe", x=0.02, y=0.975, ha="left")
    fig.text(0.02, 0.93, "Four kinds of star, all at 6,050 K. Fewer metals: the metal lines fade, hydrogen's hardly change. Across all types, though, "
             "temperature decides what a spectrum looks like.", fontsize=9.5, color=INK2, va="top")
    P.caption(fig, "MaStar dwarfs; spectra divided by a smooth continuum, shifted by equal steps. Bars: cross-validated share of the variance of "
              "line spectra (3,900\u20136,800 \u00c5) explained by the catalogue's parameters.", y=0.02)
    return P.save(fig, C.FIGURE_DIR / "fig7_another_recipe")


# --- 8. How a redshift is found ---------------------------------------------------------------------------------

def _plate_spectrum(plate: int, fiber: int):
    p = S.read_plate(plate, dict(C.PLATES)[plate])
    i = fiber - 1
    return p, i, p["flux"][i].astype(float), p["ivar"][i].astype(float)


def mend(flux, ivar):
    """Flux with bad pixels interpolated, for drawing."""
    g = ivar > 0
    return np.interp(np.arange(len(flux)), np.flatnonzero(g), flux[g])


def figure_8():
    p, i, f, iv = _plate_spectrum(2954, 591)
    lg, lam = p["loglam"], 10.0 ** p["loglam"]
    fg, fq, st = Z.Fitter(T.galaxy(), lg), Z.Fitter(T.quasar(), lg), T.stars()
    r = Z.classify(f, iv, lg, fg, fq, st, keep=True)
    fig = plt.figure(figsize=(12.5, 9.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1], hspace=0.36, wspace=0.16, left=0.055, right=0.985, top=0.85, bottom=0.085)
    ax = fig.add_subplot(gs[0, :])
    # the template mix at rest, above; the galaxy as observed, below. A logarithmic axis.
    amp = r["amp"]
    tpl = T.galaxy()
    x0 = 10.0 ** (tpl.loglam0 + S.DLOG * np.arange(tpl.T.shape[1]))
    y0 = S.gaussian_smooth(amp @ tpl.T, 1.2)
    y1 = S.gaussian_smooth(mend(f, iv), 1.8)
    m0 = (x0 > 3700) & (x0 < 7200)
    m1 = (lam > 3830) & (lam < 8650)
    flat = lambda x, y: y / np.interp(x, x[::40], S.gaussian_smooth(pd.Series(y).rolling(401, center=True, min_periods=50).median().to_numpy()[::40], 3))  # noqa: E731
    n0, n1 = flat(x0, y0), flat(lam, y1)
    ax.plot(x0[m0], n0[m0] + 1.25, color=P.BLUE, lw=1.0)
    ax.plot(lam[m1], n1[m1], color=INK, lw=0.8)
    z = r["z"]
    for name, w in (("[O II]", 3728.5), ("Ca II H, K", 3952.0), ("CH", 4305.0), ("H\u03b2", 4862.7), ("[O III]", 5008.2), ("Mg b", 5176.7),
                    ("Na D", 5894.6), ("H\u03b1, [N II]", 6575.0), ("[S II]", 6725.0)):
        ax.annotate("", xy=(w * (1 + z), 1.38), xytext=(w, 1.86), arrowprops={"arrowstyle": "-|>", "color": P.ORANGE, "lw": 1.1,
                                                                                "mutation_scale": 9}, zorder=5)
        ax.text(w, 3.0, name, rotation=50, rotation_mode="anchor", ha="left", va="bottom", fontsize=8.5)
        ax.plot([w, w], [2.86, 2.96], color=P.AXIS, lw=0.8)
    ax.set_xscale("log")
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    ax.xaxis.set_major_locator(FixedLocator([4000, 5000, 6000, 7000, 8000]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.0f}"))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlim(3640, 8700)
    ax.set_ylim(0.35, 2.95)
    ax.set_yticks([])
    ax.grid(False)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("wavelength (\u00c5), logarithmic axis: every arrow has the same length")
    ax.text(7280, 2.25, "stars and gas at rest", color=P.BLUE, fontsize=10, fontweight="bold", va="center")
    ax.text(8650, 0.62, "the galaxy as observed", color=INK, fontsize=10, fontweight="bold", va="center", ha="right")
    # score curves
    def curve(cx, zz, gain, best, title, xt, col, notes=()):
        cx.plot(np.log10(1 + zz), gain, color=col, lw=0.8)
        k = int(np.argmin(np.abs(zz - best)))
        cx.plot([np.log10(1 + zz[k])], [gain[k]], "o", ms=7, color=P.ORANGE, mec=P.SURFACE, mew=1.2, zorder=5)
        P.annotate(cx, f"z = {best:.4f}", (np.log10(1 + zz[k]), gain[k]), (np.log10(1 + zz[k]) + 0.02 * np.ptp(cx.get_xlim()), gain[k] * 1.015),
                   color=INK, fontsize=9.5)
        cx.set_xticks([np.log10(1 + v) for v in xt], [f"{v:g}" for v in xt])
        cx.set_xlim(np.log10(1 + zz[0]), np.log10(1 + zz[-1]))
        cx.set_ylim(0, gain.max() * 1.18)
        cx.set_title(title)
        cx.set_xlabel("trial redshift z")
        for zn, txt, dx, dy in notes:
            j = np.abs(np.log10((1 + zz) / (1 + zn))) < 0.004
            q = np.flatnonzero(j)[np.argmax(gain[j])]
            P.annotate(cx, txt, (np.log10(1 + zz[q]), gain[q]), (np.log10(1 + zz[q]) + dx, gain[q] + dy * gain.max()), color=INK2,
                       fontsize=8, ha="center")
    a1, a2 = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    zz, gain = r["curves"]["GALAXY"]
    curve(a1, zz, gain, z, "The galaxy above: one shift fits", (0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8), P.BLUE,
          notes=_alias_notes(zz, gain, z, GAS_ALIASES, 0.1))
    a1.set_ylabel("how much better than a smooth curve (\u0394\u03c7\u00b2)")
    d, qf, qi = Q.load()
    k = int(np.flatnonzero((d.plate == 5311) & (d.fiber == 140))[0])
    Q._blind_init()
    iv2 = np.where((Q.LAM > 3626) & (Q.LAM < 10_200), qi[k], 0.0)
    rq = Z.classify(qf[k], iv2, Q.GRID, Q._Q["gal"], Q._Q["qso"], Q._Q["stars"], keep=True)
    zz, gain = rq["curves"]["QSO"]
    curve(a2, zz, np.maximum(gain, 0), rq["z"], "A quasar: other lines make false peaks", (0.1, 0.5, 1, 2, 3, 4, 5), P.BLUE,
          notes=_alias_notes(zz, gain, rq["z"]))
    fig.suptitle("A redshift is one shift for all lines", x=0.02, y=0.975, ha="left")
    fig.text(0.02, 0.935, f"SDSS stores its spectra on a logarithmic wavelength grid, where a redshift moves everything by the same number of pixels "
             f"(1 pixel = 69 km/s). Top: galaxy 2954-591, z = {z:.4f}.", fontsize=9.5, color=INK2, va="top")
    P.caption(fig, "At every trial redshift the spectrum is fitted with a non-negative mix of real stars and gas lines plus a cubic curve; the "
              "score is how much that beats the cubic alone.\nTop panel: both spectra divided by a smooth continuum.", y=0.022)
    return P.save(fig, C.FIGURE_DIR / "fig8_how_a_redshift_is_found")


QUASAR_ALIASES = tuple((a, b) for a in ("Ly\u03b1", "C IV", "C III]", "Mg II") for b in ("Ly\u03b1", "C IV", "C III]", "Mg II") if a != b)
GAS_ALIASES = (("H\u03b1", "[S II]"), ("H\u03b1", "[O III]"), ("H\u03b1", "H\u03b2"))
_REST = {"Ly\u03b1": 1215.67, "C IV": 1549.06, "C III]": 1908.73, "Mg II": 2798.75, "H\u03b1": 6564.6, "[S II]": 6725.0,
         "[O III]": 5008.2, "H\u03b2": 4862.7}


def _alias_notes(zz, gain, z, pairs=QUASAR_ALIASES, floor: float = 0.05):
    """Name the false peaks: which line passes for which."""
    out = []
    for a, b in pairs:
        za = (1 + z) * _REST[a] / _REST[b] - 1                         # line a taken for line b
        if not zz[0] < za < zz[-1]:
            continue
        j = np.flatnonzero(np.abs(np.log10((1 + zz) / (1 + za))) < 0.004)
        k = j[np.argmax(gain[j])]
        if gain[k] > floor * gain.max() and k not in (j[0], j[-1]):    # a real local maximum
            out.append((gain[k], zz[k], f"{a} taken\nfor {b}"))
    out.sort(reverse=True)
    keep = []
    for o in out:
        if all(abs(np.log10((1 + o[1]) / (1 + k[1]))) > 0.02 for k in keep):
            keep.append(o)
    dx = {"[O III]": -0.012, "H\u03b2": 0.012, "[S II]": -0.017}
    return [(za, txt, next((v for n, v in dx.items() if txt.endswith(n)), 0.0), 0.1) for _, za, txt in keep[:4]]


# --- 9. The blind score, and what we misread ------------------------------------------------------------------------

CLASS_COLOUR = {"GALAXY": P.BLUE, "QSO": P.ORANGE, "STAR": P.VIOLET}


def _log_z_axis(ax, ticks, axis="x"):
    f = ax.set_xticks if axis == "x" else ax.set_yticks
    f([np.log10(1 + v) for v in ticks], [f"{v:g}" for v in ticks])


#: plate, fibre, title, what it is, marks (label, vacuum wavelength at rest, redshift), range, smoothing
MISREAD = (
    (1998, 467, "We said: galaxy, z = 0.137", "It is a white dwarf with a skin of pure helium: every line here is He I",
     (("4027", 4027.3, 0), ("4472", 4472.7, 0), ("4923, 5017", 4923.3, 0), ("", 5017.1, 0), ("5877", 5877.2, 0), ("6680", 6680.0, 0)),
     (3850, 7300), 2.0),
    (841, 321, "We said: galaxy, z = 0.47 (SDSS: also a galaxy)", "It is a brown dwarf, type L7.5: about 1,400 K, brightest in the infrared",
     (("potassium", 7680.0, 0), ("CrH, FeH", 8650.0, 0)), (6300, 9180), 4.0),
    (1739, 574, "We said: galaxy, z = 0.48 (SDSS: quasar, z = 2.559)", "It is a quasar at z = 1.84; SDSS took its cut C IV line for Ly\u03b1",
     (("Si IV", 1396.8, 1.841), ("C IV", 1549.06, 1.841), ("C III]", 1908.73, 1.841), ("Mg II", 2798.75, 1.841)), (3850, 8400), 3.0),
    (2954, 377, "We said: galaxy, z = 0.083 (SDSS: star)", "Both are right: a star (violet) in front of a galaxy (orange)",
     (("CH", 4305.0, 0), ("Mg b", 5176.7, 0), ("Na D", 5894.6, 0), ("[O II]", 3728.5, 0.0829),
      ("H\u03b1", 6564.6, 0.0829), ("[S II]", 6732.0, 0.0829)), (3850, 7500), 1.6))


def figure_9():
    d = B.compare(B.read_all())
    d = d[(d.plate != C.PLATES[0][0]) & ~d.sky & (d.zWarning == 0)]
    r = results()["blind"]["blind"]
    lim = np.where((d.class_sdss == "QSO") | (d["class"] == "QSO"), 3000.0, 1000.0)
    right = np.abs(d.dv) < lim
    fig = plt.figure(figsize=(12.5, 10.4))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.85, 1, 1], width_ratios=[1.12, 1], hspace=0.55, wspace=0.17, left=0.06, right=0.985,
                          top=0.88, bottom=0.075)
    ax, cdf = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    x, y = np.log10(1 + d.z_sdss.clip(lower=-0.01)), np.log10(1 + d.z.clip(lower=-0.01))
    top = np.log10(1 + 5.4)
    ax.plot([0, top], [0, top], color=P.AXIS, lw=1, zorder=1)
    names = {"GALAXY": "galaxies", "QSO": "quasars", "STAR": "stars"}
    for c in ("GALAXY", "QSO", "STAR"):
        k = (d.class_sdss == c) & right
        ax.scatter(x[k], y[k], s=13, color=CLASS_COLOUR[c], edgecolor=P.SURFACE, lw=0.4, zorder=3, label=f"{names[c]}: {k.sum():,} right")
    bad = d[~right]
    v = pd.read_csv(C.PROJECT_DIR / "tables" / "disagreements.csv").set_index(["plate", "fiber"]).who_is_wrong
    who = np.array([v[(a, b)] for a, b in zip(bad.plate, bad.fiber)])
    xb, yb = x[~right].to_numpy(), y[~right].to_numpy()
    we = who == "we"
    ax.scatter(xb[we], yb[we], s=34, marker="x", color=INK, lw=1.3, zorder=4, label=f"we are wrong: {we.sum()}")
    ax.scatter(xb[~we], yb[~we], s=34, marker="o", facecolor="none", edgecolor=INK, lw=1.2, zorder=4,
               label=f"both, neither or open: {(~we).sum()}")
    _log_z_axis(ax, (0, 0.2, 0.5, 1, 2, 3, 4, 5))
    _log_z_axis(ax, (0, 0.2, 0.5, 1, 2, 3, 4, 5), "y")
    ax.set_xlim(-0.02, top)
    ax.set_ylim(-0.02, top)
    ax.set_xlabel("redshift given by SDSS")
    ax.set_ylabel("redshift we read, blind")
    ax.set_title(f"{r['right']:,} of {r['good']:,} right ({100 * r['right_fraction']:.1f}%)")
    ax.legend(loc="upper left", fontsize=8, handletextpad=0.3, bbox_to_anchor=(0.0, 1.0))
    # how close
    for c in ("GALAXY", "STAR", "QSO"):
        q = np.sort(np.abs(d.dv[d.class_sdss == c].to_numpy()))
        cdf.plot(np.maximum(q, 0.2), np.arange(1, len(q) + 1) / len(q), color=CLASS_COLOUR[c], lw=2)
    cdf.set_xscale("log")
    cdf.set_xlim(0.3, 3e5)
    cdf.set_ylim(0, 1.03)
    cdf.axvline(S.PIX_KMS, color=INK2, lw=0.9, ls=(0, (3, 2)))
    cdf.text(S.PIX_KMS * 1.12, 0.03, "one pixel", fontsize=8, color=INK2)
    from matplotlib.lines import Line2D
    cdf.legend(handles=[Line2D([], [], color=CLASS_COLOUR[c], lw=2.4, label=names[c]) for c in ("GALAXY", "STAR", "QSO")],
               loc="lower right", fontsize=9, bbox_to_anchor=(1.0, 0.08))
    cdf.set_xticks([1, 10, 100, 1e3, 1e4, 1e5], ["1", "10", "100", "1,000", "10,000", "100,000"])
    cdf.set_yticks([0, 0.5, 1], ["0", "50%", "100%"])
    cdf.set_xlabel("difference from SDSS (km/s)")
    cdf.set_ylabel("share of objects closer than this")
    cdf.set_title("How close: galaxies and stars to a tenth of a pixel")
    # what we misread
    for q, (plate, fiber, said, truth, marks, (lo, hi), sm) in enumerate(MISREAD):
        a = fig.add_subplot(gs[1 + q // 2, q % 2])
        p, i, f, iv = _plate_spectrum(plate, fiber)
        lam = 10.0 ** p["loglam"]
        y = S.gaussian_smooth(mend(f, iv), sm)
        m = (lam > lo) & (lam < hi)
        a.plot(lam[m], y[m], color=INK, lw=0.8)
        y0, y1 = np.percentile(y[m], [0.1, 99.9])
        if plate == 2954:
            y1 = np.percentile(y[m], 99.95)
        pad = y1 - y0
        a.set_ylim(min(0, y0 - 0.05 * pad), y1 + 0.32 * pad)
        for name, w, z in marks:
            wo = w * (1 + z)
            col = P.VIOLET if (plate == 2954 and z == 0) else P.ORANGE
            a.axvline(wo, ymax=0.86, color=col, lw=0.9, ls=(0, (1.5, 2)), zorder=0)
            a.text(4970.0 if name.startswith("4923") else wo, 0.875, name, transform=a.get_xaxis_transform(), fontsize=7.5,
                   ha="center", va="bottom", color=INK)
        a.set_xlim(lo, hi)
        a.set_yticks([])
        a.grid(False)
        a.spines["left"].set_visible(False)
        a.set_title(said, pad=17, fontsize=9.5)
        a.text(0, 1.03, truth, transform=a.transAxes, fontsize=8.8, color=INK2, va="bottom")
        if q > 1:
            a.set_xlabel("wavelength (\u00c5)", labelpad=2)
    fig.suptitle("Reading 4,178 spectra without looking at the answers", x=0.06, y=0.975, ha="left")
    fig.text(0.06, 0.942, "Seven SDSS plates never used while the method was built. All spectra that SDSS itself calls safe, compared only afterwards.",
             fontsize=9.5, color=INK2, va="top")
    P.caption(fig, "Right = within 1,000 km/s (quasars 3,000 km/s) of SDSS. Bottom: four of the 26 disagreements, smoothed; the identifications "
              "come from SDSS's repeat spectra, the DR16 quasar catalogue, SIMBAD and the spectra themselves.", y=0.02)
    return P.save(fig, C.FIGURE_DIR / "fig9_blind_score")


# --- 10. The waterfall -------------------------------------------------------------------------------------------------

def _waterfall(flux, ivar, z, z_lo: float, z_hi: float, n_rows: int, n_near: int):
    """Rows evenly spaced in log(1 + z): the median of all spectra inside the row, or of the ``n_near`` closest."""
    lz = np.log10(1 + z)
    y = np.full(flux.shape, np.nan, np.float32)
    for i in range(len(flux)):
        g = ivar[i] > 0
        f = np.where(g, flux[i], np.nan).astype(float)
        c = pd.Series(f).rolling(601, center=True, min_periods=60).median()
        c = S.gaussian_smooth(c.interpolate(limit_direction="both").to_numpy(), 60)
        y[i] = np.where(g & (c > 0), f / np.where(c > 0, c, np.nan), np.nan)
    centres = np.linspace(np.log10(1 + z_lo), np.log10(1 + z_hi), n_rows)
    half = 0.5 * (centres[1] - centres[0])
    rows = []
    for c in centres:
        k = np.flatnonzero(np.abs(lz - c) <= half)
        if len(k) < n_near:
            k = np.argsort(np.abs(lz - c))[:n_near]
        rows.append(St.nanmedian(y[k]))
    return np.array(rows), centres


def figure_10():
    b = B.compare(B.read_all())
    b = b[(b["class"] == "GALAXY") & (b.confidence > Z.CONFIDENT) & (b.z > 0.005) & (b.zWarning == 0)]
    grid = np.round(np.arange(35_810, 39_640) * 1e-4, 4)                 # common observed grid of the plates
    F, W, zg = [], [], []
    for plate, mjd in C.PLATES:
        p = S.read_plate(plate, mjd)
        k = b[b.plate == plate]
        s = np.round((p["loglam"] - grid[0]) / S.DLOG).astype(int)
        ok = (s >= 0) & (s < len(grid))
        f, w = np.zeros((len(k), len(grid)), np.float32), np.zeros((len(k), len(grid)), np.float32)
        f[:, s[ok]] = p["flux"][k.fiber.to_numpy() - 1][:, ok]
        w[:, s[ok]] = p["ivar"][k.fiber.to_numpy() - 1][:, ok]
        F.append(f), W.append(w), zg.append(k.z.to_numpy())
    zg = np.concatenate(zg)
    gal, z1 = _waterfall(np.vstack(F), np.vstack(W), zg, 0.012, 0.46, 440, 7)
    d, qf, qi = Q.load()
    zq = d.z_pipe.to_numpy()
    qso, z2 = _waterfall(qf, qi, zq, 0.065, 4.55, 440, 9)
    light, dim = "#f3f2ee", "#a9a79e"
    fig = plt.figure(figsize=(14, 9.8), facecolor="#0d0d0c")
    for (img, zz, lam, lo, hi, box, ticks, ztick, title, marks, gain) in (
            (gal, z1, 10.0**grid, 3830.0, 9150.0, [0.055, 0.15, 0.405, 0.68], (4000, 5000, 6000, 7000, 8000, 9000),
             (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5), f"{len(zg):,} galaxies",
             (("[O II]", 3728.5), ("Ca II H, K", 3952.0), ("H\u03b2", 4862.7), ("[O III]", 5008.2), ("Mg b", 5176.7), ("Na D", 5894.6), ("H\u03b1", 6570.0),
              ("[S II]", 6725.0)), (0.55, 1.65)),
            (qso, z2, Q.LAM, 3650.0, 10_150.0, [0.555, 0.15, 0.405, 0.68], (4000, 5000, 6000, 7000, 8000, 10_000),
             (0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5), f"{len(d):,} quasars",
             (("Ly\u03b1", 1215.67), ("C IV", 1549.06), ("C III]", 1908.73), ("Mg II", 2798.75), ("H\u03b2", 4862.7), ("[O III]", 5008.2),
              ("H\u03b1", 6564.6)), (0.62, 1.75))):
        ax = fig.add_axes(box, facecolor="none")
        x = np.linspace(np.log10(lo), np.log10(hi), 1500)
        im = np.array([np.interp(x, np.log10(lam), np.nan_to_num(r, nan=1.0)) for r in img])
        shade = np.clip((im - gain[0]) / (gain[1] - gain[0]), 0, 1) ** 1.25
        rgb = P.spectral_rgb(np.clip(10.0**x, 3950, 6900))
        rgb = np.clip(rgb / rgb.max(axis=1, keepdims=True), 0, 1)
        # brightness of the line on top of its colour: strong emission turns white
        s = shade[..., None]
        pic = np.where(s < 0.55, rgb[None] * (s / 0.55) * 0.82, rgb[None] * 0.82 + (1 - rgb[None] * 0.82) * (s - 0.55) / 0.45)
        ax.imshow(np.clip(pic, 0, 1), extent=(x[0], x[-1], 0, len(im)), aspect="auto", origin="lower", interpolation="bilinear")
        ax.set_autoscale_on(False)
        ax.grid(False)
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.tick_params(colors=dim, labelcolor=light, labelsize=9)
        ax.set_xticks(np.log10(ticks), [f"{t:,}" for t in ticks])
        ypos = lambda v: np.interp(np.log10(1 + v), zz, np.arange(len(zz)) + 0.5)                 # noqa: E731
        z_top = 10.0 ** zz[-1] - 1
        zt = [v for v in ztick if zz[0] <= np.log10(1 + v) <= zz[-1]]
        ax.set_yticks([ypos(v) for v in zt], [f"{v:g}" for v in zt])
        ax.set_xlabel("wavelength received (\u00c5)", color=light, fontsize=10, loc="right")
        ax.set_ylabel("redshift", color=light, fontsize=10)
        # name each line where it leaves the picture at the top, or at the right-hand edge
        used = []
        for name, w in marks:
            zr = hi / w - 1                                            # redshift at which the line leaves on the right
            if zr >= z_top:
                xx = np.log10(w * (1 + z_top))
                ax.text(xx, len(im) * 1.012, name, color=light, fontsize=9, rotation=55, rotation_mode="anchor", ha="left", va="bottom")
            else:
                yy = ypos(zr)
                while any(abs(yy - u) < 0.026 * len(im) for u in used):
                    yy -= 0.004 * len(im)
                used.append(yy)
                ax.text(x[-1] + 0.004, yy, name, color=light, fontsize=9, va="center", ha="left")
        fig.text(box[0], 0.922, title, color=light, fontsize=13, fontweight="bold", va="top")
        # what stands still
        for name, w, dx in (("Ca II,\nMilky Way", 3952.0, 0.0), ("night\nsky", 5579.0, -0.005), ("Na D,\nMilky Way", 5894.6, 0.009)):
            if name.startswith("Ca") and lo > 3700:
                continue
            xx = np.log10(w)
            ax.annotate(name, (xx, -0.052 * len(im)), (xx + dx, -0.088 * len(im)), color=dim, fontsize=7.5, ha="center", va="top",
                        linespacing=1.2, annotation_clip=False, arrowprops={"arrowstyle": "-", "color": dim, "lw": 0.6, "shrinkA": 0, "shrinkB": 0})
    fig.text(0.055, 0.975, "The expansion of the universe, line by line", fontsize=18, fontweight="bold", color=light, va="top")
    fig.text(0.055, 0.015, "Every row is the median of spectra of nearly the same redshift (at least 7 galaxies or 9 quasars), divided by a smooth "
             "continuum; the nearest objects are at the bottom. Colour = the colour of the light that arrives (dark red: infrared).\nSlanted lines belong to "
             "the object: the farther it is, the longer the waves that arrive. Upright lines do not: the night sky, and gas in our own Galaxy. "
             "SDSS DR17 (eight plates) and BOSS/eBOSS.",
             fontsize=8, color=dim, linespacing=1.5)
    f = C.FIGURE_DIR / "fig10_waterfall.png"
    fig.savefig(f, facecolor=fig.get_facecolor(), dpi=170, bbox_inches=None)
    plt.close(fig)
    from PIL import Image                                   # 256 dithered colours: smaller, without visible bands
    im = Image.open(f).convert("RGB")
    im.quantize(palette=im.quantize(256), dither=Image.Dither.FLOYDSTEINBERG).save(f, optimize=True)
    return [str(f)]


# --- 11. Quasars, line by line ------------------------------------------------------------------------------------------

QUASAR_EXAMPLES = ((3590, 55201, 516), (5311, 55956, 140), (5999, 56089, 16))


def figure_11():
    d, qf, qi = Q.load()
    q = Q.measure()
    r = results()["quasar_lines"]
    fig = plt.figure(figsize=(12.5, 9.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1], wspace=0.13, left=0.035, right=0.985, top=0.86, bottom=0.085)
    left = gs[0].subgridspec(3, 1, hspace=0.42)
    right = gs[1].subgridspec(2, 1, hspace=0.36, height_ratios=[1.12, 1])
    label = {"Lya": "Ly\u03b1", "Hbeta": "H\u03b2"}
    for j, (pl, mjd, fb) in enumerate(QUASAR_EXAMPLES):
        ax = fig.add_subplot(left[j])
        k = int(np.flatnonzero((d.plate == pl) & (d.mjd == mjd) & (d.fiber == fb))[0])
        row = q.iloc[k]
        y = S.gaussian_smooth(mend(qf[k].astype(float), qi[k]), 2.2)
        m = (Q.LAM > 3650) & (Q.LAM < 9900)
        lx = Q.GRID
        ax.plot(lx[m], y[m], color=INK, lw=0.8)
        top = np.percentile(y[m], 99.95)
        ax.set_ylim(0, top * 1.42)
        for n, (wave, *_), in Q.LINES.items():
            z = row[f"{n}_z"]
            if not np.isfinite(z) or row[f"{n}_sn"] < 8 or (n == "[O III]" and row["[O III]_err"] > 400):
                continue
            x = np.log10(wave * (1 + z))
            shift = {"Hbeta": -0.018, "[O III]": 0.02, "Lya": 0.008}.get(n, 0.0)
            ax.plot([x, x], [0, top * 1.06], color=P.ORANGE, lw=0.9, ls=(0, (1.5, 2)), zorder=0)
            ax.text(x + shift, top * 1.10, f"{label.get(n, n)}\nz = {z:.4f}", ha="center", va="bottom", fontsize=8.2, linespacing=1.25)
        ax.set_xlim(np.log10(3650), np.log10(9900))
        ax.set_xticks(np.log10([4000, 5000, 6000, 7000, 8000, 9000]), ["4000", "5000", "6000", "7000", "8000", "9000"] if j == 2 else [])
        ax.set_yticks([])
        ax.grid(False)
        ax.spines["left"].set_visible(False)
        ax.set_title(f"Quasar {pl}-{mjd}-{fb}: SDSS says z = {row.z_pipe:.4f}", fontsize=9.5)
        if j == 2:
            ax.set_xlabel("wavelength received (\u00c5)")
    # offsets between lines
    a = fig.add_subplot(right[0])
    sh = {**r["shifts"], "unblended": r["ciii_unblended"]}
    rows = (("Hbeta - [O III]", "H\u03b2 against [O III]"), ("Mg II - [O III]", "Mg II against [O III]"), ("Lya - Mg II", "Ly\u03b1 against Mg II"),
            ("C III] - Mg II", "C III] against Mg II"), ("unblended", "\u2026 with its neighbours fitted too"), ("C IV - Mg II", "C IV against Mg II"))
    for j, (key, nm) in enumerate(rows):
        v = sh[key]
        a.plot([v["median"] - v["half_width"], v["median"] + v["half_width"]], [-j, -j], color=P.lighten(P.BLUE, 0.55), lw=6, solid_capstyle="round", zorder=2)
        a.plot([v["median"]], [-j], "o", ms=9, color=P.BLUE, mec=P.SURFACE, mew=1.5, zorder=3)
        a.text(-1980, -j + 0.27, nm, fontsize=8.8, va="bottom", ha="left", path_effects=P.halo(3))
        a.text(1450, -j + 0.27, f"{v['median']:+.0f} \u00b1 {v['err']:.0f} km/s".replace("-", "\u2212"), fontsize=8.5, va="bottom", ha="right", color=INK2)
    a.axvline(0, color=AXIS_DARK, lw=1, zorder=1)
    a.set_xlim(-2000, 1500)
    a.set_ylim(-5.5, 0.85)
    a.set_yticks([])
    a.spines["left"].set_visible(False)
    a.grid(axis="y", visible=False)
    a.set_xticks([-2000, -1000, 0, 1000], ["\u22122,000", "\u22121,000", "0", "1,000"])
    a.set_xlabel("\u2190 toward us     shift of the line's peak (km/s)     away \u2192")
    a.set_title("Two lines are off; one of them is a trick")
    # C IV against luminosity
    c = fig.add_subplot(right[1])
    k = (q["C IV_sn"] > 8) & (q["Mg II_sn"] > 8) & (q["C IV_err"] < 600) & (q["Mg II_err"] < 600) & np.isfinite(q.logL1700)
    v = S.C_KMS * np.log((1 + q["C IV_z"]) / (1 + q["Mg II_z"]))
    s0 = r["shifts"]["C IV - Mg II"]
    k &= np.abs(v - s0["median"]) < 4 * s0["half_width"]
    c.scatter(q.logL1700[k], v[k], s=9, color=P.lighten(MUTED, 0.3), lw=0)
    e = np.percentile(q.logL1700[k], np.linspace(0, 100, 7))
    for lo, hi in zip(e[:-1], e[1:]):
        s = k & (q.logL1700 >= lo) & (q.logL1700 <= hi)
        w = v[s]
        c.errorbar([q.logL1700[s].median()], [w.median()], yerr=1.25 * np.std(w) / np.sqrt(len(w)), fmt="o", ms=7, color=P.BLUE, mec=P.SURFACE, mew=1.2,
                   ecolor=P.BLUE, elinewidth=1.4, zorder=4)
    x = np.array([44.9, 46.6])
    t = r["civ_trend"]
    c.plot(x, t["at_45"] + t["slope"] * (x - 45), color=P.BLUE, lw=2)
    c.plot(x, -242 - 438 * (x - 45), color=INK2, lw=1.4, ls=(0, (4, 2)))
    c.axhline(0, color=AXIS_DARK, lw=1)
    c.set_xlim(44.85, 46.65)
    c.set_ylim(-3400, 1700)
    c.set_yticks([-3000, -2000, -1000, 0, 1000], ["\u22123,000", "\u22122,000", "\u22121,000", "0", "1,000"])
    c.set_xticks([45, 45.5, 46, 46.5], ["10$^{45}$", "10$^{45.5}$", "10$^{46}$", "10$^{46.5}$"])
    c.set_xlabel("power at 1,700 \u00c5, \u03bbL$_\u03bb$ (erg/s)")
    c.set_ylabel("C IV against Mg II (km/s)")
    c.set_title("The brighter the quasar, the larger the shift of C IV")
    from matplotlib.lines import Line2D
    c.legend(handles=[Line2D([], [], color=P.BLUE, lw=2, marker="o", ms=6, mec=P.SURFACE, label=f"ours, {int(k.sum())} quasars: medians and fit"),
                      Line2D([], [], color=INK2, lw=1.4, ls=(0, (4, 2)), label="Shen et al. (2016)")], loc="upper right", fontsize=7.8)
    fig.suptitle("Quasars: every line gives a redshift, but not the same one", x=0.035, y=0.975, ha="left")
    fig.text(0.035, 0.938, "H\u03b2, Mg II and Ly\u03b1 agree with the slow gas of [O III] to about 150 km/s. C III] only seems shifted, by its neighbours. C IV really is: its gas streams toward us.",
             fontsize=9.5, color=INK2, va="top")
    P.caption(fig, "Peaks measured in 4,446 BOSS/eBOSS quasars. Bars: the middle 68% of quasars; \u00b1: error of the median. The neighbours of C III] are Si III] and "
              "Al III, 2,600 and 8,100 km/s to its blue side.\nStreaming gas is the usual reading of the C IV shift; scattering inside the gas may add to it (Shen et al. 2016).", y=0.03)
    return P.save(fig, C.FIGURE_DIR / "fig11_quasar_lines")


# --- 12. The hidden H-beta ---------------------------------------------------------------------------------------------------

HIDDEN_EXAMPLE = (730, 48)


def _gas_table():
    import analysis as A
    d = A.plate_gas()[1]
    with np.errstate(invalid="ignore", divide="ignore"):
        d["x"] = np.log10(d["[N II] 6584"] / d.Halpha)
        d["y"] = np.log10(d["[O III] 5007"] / d.Hbeta)
        d["y_naive"] = np.log10(d["[O III] 5007"] / d.Hbeta_naive.where(d.Hbeta_naive > 0))
    four = np.ones(len(d), bool)
    for n in ("Halpha", "Hbeta", "[O III] 5007", "[N II] 6584"):
        four &= (d[n] / d[f"{n}_err"] > 3).to_numpy()
    d["four"] = four & np.isfinite(d.Hbeta_naive).to_numpy()
    return d


def bpt_lines(ax, x0=-1.6, x1=0.7, color=INK, lw=1.3):
    x = np.linspace(x0, 0.0, 300)
    ax.plot(x, bpt.kauffmann03(x), color=color, lw=lw, ls=(0, (4, 2)))
    x = np.linspace(x0, 0.4, 300)
    ax.plot(x, bpt.kewley01(x), color=color, lw=lw)


def figure_12():
    d = _gas_table()
    r = results()["gas"]
    fig = plt.figure(figsize=(12.5, 7.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1], height_ratios=[1.75, 1], hspace=0.42, wspace=0.14, left=0.055, right=0.985, top=0.825, bottom=0.115)
    ax, hist, dia = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])
    plate, fiber = HIDDEN_EXAMPLE
    row = d[(d.plate == plate) & (d.fiber == fiber)].iloc[0]
    p = S.read_plate(plate, dict(C.PLATES)[plate])
    g = G.measure(p, fiber - 1, row.z_used, keep=True)
    lam = G.LAM
    m = (lam > 4780) & (lam < 5060)
    c = np.median(g["stars"][m])
    sm = lambda y: S.gaussian_smooth(y, 0.8)                                                                  # noqa: E731
    ax.plot(lam[m], sm(g["flux"])[m] / c, color=INK, lw=1.1, label="the galaxy")
    ax.plot(lam[m], g["stars"][m] / c, color=P.ORANGE, lw=1.8, label="its stars alone (fitted elsewhere)")
    ax.plot(lam[m], sm(g["gas"])[m] / c + 0.72, color=P.BLUE, lw=1.3, label="the difference: glowing gas")
    ax.axhline(0.72, color=P.AXIS, lw=0.7, zorder=0)
    for n, w in (("H\u03b2", 4862.7), ("[O III]", 4960.3), ("[O III]", 5008.2)):
        ax.axvline(w, color=P.AXIS, lw=0.8, ls=(0, (1.5, 2)), zorder=0)
        ax.text(w, 1.015, n, transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=9)
    ax.set_xlim(4780, 5060)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.grid(False)
    y0, y1 = ax.get_ylim()
    ax.set_ylim(y0 - 0.13 * (y1 - y0), y1)
    ax.legend(loc="lower left", fontsize=8.5, bbox_to_anchor=(0.0, 0.0), ncols=3, columnspacing=1.6)
    ax.set_xlabel("wavelength at rest (\u00c5)")
    ax.set_title(f"Galaxy {plate}-{fiber}: most of its H\u03b2 glow only fills a hole", pad=20)
    # what a naive reading sees
    k = (d.Hbeta / d.Hbeta_err > 5) & np.isfinite(d.Hbeta_naive)
    f = (d.Hbeta_naive / d.Hbeta)[k].clip(-1.99, 1.49)
    bins = np.arange(-2, 1.51, 0.1)
    n, _ = np.histogram(f, bins)
    mid = 0.5 * (bins[1:] + bins[:-1])
    hist.bar(mid, n, width=0.088, color=[P.ORANGE if v < 0 else P.BLUE for v in mid], lw=0)
    hist.axvline(1, color=INK2, lw=1, ls=(0, (3, 2)))
    hist.set_xticks([-2, -1, 0, 1], ["\u2264 \u22122", "\u22121", "0", "1 = all of it"])
    hist.set_xlabel("H\u03b2 seen without subtracting the stars / true H\u03b2 of the gas")
    hist.set_ylabel("galaxies")
    hist.set_title(f"A reader who ignores the stars sees {100 * r['hidden_hbeta']['median_fraction_seen']:.0f}% of the light (median)")
    hist.text(-1.98, n.max() * 0.62, f"{100 * r['hidden_hbeta']['looks_like_absorption']:.0f}% seem to have\nno H\u03b2 glow at all", fontsize=8.5, color=INK, va="center")
    # displacement on the BPT diagram
    s = d[d.four & np.isfinite(d.x) & np.isfinite(d.y)]
    dia.scatter(s.x, s.y, s=5, color=P.lighten(MUTED, 0.4), lw=0, zorder=1)
    bpt_lines(dia)
    shown = s[np.isfinite(s.y_naive) & (s.y_naive < 1.45)]
    # one arrow per cell of the diagram: the galaxy closest to the cell's centre
    cells = []
    for cx in np.arange(-1.15, 0.31, 0.16):
        for cy in np.arange(-0.85, 0.91, 0.22):
            j = np.hypot((shown.x - cx) / 0.16, (shown.y - cy) / 0.22)
            if j.min() < 0.45:
                cells.append(j.idxmin())
    for j in dict.fromkeys(cells):
        a = shown.loc[j]
        if a.y_naive - a.y > 0.03:
            dia.annotate("", xy=(a.x, a.y_naive), xytext=(a.x, a.y), arrowprops={"arrowstyle": "-|>", "color": P.ORANGE, "lw": 1.1, "mutation_scale": 8,
                                                                                 "shrinkA": 0, "shrinkB": 0}, zorder=4)
        dia.plot([a.x], [a.y], "o", ms=4.5, color=P.BLUE, mec=P.SURFACE, mew=0.6, zorder=5)
    dia.set_xlim(-1.5, 0.55)
    dia.set_ylim(-1.15, 1.45)
    dia.set_xlabel("log ([N II] 6584 / H\u03b1)")
    dia.set_ylabel("log ([O III] 5007 / H\u03b2)")
    dia.set_title("The mistake turns star nurseries into black holes")
    dia.text(-1.42, 0.28, "young stars", fontsize=9.5, color=INK2, path_effects=P.halo(3), zorder=6)
    dia.text(0.5, 1.28, "black holes", fontsize=9.5, color=INK2, ha="right", path_effects=P.halo(3), zorder=6)
    from matplotlib.lines import Line2D
    dia.legend(handles=[Line2D([], [], marker="o", ls="", ms=5, color=P.BLUE, label="correct"),
                        Line2D([], [], color=P.ORANGE, lw=1.4, marker="^", ms=5, label="starlight ignored")], loc="lower left", fontsize=8.5)
    b = r["bpt_shift"]
    dia.text(-1.46, 1.38, f"above the dashed line:\n{100 * b['above_correct']:.0f}% \u2192 {100 * b['above_naive']:.0f}% of {b['n']:,} galaxies", ha="left", va="top",
             fontsize=8.8, color=INK, path_effects=P.halo(3), zorder=6)
    fig.suptitle("Hydrogen hides in its own shadow", x=0.055, y=0.975, ha="left")
    fig.text(0.055, 0.935, "Stars take light away at H\u03b2 exactly where the gas adds it. To see the gas, the stars must be subtracted first.", fontsize=9.5,
             color=INK2, va="top")
    P.caption(fig, "Galaxies of the eight plates; stars fitted with a mix of real stars (MaStar) outside the gas lines. Lines on the right: Kauffmann et al. (2003), dashed; "
              "Kewley et al. (2001), solid.\nArrows: one galaxy per cell of the diagram, not a random draw; galaxies whose H\u03b2 vanishes altogether are not drawn "
              "but counted in the percentage.", y=0.035)
    return P.save(fig, C.FIGURE_DIR / "fig12_hidden_hydrogen")


# --- 13. The BPT diagram of the whole survey -------------------------------------------------------------------------------

BPT_COLOUR = {"star-forming": P.BLUE, "composite": P.AQUA, "Seyfert": P.ORANGE, "LINER": P.VIOLET}


@lru_cache(maxsize=1)
def survey():
    """(galaxies, detected, class, ratios) of the Main Galaxy Sample."""
    k = bpt.add_vmax(bpt.mgs(bpt.load()))
    det = bpt.detected(k)
    return k, det, bpt.classify(k, det), bpt.ratios(k)


def bpt_image(x, y, cls, x_edges, y_edges):
    """RGB picture: hue = the class that most galaxies of a cell belong to, depth = log of their number."""
    H = np.array([np.histogram2d(x[cls == c], y[cls == c], (x_edges, y_edges))[0] for c in BPT_COLOUR])
    n = H.sum(axis=0)
    top = np.log10(n.max())
    out = np.ones((*n.shape, 3)) * np.array([int(P.SURFACE[i:i + 2], 16) / 255 for i in (1, 3, 5)])
    which = H.argmax(axis=0)
    for q, c in enumerate(BPT_COLOUR.values()):
        m = (n > 0) & (which == q)
        a = 0.86 - 0.86 * np.clip(np.log10(np.maximum(n, 1)) / top, 0, 1) ** 1.15
        out[m] = np.array([P.lighten(c, v) for v in a[m]])
    return np.transpose(out, (1, 0, 2))


def figure_13():
    k, det, cls, ra = survey()
    r = results()["bpt"]
    raw = r["raw_errors"]
    fig = plt.figure(figsize=(12.8, 7.9))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.45, 1], hspace=0.48, wspace=0.17, left=0.055, right=0.985, top=0.85, bottom=0.125)
    ax, a, b = fig.add_subplot(gs[:, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1])
    x, y = ra.nii.to_numpy()[det], ra.oiii.to_numpy()[det]
    xe, ye = np.arange(-1.6, 0.601, 0.0125), np.arange(-1.2, 1.351, 0.0145)
    ax.imshow(bpt_image(x, y, cls[det], xe, ye), extent=(xe[0], xe[-1], ye[0], ye[-1]), aspect="auto", origin="lower", interpolation="nearest")
    ax.set_autoscale_on(False)
    bpt_lines(ax)
    ax.grid(False)
    for name, xx, yy, ha in (("star-forming", -1.53, 0.10, "left"), ("composite", 0.565, -0.86, "right"), ("Seyfert", 0.565, 1.22, "right"),
                             ("LINER", 0.565, 0.16, "right")):
        ax.text(xx, yy, name, fontsize=11.5, fontweight="bold", ha=ha, va="bottom", path_effects=P.halo(3))
        ax.text(xx, yy - 0.015, f"{100 * raw[name]:.0f}%", fontsize=10, ha=ha, va="top", color=INK2, path_effects=P.halo(3))
        dx = {"star-forming": 0.47, "composite": 0.405, "Seyfert": 0.30, "LINER": 0.235}[name]
        ax.plot([xx + dx if ha == "left" else xx - dx], [yy + 0.035], "s", ms=8, color=BPT_COLOUR[name], mec=P.SURFACE, clip_on=False)
    P.annotate(ax, "the edge of the observed\nstar-forming galaxies", (-1.0, float(bpt.kauffmann03(-1.0))), (-1.02, 0.98), ha="center", color=INK, fontsize=8)
    P.annotate(ax, "the most that\nyoung stars can do", (-0.45, float(bpt.kewley01(-0.45))), (-0.42, 0.98), ha="center", color=INK, fontsize=8)
    ax.set_xlabel("log ([N II] 6584 / H\u03b1)")
    ax.set_ylabel("log ([O III] 5007 / H\u03b2)")
    ax.set_title(f"{raw['n_lines']:,} galaxies with all four lines")
    # AGN against mass
    m = pd.read_csv(C.DERIVED_DIR / "agn_by_mass.csv")
    m = m[m.n > 150]
    for col, c, ls, lw in (("lines", MUTED, "-", 2), ("agn_of_lines", P.ORANGE, "-", 2.4), ("agn", P.ORANGE, (0, (2.2, 1.6)), 2.2)):
        a.plot(m.mass, m[col], color=c, ls=ls, lw=lw, zorder=3)
        a.fill_between(m.mass, m[col] - m[f"{col}_err"], m[col] + m[f"{col}_err"], color=P.lighten(c, 0.75), lw=0, zorder=2)
    a.set_xlim(8.6, 11.75)
    a.set_ylim(0, 1)
    a.set_yticks([0, 0.5, 1], ["0", "50%", "100%"])
    a.set_xticks([9, 10, 11], ["10$^{9}$", "10$^{10}$", "10$^{11}$"])
    a.set_title("With mass, black holes take over from young stars")
    a.text(9.25, 0.79, "all four lines detected", fontsize=8.5, va="bottom")
    a.text(10.02, 0.42, "of these: above\nthe dashed curve", fontsize=8.5, ha="right", va="center")
    a.text(10.62, 0.10, "above it, of\nall galaxies", fontsize=8.5, va="center", ha="center")
    a.set_xlabel("stars in the galaxy (solar masses)")
    # slices of distance
    ramp = [P.seq_blue()(v) for v in (0.95, 0.74, 0.54, 0.36)]
    ends = []
    for (key, row), c in zip(r["climb_in_slices"].items(), ramp):
        ms = np.array(sorted(float(v) for v in row))
        yy = np.array([row[f"{v:.1f}"]["agn"] for v in ms])
        nn = np.array([row[f"{v:.1f}"]["n"] for v in ms])
        g = (nn > 300) & (ms < 11.4)
        b.plot(ms[g] + 0.25, yy[g], color=c, lw=2.2, marker="o", ms=5, mec=P.SURFACE, mew=1)
        ends.append((ms[g][-1] + 0.25, yy[g][-1], key.replace("-", "\u2013")))
    for xx, yy, t in ends:
        b.text(xx + 0.05, yy, f"z = {t}", fontsize=8.2, va="center")
    b.set_xlim(8.6, 11.75)
    b.set_ylim(0, 0.8)
    b.set_yticks([0, 0.25, 0.5, 0.75], ["0", "25%", "50%", "75%"])
    b.set_xticks([9, 10, 11], ["10$^{9}$", "10$^{10}$", "10$^{11}$"])
    b.set_xlabel("stars in the galaxy (solar masses)")
    b.set_title("\u2026 but how many we find depends on their distance")
    fig.suptitle("What lights the gas? Young stars, or a black hole", x=0.055, y=0.975, ha="left")
    fig.text(0.055, 0.937, "Hard ultraviolet light from around a black hole makes nitrogen and oxygen shine more than young stars can. Colour: the class most galaxies "
             "of a cell belong to; deeper = more.", fontsize=9.5, color=INK2, va="top")
    P.caption(fig, f"{r['n_sample']:,} SDSS galaxies (z = 0.02\u20130.3); line fluxes of the MPA-JHU group, starlight already subtracted; lines above 3\u03c3 with their formal errors, as "
              "in Kauffmann et al. (2003).\nDashed: Kauffmann et al. (2003). Solid: Kewley et al. (2001). Seyfert and LINER are told apart with [S II], so they overlap here. Top right: "
              "every galaxy weighted by the volume in which\nSDSS could have seen it. Bottom right: share of all galaxies above the dashed curve, in four slices of redshift.", y=0.055)
    return P.save(fig, C.FIGURE_DIR / "fig13_bpt")


# --- 14. What the classes look like ----------------------------------------------------------------------------------------------

def class_stacks():
    """Median rest spectra (total, stars, gas) of each class; each galaxy scaled to 1 at 5,450-5,550 A."""
    with np.errstate(invalid="ignore", divide="ignore"):
        rs = G.rest_spectra()
        d, f, st = rs["table"], rs["flux"], rs["stars"]
        cls = bpt.plate_classes(d)
    lam = G.LAM
    m = (lam > 5450) & (lam < 5550)
    sc = np.nanmedian(st[:, m], axis=1)
    ok = sc > 0
    out = {}
    for c in ("star-forming", "composite", "Seyfert", "LINER", "no gas"):
        k = np.flatnonzero((cls == c) & ok)
        a = f[k] / sc[k, None]
        g = (f[k] - st[k]) / sc[k, None]
        n = np.isfinite(a).sum(axis=0)
        out[c] = {"n": len(k), "flux": np.where(n > 0.3 * len(k), St.nanmedian(a), np.nan), "gas": np.where(n > 0.3 * len(k), St.nanmedian(g), np.nan)}
    return out


def figure_14():
    st = class_stacks()
    lam = G.LAM
    fig = plt.figure(figsize=(12.8, 10.2))
    gs = fig.add_gridspec(5, 3, width_ratios=[2.3, 1, 1], hspace=0.16, wspace=0.06, left=0.115, right=0.985, top=0.855, bottom=0.085)
    colour = {**BPT_COLOUR, "no gas": MUTED}
    say = {"star-forming": "young stars", "composite": "a mixture", "Seyfert": "a feeding\nblack hole", "LINER": "a starved black hole,\nor old hot stars", "no gas": "old stars only,\ngas in traces"}
    marks = (("[O II]", 3728.5), ("Ca II", 3952.0), ("H\u03b4", 4102.9), ("CH", 4305.0), ("H\u03b2", 4862.7), ("[O III]", 5008.2), ("Mg b", 5176.7),
             ("Na D", 5894.6), ("[O I]", 6302.0), ("H\u03b1, [N II]", 6572.0), ("[S II]", 6725.0))
    zooms = ((4820, 5050, (("H\u03b2", 4862.7), ("[O III]", 4960.3), ("[O III]", 5008.2))),
             (6490, 6780, (("[N II]", 6549.9), ("H\u03b1", 6564.6), ("[N II]", 6585.3), ("[S II]", 6725.0))))
    for j, (c, s) in enumerate(st.items()):
        ax = fig.add_subplot(gs[j, 0])
        m = (lam > 3690) & (lam < 6880)
        y = S.gaussian_smooth(np.interp(np.arange(len(lam)), np.flatnonzero(np.isfinite(s["flux"])), s["flux"][np.isfinite(s["flux"])]), 0.8)
        ax.fill_between(lam[m], 0, y[m], color=P.lighten(colour[c], 0.72), lw=0)
        ax.plot(lam[m], y[m], color=INK, lw=0.9)
        ax.set_xlim(3690, 6880)
        ax.set_ylim(0, 1.95 if c != "no gas" else 1.5)
        ax.text(-0.015, 0.66, c, transform=ax.transAxes, ha="right", va="center", fontsize=11.5, fontweight="bold")
        ax.text(-0.015, 0.40, say[c], transform=ax.transAxes, ha="right", va="center", fontsize=8.3, color=INK2, linespacing=1.2)
        ax.text(-0.015, 0.14, f"{s['n']} galaxies", transform=ax.transAxes, ha="right", va="center", fontsize=8, color=MUTED)
        axes = [ax]
        for q, (lo, hi, _) in enumerate(zooms):
            z = fig.add_subplot(gs[j, 1 + q])
            m = (lam > lo) & (lam < hi)
            g = s["gas"][m]
            z.fill_between(lam[m], 0, g, color=P.lighten(colour[c], 0.6), lw=0)
            z.plot(lam[m], g, color=INK, lw=1.1)
            z.axhline(0, color=P.AXIS, lw=0.7)
            z.set_xlim(lo, hi)
            top = np.nanmax(g[np.isfinite(g)])
            z.set_ylim(-0.12 * top, 1.16 * top)
            z.set_xticks([4850, 4900, 4950, 5000] if q == 0 else [6550, 6600, 6650, 6700, 6750])
            z.text(0.985 if q else 0.30, 0.93, f"top: {100 * top:.{0 if top > 0.1 else 1}f}% of\nthe starlight", transform=z.transAxes, fontsize=7.2, color=MUTED,
                   ha="right" if q else "left", va="top", linespacing=1.2, path_effects=P.halo(2.5), zorder=6)
            axes.append(z)
        for q, w in enumerate(axes):
            w.set_yticks([])
            w.grid(False)
            w.spines["left"].set_visible(False)
            if j < 4:
                w.set_xticklabels([])
        for name, w in marks:
            ax.axvline(w, color=P.AXIS, lw=0.7, ls=(0, (1.5, 2.5)), zorder=0)
            if j == 0:
                ax.text(w + {"Ca II": 6}.get(name, 0), 1.02, name, transform=ax.get_xaxis_transform(), rotation=50, rotation_mode="anchor", ha="left", va="bottom", fontsize=8.3)
        for w, (_, _, mk) in zip(axes[1:], zooms):
            for name, x in mk:
                w.axvline(x, color=P.AXIS, lw=0.7, ls=(0, (1.5, 2.5)), zorder=0)
                if j == 0:
                    w.text(x + {6549.9: -9.0, 6585.3: 7.0}.get(x, 0.0), 1.02, name, transform=w.get_xaxis_transform(), rotation=50, rotation_mode="anchor", ha="left", va="bottom", fontsize=8.3)
        if j == 4:
            ax.set_xlabel("wavelength at rest (\u00c5)")
            for w in axes[1:]:
                w.set_xlabel("wavelength at rest (\u00c5)")
        if j == 0:
            ax.text(0, 1.31, "The whole light", transform=ax.transAxes, fontsize=10.5, fontweight="bold")
            axes[1].text(0, 1.31, "The gas: H\u03b2 and [O III]", transform=axes[1].transAxes, fontsize=10.5, fontweight="bold")
            axes[2].text(0, 1.31, "The gas: H\u03b1, [N II], [S II]", transform=axes[2].transAxes, fontsize=10.5, fontweight="bold")
    fig.suptitle("Five kinds of galaxy, read from their lines", x=0.02, y=0.98, ha="left")
    fig.text(0.02, 0.952, "Median spectra from our eight plates. In the gas panels every row has its own scale: only the ratios of neighbouring lines count.",
             fontsize=9.5, color=INK2, va="top")
    P.caption(fig, "Classes from our own line fluxes (Kauffmann et al. 2003; Kewley et al. 2001; Kewley et al. 2006 for Seyfert against LINER). Every galaxy scaled to the same starlight at "
              "5,500 \u00c5; gas = spectrum minus fitted stars.\nThe tallest lines on the left are cut off. The bump at 4,920 \u00c5 in the last row is no line but a 2% mismatch of our star fit.", y=0.04)
    return P.save(fig, C.FIGURE_DIR / "fig14_five_kinds_of_galaxy")


# --- 15. The 4000 A break ---------------------------------------------------------------------------------------------------------------

def figure_15():
    k, _, _, _ = survey()
    r = results()["break"]
    t, flux = library()
    fig = plt.figure(figsize=(12.8, 8.8))
    gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.17, left=0.055, right=0.985, top=0.86, bottom=0.095)
    a, b, c, d = (fig.add_subplot(gs[i, j]) for i, j in ((0, 0), (0, 1), (1, 0), (1, 1)))
    # (a) young and old galaxies around the break
    rs = G.rest_spectra()
    tb, f = rs["table"], rs["flux"]
    lam = G.LAM
    m = (lam > 3790) & (lam < 4180)
    nu = (lam / 4050.0) ** 2                                              # the break is defined per unit frequency
    ref = (lam > 4000) & (lam < 4100)
    sel = (("old: D4000 above 1.9", (tb.D4000n_stars > 1.9), P.ORANGE), ("young: D4000 below 1.2", (tb.D4000n_stars < 1.2), P.BLUE))
    for name, g, col in sel:
        q = np.flatnonzero(g.to_numpy())
        y = f[q] * nu
        y = y / np.nanmean(y[:, ref], axis=1)[:, None]
        a.plot(lam[m], St.nanmedian(y)[m], color=col, lw=1.6, label=f"{name} ({len(q)} galaxies)")
    for lo, hi in ((3850, 3950), (4000, 4100)):
        a.axvspan(lo, hi, color=P.WASH, lw=0, zorder=0)
        a.text(0.5 * (lo + hi), 1.235, f"{lo:,}\u2013{hi:,}", ha="center", va="top", fontsize=8, color=INK2)
    a.set_xlim(3790, 4180)
    a.set_ylim(0.2, 1.26)
    a.set_yticks([0.5, 1], ["half", "1"])
    a.set_xlabel("wavelength at rest (\u00c5)")
    a.set_ylabel("light per frequency")
    a.set_title("The break: light right of 4,000 \u00c5 over light left of it")
    a.legend(loc="lower right", fontsize=8.5)
    # (b) stars
    ok = St.clean(t) & np.isfinite(t.D4000n).to_numpy()
    teff = St.corrected_temperature(t)
    hot, cool = 26_000, 3_900
    met = t.feh.to_numpy()
    for lab, g, col in (("[Fe/H] above \u22120.3", met > -0.3, P.ORANGE), ("[Fe/H] below \u22121", met < -1, P.BLUE)):
        q = ok & g & (teff > cool) & (teff < hot)
        b.scatter(teff[q], t.D4000n[q], s=6, color=P.lighten(col, 0.35), lw=0, label=f"{lab} ({q.sum():,} stars)")
    temperature_axis(b, hot, cool, (20_000, 15_000, 10_000, 8_000, 7_000, 6_000, 5_000, 4_000))
    b.set_ylim(0.8, 3.3)
    b.set_xlabel("surface temperature of a star (K)")
    b.set_ylabel("D4000")
    b.set_title("Cool stars have it, hot stars do not")
    b.legend(loc="upper left", fontsize=8.5, handletextpad=0.2, markerscale=2)
    # (c) the clock
    tracks = json.loads((C.DERIVED_DIR / "ageing.json").read_text())
    ramp = {"-1.0": 0.36, "-0.5": 0.55, "0.0": 0.75, "0.25": 0.97}
    names = {"-1.0": "1/10 \u00d7", "-0.5": "1/3 \u00d7", "0.0": "1 \u00d7", "0.25": "1.8 \u00d7 the\nSun's metals"}
    for key, v in ramp.items():
        x, y = np.array(tracks[key]["log_age"]), np.array(tracks[key]["D4000n"])
        c.plot(x, y, color=P.seq_blue()(v), lw=2.2)
        c.text(x[-1] + 0.03, y[-1], names[key], fontsize=8.5, va="center")
    c.axhline(1.5, color=INK2, lw=0.9, ls=(0, (3, 2)))
    c.text(7.05, 1.52, "1.5", fontsize=8, color=INK2, va="bottom")
    c.set_xlim(7, 10.95)
    c.set_ylim(0.8, 2.45)
    c.set_xticks([7, 8, 9, 10], ["10 million", "100 million", "1 billion", "10 billion"])
    c.set_xlabel("age of the stars (years)")
    c.set_ylabel("D4000")
    c.set_title("A clock, but one that also runs on metals (MODEL)")
    # (d) colour
    g = (k.d4000_n > 0.8) & (k.d4000_n < 2.6) & (k.d4000_n_err < 0.05) & (k.gr_rest > 0) & (k.gr_rest < 1.2)
    H, xe, ye = np.histogram2d(k.gr_rest[g], k.d4000_n[g], (np.linspace(0.05, 1.05, 141), np.linspace(0.95, 2.25, 141)))
    from matplotlib.colors import LogNorm
    im = d.imshow(np.where(H.T > 1, H.T, np.nan), extent=(xe[0], xe[-1], ye[0], ye[-1]), aspect="auto", origin="lower", cmap=P.seq_blue(),
                  norm=LogNorm(2, H.max()), interpolation="nearest")
    d.grid(False)
    cb = fig.colorbar(im, ax=d, pad=0.015, fraction=0.04)
    cb.outline.set_visible(False)
    cb.set_label("galaxies per cell", fontsize=8)
    d.set_xlabel("colour of the whole galaxy, g \u2212 r (blue \u2192 red)")
    d.set_ylabel("D4000 of its centre")
    d.set_title(f"{r['n']:,} galaxies: two populations (rank correlation {r['rho_colour']:.2f})")
    d.text(0.12, 1.72, "young, still\nmaking stars", fontsize=9, ha="left")
    P.annotate(d, "", (0.42, 1.3), (0.27, 1.69))
    d.text(0.62, 2.10, "old", fontsize=9, ha="center")
    P.annotate(d, "", (0.74, 1.93), (0.645, 2.085))
    fig.suptitle("The 4,000 \u00c5 break: old stars announce themselves", x=0.055, y=0.975, ha="left")
    fig.text(0.055, 0.937, "Lines of calcium, iron and other metals crowd just below 4,000 \u00c5 in cool stars. Hot stars lack them, and hot stars are the first to die.",
             fontsize=9.5, color=INK2, va="top")
    P.caption(fig, "D4000 = mean light per frequency at 4,000\u20134,100 \u00c5 over that at 3,850\u20133,950 \u00c5 (Balogh et al. 1999). Model: MIST isochrones dressed in real MaStar spectra, all stars born "
              "at once.\nGalaxies: MPA-JHU values, 3\u2033 fibre; colours corrected for redshift and Milky Way dust, not for dust in the galaxy.", y=0.035)
    return P.save(fig, C.FIGURE_DIR / "fig15_4000_break")


FIGURES = {1: figure_1, 2: figure_2, 3: figure_3, 4: figure_4, 5: figure_5, 6: figure_6, 7: figure_7, 8: figure_8,
           9: figure_9, 10: figure_10, 11: figure_11, 12: figure_12, 13: figure_13,
           14: figure_14, 15: figure_15}


def main(argv=None) -> int:
    P.use_style()
    argv = sys.argv[1:] if argv is None else argv
    for k in [int(a) for a in argv] or FIGURES:
        print(f"  figure {k}: {', '.join(Path(f).name for f in FIGURES[k]())}", flush=True)
    return 0


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    sys.exit(main())
