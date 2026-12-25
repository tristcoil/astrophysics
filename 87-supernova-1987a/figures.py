"""The figures. Each `fig_*` function writes one PNG + SVG pair to figures/.

    python figures.py               # all figures
    python figures.py ring debris   # only those whose names contain these words
"""

from __future__ import annotations

import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy import ndimage as ndi  # noqa: E402

import combine as M  # noqa: E402
import config as C  # noqa: E402
import necklace as N  # noqa: E402
import outside  # noqa: E402
import photometry as P  # noqa: E402
import pictures  # noqa: E402
import plotstyle as S  # noqa: E402

GLOW = [pe.withStroke(linewidth=2.4, foreground="black")]
LY = C.DISTANCE_KPC * 1e3 / 206264.806 * 3.26156              # light-years per arcsec at the supernova


def _json(name: str) -> dict:
    return json.loads((C.WORK / f"{name}.json").read_text())


def _out(name: str):
    C.FIGURES.mkdir(parents=True, exist_ok=True)
    return C.FIGURES / name


# --- pieces ------------------------------------------------------------------------------------------------------

def sky(ax, img: np.ndarray, half: float, title: str = "", note: str = "", **k) -> None:
    """A picture in arcseconds from the ring's centre: north up, east left."""
    k = dict(interpolation="nearest") | k
    ax.imshow(img, extent=(half, -half, -half, half), origin="lower", **k)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    if title:
        ax.set_title(title, fontsize=9, pad=4)
    if note:
        ax.text(0.035, 0.035, note, transform=ax.transAxes, color="white", fontsize=7.5, va="bottom", path_effects=GLOW)


def bar(ax, half: float, arcsec: float, label: str | None = None, where=(0.95, 0.06), color="white") -> None:
    """Scale bar with its length on the sky and in light-years."""
    x = half - where[0] * 2 * half
    y = -half + where[1] * 2 * half
    ax.plot([x + arcsec, x], [y, y], "-", color=color, lw=2, solid_capstyle="butt", path_effects=GLOW if color == "white" else None)
    ax.text(x, y + 0.035 * half, label or f"{arcsec:g}″ = {arcsec * LY:.2g} light-years", color=color, ha="right", va="bottom", fontsize=7.5, path_effects=GLOW if color == "white" else None)


def compass(ax, half: float, where=(0.12, 0.8), size: float = 0.16, color="white") -> None:
    x, y, s = half - where[0] * 2 * half, -half + where[1] * 2 * half, size * half
    for lab, dx, dy in (("N", 0, 1), ("E", 1, 0)):
        ax.annotate("", (x + s * dx, y + s * dy), (x, y), arrowprops=dict(arrowstyle="-|>", color=color, lw=1.1, shrinkA=0, shrinkB=0, mutation_scale=7))
        ax.text(x + 1.4 * s * dx, y + 1.4 * s * dy, lab, color=color, ha="center", va="center", fontsize=7.5, path_effects=GLOW)


def years(ax, lo: float, hi: float, step: int = 5, label: str = "days since the explosion", names: bool = True) -> None:
    """Days along the bottom, the calendar along the top edge of the panel."""
    ax.set_xlim(lo, hi)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    if label:
        ax.set_xlabel(label)
    y0 = int(np.ceil(C.year_of(lo) / step) * step)
    for y in range(y0, int(C.year_of(hi)) + 1, step):
        d = (y - 2000.0) * 365.25 + 51544.5 - C.MJD0
        ax.plot([d, d], [1, 1.012], transform=ax.get_xaxis_transform(), color=S.AXIS, lw=0.8, clip_on=False)
        if names:
            ax.text(d, 1.02, str(y), transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=7.5, color=S.MUTED)


def date_of(day: float) -> str:
    from astropy.time import Time
    return Time(day + C.MJD0, format="mjd").strftime("%Y %b")


# --- 1. What is what ---------------------------------------------------------------------------------------------

def level(x: np.ndarray, top: float, soft: float) -> np.ndarray:
    """Brightness -> 0..1: straight for the faintest parts, compressed (asinh) above."""
    return np.clip(np.arcsinh(np.clip(x, 0, None) / top / soft) / np.arcsinh(1 / soft), 0, 1)


def three_colours(epoch: str, half: float, bands: str = "HOB", tops=(2.0e-14, 8e-15, 3.4e-15), softs=(0.006, 0.03, 0.02)) -> np.ndarray:
    """A colour picture straight from the mosaics: hydrogen and nitrogen red, oxygen green, blue light blue."""
    c, h, out = C.NPIX // 2, int(half / C.SCALE), []
    for b, top, soft in zip(bands, tops, softs):
        img = M.load(epoch, b)
        x = img[c - h:c + h + 1, c - h:c + h + 1] - P.background(img)[0]
        bad = ~np.isfinite(x)                                                        # single lost pixels: from the neighbours; cores of bright stars: white
        near = ndi.generic_filter(np.where(bad, np.nan, x), np.nanmedian, 5) if bad.any() else x
        out.append(level(np.where(bad, np.where(np.isfinite(near), near, top), x), top, soft))
    return np.stack(out, -1)


def label(ax, text: str, at, to, ha="center", va="center", size: float = 8) -> None:
    """White words on a picture, with a thin line to the thing they name."""
    ax.annotate(text, xy=at, xytext=to, color="white", fontsize=size, ha=ha, va=va, path_effects=GLOW, linespacing=1.25,
                arrowprops=dict(arrowstyle="-", color="white", lw=0.8, shrinkA=1, shrinkB=3))


def fig_names() -> None:
    """The neighbourhood and the ring in 2022, with everything named that the project measures."""
    S.use_style()
    fig, ax = plt.subplots(1, 2, figsize=(11.2, 5.75), gridspec_kw=dict(wspace=0.03, left=0.01, right=0.99, top=0.92, bottom=0.01))
    H = 3.3
    sky(ax[0], three_colours("2022-09-05", H), H, "The neighbourhood, September 2022")
    bar(ax[0], H, 1.0)
    compass(ax[0], H, (0.12, 0.1))
    label(ax[0], "the ring", (-0.75, 0.42), (-2.45, 0.35))
    label(ax[0], "northern outer ring", (0.55, 2.38), (1.7, 2.85))
    label(ax[0], "southern outer ring", (0.05, -2.36), (0.75, -2.95))
    label(ax[0], "Star 2", (-1.75, 2.2), (-2.65, 2.75))
    label(ax[0], "Star 3", (1.45, -0.85), (2.75, -0.95))
    label(ax[0], "red haze: hydrogen of the debris\ncrashing into its surroundings", (0.95, 0.55), (1.95, 1.35))
    h = 1.3
    sky(ax[1], three_colours("2025-08-31", h, tops=(1.4e-14, 5e-15, 3.4e-15), softs=(0.02, 0.05, 0.03)), h, "The ring, August 2025")
    bar(ax[1], h, 0.5)
    label(ax[1], "debris of the star", (0.02, 0.12), (0.38, 0.34))
    label(ax[1], "hot spots", (0.34, 0.60), (0.72, 0.95))
    ax[1].annotate("", xy=(0.02, 0.625), xytext=(0.62, 0.93), arrowprops=dict(arrowstyle="-", color="white", lw=0.8, shrinkA=4, shrinkB=3))
    label(ax[1], "brightening since 2022\nin oxygen light", (-0.5, -0.58), (0.0, -1.08))
    label(ax[1], "new light\noutside the ring", (-0.95, -0.47), (-1.02, -0.02), size=7.5)
    ax[1].plot(0, 0, "+", color="white", ms=9, mew=1.2, path_effects=GLOW)
    label(ax[1], "centre: Webb sees argon glow here,\nmost likely lit by a neutron star", (0.01, -0.02), (0.36, -0.28))
    S.save(fig, _out("fig01_names"))


NOTES = {2770: "quiet ring; the blue dot, lower\nright, is a star in front of it", 4001: "the first hot spot, upper left", 5402: "more spots, mostly in the east;\ndebris at its darkest", 6122: "the west follows", 7226: "a full necklace",
         8328: "the ring at its brightest", 9975: "debris 3.6 times as wide as in 1994", 11119: "debris at its brightest", 12598: "fading ring, new lights outside", 14069: "the southwest brightens again"}


def fig_portrait() -> None:
    """The ring at ten dates, all on one brightness scale."""
    S.use_style()
    days = [2770, 4001, 5402, 6122, 7226, 8328, 9975, 11119, 12598, 14069]
    fig, ax = plt.subplots(2, 5, figsize=(11.2, 5.0), gridspec_kw=dict(wspace=0.03, hspace=0.16, left=0.01, right=0.99, top=0.86, bottom=0.01))
    for a, d in zip(ax.ravel(), days):
        sky(a, pictures.on(d), pictures.HALF, f"{date_of(d)}  ·  day {d:,}", NOTES.get(d, ""))
    bar(ax[0, 0], pictures.HALF, 0.5, None, (0.95, 0.9))
    fig.suptitle("Thirty-one years, one brightness scale: the same light gets the same colour in every picture", x=0.01, ha="left", y=0.975, fontsize=11)
    S.save(fig, _out("fig02_portrait"))


# --- 2. Light curves ----------------------------------------------------------------------------------------------

def dots(ax, x, y, colour, size: float = 6.5, hollow=None, **k) -> None:
    """Measurements: a dot with a thin rim in the page's colour, so that neighbours stay apart; hollow ones are open."""
    x, y = np.asarray(x), np.asarray(y)
    hollow = np.zeros(len(x), bool) if hollow is None else np.asarray(hollow)
    ax.plot(x[~hollow], y[~hollow], "o", color=colour, ms=size, mec=S.SURFACE, mew=0.9, zorder=3, **k)
    if hollow.any():
        ax.plot(x[hollow], y[hollow], "o", mfc=S.SURFACE, mec=colour, ms=size - 0.8, mew=1.5, zorder=3)


def ring_curves() -> dict:
    """Four kinds of light of the ring, each as a share of its own greatest value: days, points, smooth curve."""
    import lightcurves as L
    import xray
    X, out = _json("xray"), {}
    for name, band, colour in (("red", "R", S.C_RING), ("oxygen", "O", S.C_OXYGEN)):
        s = L.series(band, "ring")
        t = np.arange(s["day"][0], s["day"][-1] + 1, 10.0)
        y = np.exp(s["predict"](t)[0]) * s["red"]
        pk = L.peak(s, 6000, 11000)
        out[name] = dict(day=s["day"], y=s["flux"] / pk["flux"], t=t, curve=y / pk["flux"], colour=colour, peak=pk["day"], new=np.zeros(len(s["day"]), bool))
    for name, colour in (("soft", S.C_SOFT), ("hard", S.C_HARD)):
        j = X[name]
        f, _ = xray.smooth(j)
        d = np.array(j["day"])
        t = np.arange(d[0], d[-1] + 1, 10.0)
        out[name] = dict(day=d, y=np.array(j["flux"]) / j["peak_flux"], t=t, curve=f(t) / j["peak_flux"], colour=colour, peak=j["peak_day"], new=np.array(j["ours"]))
    return out


def fig_light_curves() -> None:
    """The ring in red light, in oxygen light, and in soft and hard X-rays, each as a share of its own maximum."""
    S.use_style()
    fig, ax = plt.subplots(figsize=(10.6, 5.1))
    V = ring_curves()
    for name, v in V.items():
        ax.plot(v["t"], 100 * v["curve"], "-", color=v["colour"], lw=2, zorder=2)
        dots(ax, v["day"], 100 * v["y"], v["colour"], hollow=v["new"])
    j = _json("xray")
    for name in ("soft", "hard"):                                   # error bars where they matter: our own X-ray points
        d, y, e, new = (np.array(j[name][k]) for k in ("day", "flux", "err", "ours"))
        top = j[name]["peak_flux"] / 100
        ax.errorbar(d[new], y[new] / top, e[new] / top, fmt="none", ecolor=V[name]["colour"], elinewidth=1.0, zorder=1)
    r5 = lambda v: f"{5 * round(v / 5):,}"  # noqa: E731
    for name, text, ha, dx in (("oxygen", "oxygen light\npeaks on day {}", "right", 70), ("red", "red light\nday {}", "left", -70), ("soft", "soft X-rays\nday {}", "center", 0), ("hard", "hard X-rays\nno fall yet", "center", 0)):
        x = V[name]["peak"]
        ax.plot([x, x], [106.5, 110.5], "-", color=V[name]["colour"], lw=3, solid_capstyle="butt")
        ax.text(x + dx, 112, text.format(r5(x)), ha=ha, va="bottom", fontsize=8, color=S.INK_SECONDARY, linespacing=1.2)
    S.annotate(ax, "the glow left by the flash\nof 1987, still fading", (3050, 28.5), (2480, 58), ha="left", va="center")
    S.annotate(ax, "the southwest\nbrightens", (14040, 32.5), (13450, 12.5), ha="center", va="center")
    ax.axhline(0, color=S.AXIS, lw=0.8)
    years(ax, 2300, 14600, names=False)
    for y in range(1995, 2026, 5):
        ax.text((y - 2000.0) * 365.25 + 51544.5 - C.MJD0, 126.5, str(y), ha="center", va="bottom", fontsize=7.5, color=S.MUTED)
    ax.set_ylim(0, 126)
    ax.set_yticks([0, 25, 50, 75, 100], ["0", "25", "50", "75", "100%"])
    ax.set_ylabel("brightness, share of its own maximum")
    ax.set_title("One blast wave, four kinds of light: they peak one after the other", pad=22)
    S.save(fig, _out("fig03_light_curves"))


# --- 3. The necklace ---------------------------------------------------------------------------------------------

ORANGES = matplotlib.colors.LinearSegmentedColormap.from_list("ring", ["#fcf3ee", "#f9d3c2", "#f3a583", "#eb6834", "#b8441a", "#6d2208", "#2f0d02"])


def edges(day: np.ndarray, widest: float = 260.0) -> np.ndarray:
    """Borders of the columns of a map with one column per visit: half way to the neighbours."""
    mid = 0.5 * (day[1:] + day[:-1])
    return np.r_[day[0] - min(widest, mid[0] - day[0]), mid, day[-1] + min(widest, day[-1] - mid[-1])]


def fig_necklace() -> None:
    """Angle around the ring against time: every hot spot is a streak that starts when the blast wave arrives."""
    S.use_style()
    import beads
    B = _json("beads")
    m = beads.polar_maps("R")
    f = np.array([N.per_degree(p) for p in m["maps"]]) * (beads.camera_factors("R") * P.deredden("F625W"))[:, None]
    fig = plt.figure(figsize=(11.2, 6.3))
    gs = fig.add_gridspec(2, 2, width_ratios=[4.3, 1], height_ratios=[1, 0.022], wspace=0.05, hspace=0.36)
    ax, bx = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    top = f.max()
    im = ax.pcolormesh(edges(m["day"]), np.arange(361), f.T / top, cmap=ORANGES, norm=matplotlib.colors.LogNorm(0.04, 1.0), rasterized=True)
    h = B["R"]["beads"]
    phi = np.array(B["spots"]["phi"])
    ax.plot([q["half_day"] for q in h], phi, "o", mfc="none", mec=S.INK, ms=5.5, mew=1.1, label="half-way up")
    ax.plot([q["peak_day"] for q in h], phi, "o", color="white", mec=S.INK, ms=5.5, mew=0.9, label="brightest")
    ax.legend(loc="upper left", bbox_to_anchor=(-0.01, -0.1), ncols=2, handletextpad=0.3)
    ax.set_yticks([0, 45, 90, 135, 180, 225, 270, 315, 360], ["north", "", "east", "", "south", "", "west", "", "north"])
    ax.set_ylim(360, 0)
    ax.grid(False)
    years(ax, 2510, 14330)
    ax.set_ylabel("direction from the centre, in the ring's plane")
    ax.set_title("The necklace, unrolled: each streak is a hot spot", pad=20)
    S.annotate(ax, "a star in front of the ring", (3300, 220), (2720, 243), color=S.INK, va="center")
    box = gs[1, 0].get_position(fig)
    cb = fig.colorbar(im, cax=fig.add_axes([box.x0 + 0.45 * box.width, box.y0, 0.55 * box.width, box.height]), orientation="horizontal")
    cb.set_ticks([0.05, 0.1, 0.2, 0.5, 1.0], labels=["5%", "10%", "20%", "50%", "100%"])
    cb.outline.set_visible(False)
    cb.set_label("red light per degree, share of the brightest", fontsize=8)
    left = 100 * np.array([q["last_share"] for q in h])
    bx.hlines(phi, 0, left, color=S.C_RING, lw=2)
    dots(bx, left, phi, S.C_RING, 7)
    bx.set_ylim(360, 0)
    bx.set_yticks([0, 45, 90, 135, 180, 225, 270, 315, 360], [""] * 9)
    bx.set_xlim(0, 100)
    bx.set_xticks([0, 50, 100], ["0", "50", "100%"])
    bx.set_xlabel("left in August 2025,\nshare of its own peak")
    S.save(fig, _out("fig04_necklace"))


# --- 4. How fast does the ring grow? -----------------------------------------------------------------------------------

def fig_expansion() -> None:
    """The ring's radius under three definitions, the X-ray ring's radius, and the profile that explains the difference."""
    S.use_style()
    X, pics = _json("expansion")["R"], _json("xray")["pictures"]
    day = np.array(X["day"])
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.2, 5.1), gridspec_kw=dict(width_ratios=[1.38, 1], wspace=0.44))
    r, g = pics["rows"], pics["growth"]
    ax.plot([6000, 14300], 1e3 * np.polyval(g["line"], [6000, 14300]), "-", color=S.C_SOFT, lw=1.6)
    dots(ax, [q["day"] for q in r], [1e3 * q["radius"] for q in r], S.C_SOFT)
    ax.text(14450, 970, f"X-ray ring\n{g['speed']:,.0f} ± {g['e_speed']:.0f} km/s", va="center", fontsize=8.5, color=S.INK_SECONDARY, linespacing=1.3)
    for key, name, colour, y in (("gauss", "broad bell curve", S.INK_SECONDARY, 872), ("centroid", "centre of the light", S.MUTED, 846), ("ridge", "crest of the ring", S.C_RING, 818)):
        a = np.array(X["a"][key])
        m = (day > 7700) & np.isfinite(a)
        ax.plot([7700, 14100], np.polyval(np.polyfit(day[m], a[m], 1), [7700, 14100]), "-", color=colour, lw=1.6, zorder=2)
        dots(ax, day, a, colour, 6)
        v, e = X["speed"][key]["7700-14100"]
        ax.text(14450, y, f"{name}\n{v:,.0f} ± {e:.0f} km/s", va="center", fontsize=8.5, color=S.INK_SECONDARY, linespacing=1.3)
    ax.text(11000, 768, "red light: the same ring,\nthree ways to define its radius", fontsize=8, color=S.INK_SECONDARY, va="center", ha="center")
    years(ax, 4850, 14330)
    ax.set_ylabel("radius of the ring, thousandths of an arcsecond")
    ax.set_title("How fast does the ring grow? Ask what grows", pad=20)
    rho = np.array(X["rho"])
    for d, colour in ((8328, "#f3a583"), (11119, "#eb6834"), (14070, "#6d2208")):
        i = int(np.argmin(np.abs(day - d)))
        y = np.array(X["profile"][i])
        bx.plot(1e3 * rho, 100 * y / y[(rho > 0.7) & (rho < 0.95)].max(), "-", color=colour, lw=2, label=date_of(day[i]))
    bx.set_xlim(560, 1400)
    bx.set_ylim(0, 108)
    bx.set_yticks([0, 25, 50, 75, 100], ["0", "25", "50", "75", "100%"])
    bx.set_xlabel("distance from the centre, thousandths of an arcsecond")
    bx.set_xticks([600, 800, 1000, 1200, 1400], ["600", "800", "1,000", "1,200", "1,400"])
    bx.set_title("The ring's average profile", pad=20)
    bx.legend(title=None, loc="upper right")
    S.annotate(bx, "new light outside grows:\na shoulder, not a motion", (985, 36), (1040, 62), va="center")
    S.save(fig, _out("fig05_expansion"))


# --- 5. New lights outside the ring ------------------------------------------------------------------------------

def fig_outside() -> None:
    """What appeared outside the ring since 2009, and when."""
    S.use_style()
    X = _json("outside")
    day, spots = np.array(X["day"]), X["spots"]
    fig = plt.figure(figsize=(11.2, 6.1))
    gs = fig.add_gridspec(2, 1, left=0.01, right=0.33, top=0.93, bottom=0.01, hspace=0.1)
    H = 1.3
    d_, pol = outside.frames("R")
    g = np.linspace(-H, H, 261)
    phi, rho = N.from_sky(*np.meshgrid(-g, g), **N.GEOMETRY)
    at = [(rho - outside.RHO[0]) / 0.01, phi / 0.5]
    for i, (m, name) in enumerate((((d_ < 9000), "2009 and 2011"), ((d_ > 11300) & (d_ < 13100), "2018 to 2022"))):
        a = fig.add_subplot(gs[i])
        d = ndi.map_coordinates(np.pad(pol[m].mean(0), ((0, 0), (0, 4)), mode="wrap"), at, order=1, cval=0.0)
        sky(a, np.where(rho < 0.985, np.nan, d) / 1e-17, H, f"{name}, red light", cmap="gray", vmin=-0.8, vmax=4.5)
        a.set_facecolor("#3a3a38")
        for j, s in enumerate(spots):
            n = np.hypot(s["e"], s["n"])
            a.plot(s["e"], s["n"], "o", mfc="none", mec=S.C_RING, ms=11, mew=1.4)
            a.text(s["e"] * (1 + 0.17 / n), s["n"] * (1 + 0.17 / n), str(j + 1), color="white", fontsize=8, ha="center", va="center", path_effects=GLOW)
    a.text(0, 0, "the ring itself\nis masked", color="white", fontsize=7.5, ha="center", va="center")
    bar(a, H, 0.5, None, (0.95, 0.05))
    gr = fig.add_gridspec(4, 2, left=0.41, right=0.99, top=0.88, bottom=0.09, hspace=0.42, wspace=0.14)
    sd = np.array([s["noise"] for s in spots])                                         # error of one visit
    for j, s in enumerate(spots):
        a = fig.add_subplot(gr[j % 4, j // 4])
        y = np.array(s["flux"]) * 1e19
        a.axhspan(-sd[j] * 1e19, sd[j] * 1e19, color=S.GRID, lw=0)
        a.plot(day, y, "-", color=S.C_RING, lw=1.6)
        dots(a, day, y, S.C_RING, 5.5)
        a.axvline(s["on"], color=S.INK_SECONDARY, lw=1.0, ls=(0, (3, 2)))
        a.set_ylim(-1.2, max(5.6, 1.12 * y.max()))
        years(a, 8150, 14250, label="days since the explosion" if j % 4 == 3 else "", names=j % 4 == 0)
        a.set_xticks([9000, 10000, 11000, 12000, 13000, 14000])
        if j % 4 != 3:
            a.tick_params(labelbottom=False)
        a.text(0.012, 0.95, f"{j + 1}", transform=a.transAxes, fontsize=9, fontweight="bold", va="top")
    fig.text(0.375, 0.485, "brightness, 10⁻¹⁹ erg/s/cm²/Å", rotation=90, va="center", ha="center", fontsize=9, color=S.INK_SECONDARY)
    fig.text(0.41, 0.965, "Lights outside the ring that were not there in 2009", fontsize=11, fontweight="bold", va="center")
    S.save(fig, _out("fig06_outside"))


# --- 6. Something new in the southwest ---------------------------------------------------------------------------------

def fig_southwest() -> None:
    """One stretch of the ring brightens in oxygen light while everything else fades."""
    S.use_style()
    X = _json("southwest")
    O = X["O"]
    fig = plt.figure(figsize=(11.2, 7.3))
    gs = fig.add_gridspec(1, 4, left=0.01, right=0.99, top=0.93, bottom=0.565, wspace=0.03)
    H = 1.15
    for j, k in enumerate(("2018-07-08_O", "2021-08-21_O", "2023-09-23_O", "2025-08-31_O")):
        a = fig.add_subplot(gs[j])
        img = M.load(k[:10], "O")
        h, c = int(H / C.SCALE), C.NPIX // 2
        d = np.nan_to_num(img[c - h:c + h + 1, c - h:c + h + 1] - P.background(img)[0])
        sky(a, level(d, 5.5e-15, 0.05), H, f"{date_of(O['day'][O['keys'].index(k)])}", cmap="gray", vmin=0, vmax=1)
        t = np.arange(203, 234.0)
        for r in (0.605, 1.09):
            a.plot(*N.to_sky(t, r), "-", color=S.C_OXYGEN, lw=1.4)
        for q in (203, 233):
            a.plot(*N.to_sky(q, np.array([0.605, 1.09])), "-", color=S.C_OXYGEN, lw=1.4)
        if j == 0:
            bar(a, H, 0.5, None, (0.95, 0.05))
    ax = fig.add_axes([0.065, 0.075, 0.5, 0.385])
    day = np.array(O["day"])
    for q in O["other_ratios"]:
        ax.plot(day, q, "-", color=S.AXIS, lw=0.9)
    ax.plot(day, O["ratio"], "-", color=S.C_OXYGEN, lw=2)
    dots(ax, day, O["ratio"], S.C_OXYGEN, 7.5)
    S.annotate(ax, "the southwest stretch", (13500, 1.82), (11650, 2.45), ha="center")
    S.annotate(ax, "19 other stretches\nof the ring", (13850, 0.62), (13250, 0.24), ha="center", va="center")
    years(ax, 8150, 14250)
    ax.set_ylim(0, 3.5)
    ax.set_yticks([0, 1, 2, 3], ["0", "1×", "2×", "3×"])
    ax.set_ylabel("oxygen light relative to the rest\nof the ring, 2018 to 2021 = 1")
    bx = fig.add_axes([0.665, 0.075, 0.325, 0.385])
    ex, w = np.array(O["excess"]) * 1e17, np.array(O["wander"]) * 1e17
    m = day > 12500
    t = np.linspace(12850, 14150, 50)
    late = day > 12900
    c = np.polyfit(day[late] - 13500, np.log(ex[late]), 1, w=ex[late] / np.hypot(w[late], 0.05 * ex[late]))
    bx.plot(t, np.exp(np.polyval(c, t - 13500)), "-", color=S.C_OXYGEN, lw=1.6)
    bx.errorbar(day[m], ex[m], w[m], fmt="none", ecolor=S.C_OXYGEN, elinewidth=1.2)
    dots(bx, day[m], ex[m], S.C_OXYGEN, 7.5)
    bx.set_yscale("log")
    bx.set_ylim(0.3, 25)
    bx.set_yticks([0.5, 1, 2, 5, 10, 20], ["0.5", "1", "2", "5", "10", "20"])
    bx.minorticks_off()
    years(bx, 12450, 14250, step=1)
    bx.set_xticks([12500, 13000, 13500, 14000])
    bx.set_ylabel("the new light alone,\n10⁻¹⁷ erg/s/cm²/Å")
    bx.text(13750, 1.15, f"grows by a factor of e\nevery {X['efold_days']:.0f} ± {X['e_efold_days']:.0f} days", fontsize=8, color=S.INK_SECONDARY, ha="center", va="center")
    fig.text(0.01, 0.985, "Since 2022 the southwest shines up again, in oxygen light", fontsize=11, fontweight="bold", va="center")
    S.save(fig, _out("fig07_southwest"))


# --- 7. What arrived there -------------------------------------------------------------------------------------------

def knots_map(half: float = 1.15) -> tuple[np.ndarray, tuple]:
    """MUSE, spring 2023: the ring in hydrogen light (grey) and oxygen at the speeds of knots 1 and 2 (green-blue)."""
    import arrival as A
    import webb as W
    X = _json("arrival")["muse"]
    red, blue = A.muse("red"), A.muse("blue")
    h = W.line_map(red, A.H_ALPHA, -700, 700, ((-6500, -5500), (9000, 10500)))
    d, v = A.flat(blue, A.O3, ((700, 1000), (2700, 3000), (4200, 6500)))
    o = [d[(v >= a) & (v <= b)].sum(0) for a, b in ((1200, 2650), (3100, 3950))]
    # both on one grid; the blue half of the cube sits a few hundredths of an arcsec off the red half (the Earth's air)
    g = np.arange(-half, half + 1e-6, 0.0125)
    E, Nn = np.meshgrid(-g, g)
    on = lambda c, img, s: ndi.map_coordinates(np.nan_to_num(img), [(Nn - (c.n[0] + s[1])) / c.scale, (E - (c.e[0] + s[0])) / (c.e[1] - c.e[0])], order=1)  # noqa: E731
    shift_red = W.register(red, h, "2023-09-23", "R", (1.78, 0.33), 2)
    grey = on(red, h, (shift_red["e"], shift_red["n"]))
    grey = level(grey, np.nanpercentile(grey, 99.7), 0.15) * 0.62
    rgb = np.stack([grey] * 3, -1)
    for img, k in zip(o, "12"):
        x = on(blue, img, X["shift"])
        q = X["knots"][k]
        x = np.clip(x / x[np.hypot(E - q["e"], Nn - q["n"]) < 0.03].mean(), 0, 1) ** 1.2 * np.exp(-0.5 * (np.hypot(E - q["e"], Nn - q["n"]) / 0.16) ** 6)
        rgb = rgb * (1 - x[..., None]) + x[..., None] * np.array([0.25, 0.95, 0.72])
    return np.clip(rgb, 0, 1), (half, -half, -half, half)


def fig_arrival() -> None:
    """What the new light in the southwest is: knots of the star's inside, reaching the ring."""
    import arrival as A
    S.use_style()
    X = _json("arrival")
    fig = plt.figure(figsize=(11.2, 10.0))
    fig.text(0.01, 1.005, "The new light is oxygen, sulphur, argon and calcium from inside the star", fontsize=11, fontweight="bold", va="center")
    # where
    H = 1.15
    ax = fig.add_axes([0.01, 0.565, 0.355, 0.3976])
    rgb, ext = knots_map(H)
    sky(ax, rgb, H)
    c = A.scan("g395h", "2025")
    d, v = A.flat(c, 4.52920, A.SIDES)
    img = np.nansum(d[(v > 1900) & (v < 2700)], 0)
    q = X["knot3"]
    E, Nn = np.meshgrid(c.e, c.n)
    img = np.where(np.hypot(E - q["e"], Nn - q["n"]) < 0.3, img, 0)
    fine = np.arange(-0.35, 0.351, 0.01)
    FE, FN = np.meshgrid(q["e"] - fine, q["n"] + fine)
    soft = ndi.map_coordinates(np.nan_to_num(img), [(FN - c.n[0]) / c.scale, (FE - c.e[0]) / (c.e[1] - c.e[0])], order=3)
    ax.contour(FE, FN, soft / soft.max(), levels=[0.5], colors="white", linewidths=1.6)
    ax.set_xlim(H, -H)
    ax.set_ylim(-H, H)
    k = X["muse"]["knots"]
    label(ax, f"knot 1\n{round(k['1']['v'], -1):,.0f} km/s", (k["1"]["e"] + 0.02, k["1"]["n"] + 0.03), (-0.26, -0.10))
    label(ax, f"knot 2\n{round(k['2']['v'], -1):,.0f} km/s", (k["2"]["e"] + 0.02, k["2"]["n"] + 0.03), (0.22, -0.20))
    label(ax, f"knot 3 (Webb, 2025)\n{round(q['v'], -1):,.0f} km/s", (q["e"] + 0.0, q["n"] - 0.1), (-0.35, -0.98))
    bar(ax, H, 0.5, None, (0.95, 0.9))
    ax.text(0.03, 0.965, "MUSE, spring 2023\ngrey: hydrogen of the ring\ngreen: oxygen flying away from us", transform=ax.transAxes, color="white", fontsize=7.5, va="top", linespacing=1.35, path_effects=GLOW)
    # the pair
    ax = fig.add_axes([0.445, 0.6325, 0.545, 0.33])
    T = X["twins"]
    v, a, b = (np.array(T[x]) for x in ("v", "strong", "weak"))
    free = ((v < 1350) & (v > 750)) | ((v > 2700) & (v < 3020)) | ((v > 3750) & (v < 4250))
    base = np.polyval(np.polyfit(v[free], a[free], 1), v)
    top = (a - base)[(v > 2100) & (v < 2650)].max()
    ax.plot(v, (a - base) / top, "-", color=S.C_OXYGEN, lw=2)
    m = (v >= 2060) & (v < 2620)
    x = (v[m] - v[m].mean()) / 300
    ax.plot(v[m], (A.THEORY * b[m] + np.polyval(np.polyfit(x, a[m] - A.THEORY * b[m], 3), x) - base[m]) / top, "-", color=S.INK, lw=1.2)
    ax.set_xlim(950, 3950)
    ax.set_ylim(-0.12, 1.22)
    ax.set_yticks([0, 0.5, 1], ["0", "", "1"])
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda q, _: f"{q:,.0f}"))
    ax.set_xlabel("speed away from us relative to the ring, km/s")
    ax.set_title(f"The oxygen pair in autumn 2024 (UVES, {T['hours']:.1f} hours)", fontsize=9, pad=4)
    S.annotate(ax, "the strong line, 5008 Å", (2205, 0.92), (1660, 1.04), ha="center", va="center")
    S.annotate(ax, "the weak twin, 4960 Å,\ntimes 2.98", (2486, 0.40), (2920, 0.72), ha="center", va="center")
    ax.text(1540, 0.33, "knot 1", fontsize=8, color=S.INK_SECONDARY, ha="center")
    ax.text(2330, 1.12, "knot 3", fontsize=8, color=S.INK_SECONDARY, ha="center")
    ax.text(3345, 0.56, "knot 2", fontsize=8, color=S.INK_SECONDARY, ha="center")
    # the infrared lines, before and after
    L = {(r["ion"], round(r["wave"], 2)): r for r in X["infrared"]["lines"]}
    show = [("[S IV]", 10.51, "sulphur [S IV]"), ("[Ca V]", 4.16, "calcium [Ca V]"), ("[Ar VI]", 4.53, "argon [Ar VI]"), ("[Mg IV]", 4.49, "magnesium [Mg IV]"), ("[Si VI]", 1.96, "silicon [Si VI]"), ("H Pa-beta", 1.28, "hydrogen Pa-β")]
    scale = np.nanmax(L["[S IV]", 10.51]["late"]["y"])
    for j, (ion, wave, name) in enumerate(show):
        r = L[ion, wave]
        ax = fig.add_axes([0.035 + 0.1615 * j, 0.40, 0.1475, 0.125])
        m = lambda q: (np.array(q["v"]) > 1300) & (np.array(q["v"]) < 3300)  # noqa: E731
        late, early = r["late"], r["early"]
        n = scale if ion[0] == "H" else np.nanmax(np.array(late["y"])[m(late)])
        ax.step(np.array(early["v"])[m(early)], np.array(early["y"])[m(early)] / n, where="mid", color=S.MUTED, lw=1.2)
        ax.step(np.array(late["v"])[m(late)], np.array(late["y"])[m(late)] / n, where="mid", color=S.INK, lw=1.5)
        ax.set_xlim(1300, 3300)
        ax.set_ylim(-0.22, 1.15)
        ax.set_xticks([1500, 2300, 3100], ["1,500", "2,300", "3,100"], fontsize=7)
        ax.set_yticks([0, 1], ["0", "1"] if j == 0 else ["", ""])
        ax.set_title(name, fontsize=8, pad=3)
        if j == 0:
            ax.text(2520, 0.78, "2025", fontsize=7.5, color=S.INK)
            ax.text(1330, 0.13, "2023", fontsize=7.5, color=S.INK_SECONDARY)
        if ion[0] == "H":
            ax.text(2300, 0.45, "nothing\n(same scale\nas sulphur)", fontsize=7.5, color=S.INK_SECONDARY, ha="center", va="center", linespacing=1.3)
    fig.text(0.035, 0.548, "Webb at knot 3: before (grey, 2023 or February 2024) and in autumn 2025 (black); speeds in km/s", fontsize=9, fontweight="bold", va="center")
    # when
    ax = fig.add_axes([0.06, 0.055, 0.40, 0.265])
    B = X["hubble"]
    day, w = np.array(B["day"]), np.array(B["wander"]) * 1e18
    m = day > 11300
    ax.axhline(0, color=S.AXIS, lw=0.8)
    for k, mk, at in (("1", "o", (13120, 24.5)), ("2", "s", (13800, -3.3)), ("3", "^", (13870, 14.5))):
        y = np.array(B["excess"][k]) * 1e18
        ax.plot(day[m], y[m], "-", color=S.C_OXYGEN, lw=1.6)
        ax.errorbar(day[m], y[m], w[m], fmt="none", ecolor=S.C_OXYGEN, elinewidth=1.0)
        ax.plot(day[m], y[m], mk, color=S.C_OXYGEN, ms=7, mec=S.SURFACE, mew=0.9, zorder=3)
        ax.text(*at, f"knot {k}", fontsize=8, color=S.INK_SECONDARY, ha="left" if k != "1" else "right", va="center")
    years(ax, 12350, 14250, step=1)
    ax.set_xticks([12500, 13000, 13500, 14000])
    ax.set_ylim(-6, 52)
    ax.set_ylabel("new oxygen light in Hubble's filter,\n10⁻¹⁸ erg/s/cm²/Å")
    ax.set_title("One after the other", fontsize=9, pad=16)
    # how far from the explosion
    ax = fig.add_axes([0.575, 0.055, 0.415, 0.265])
    ax.axhspan(0.79, 0.83, color=S.C_RING, alpha=0.18, lw=0)
    for r in X["shell"]["rows"]:
        v, e, n = (np.array(r[x]) for x in ("v", "e", "n"))
        if r["epoch"] == "late":
            ax.plot(v, np.hypot(e, n), "-", color=S.AXIS, lw=1.0, zorder=1)
    for r in X["shell"]["rows"]:
        late = r["epoch"] == "late"
        ax.plot(r["v"], r["radius"], "o", color=S.INK if late else S.SURFACE, mec=S.SURFACE if late else S.INK_SECONDARY, mew=0.8 if late else 1.1, ms=6 if late else 5, zorder=3 if late else 2)
    for k, q in X["muse"]["knots"].items():
        ax.plot(q["v"], q["radius"], {"1": "o", "2": "s"}[k], color=S.C_OXYGEN, mec=S.SURFACE, ms=8, zorder=4)
    ax.text(3560, 0.772, "knot 2", fontsize=8, color=S.INK_SECONDARY, ha="center")
    ax.text(1870, 0.742, "knot 1", fontsize=8, color=S.INK_SECONDARY, ha="center", bbox=dict(fc=S.SURFACE, ec="none", pad=1.0), zorder=2.5)
    ax.text(3680, 0.885, "filled: autumn 2025; open: August 2023 to February 2024", fontsize=8, color=S.INK_SECONDARY, ha="right", va="center")
    ax.text(3640, 0.842, "the ring's radius", fontsize=8, color=S.INK_SECONDARY, ha="right")
    ax.text(1020, 0.665, "distance on the sky alone,\nwithout the depth", fontsize=8, color=S.INK_SECONDARY, va="center")
    ax.annotate("", (2350, 0.708), (1890, 0.672), arrowprops=dict(arrowstyle="-", color=S.MUTED, lw=0.8))
    ax.set_xlim(900, 3700)
    ax.set_ylim(0.58, 0.90)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda q, _: f"{q:,.0f}"))
    ax.set_xlabel("speed away from us, km/s")
    ax.set_ylabel("distance from the explosion, arcsec")
    ax.set_title("At every speed the same distance: the ring's", fontsize=9, pad=16)
    S.save(fig, _out("fig08_arrival"))


# --- 8. The debris ---------------------------------------------------------------------------------------------------

def fig_debris() -> None:
    """The debris flies apart without changing its shape: pictures on the sky, the same scaled to age, and its size."""
    S.use_style()
    import debris as D
    X = _json("debris")
    keys = ("1994-09-24_R", "2001-12-07_R", "2006-12-06_R", "2014-06-15_R", "2025-08-31_R")
    fig = plt.figure(figsize=(11.2, 8.4))
    gs = fig.add_gridspec(2, 5, left=0.055, right=0.995, top=0.925, bottom=0.41, wspace=0.03, hspace=0.13)
    k_ = C.kms_per_mas_day()
    for j, k in enumerate(keys):
        img, v = D.clean(k)
        day = v["day"]
        n = img.shape[0] // 2
        half = n * C.SCALE
        g = np.linspace(-half, half, 4 * 2 * n + 1)
        phi, rho = N.from_sky(*np.meshgrid(-g, g), **N.GEOMETRY)
        soft = ndi.map_coordinates(img, np.stack(np.meshgrid(g, g, indexing="ij")) / C.SCALE + n, order=3, mode="nearest")
        reach = 3600 * day / k_ / 1e3                                          # arcsec for 3,600 km/s at this age
        inner = (rho < 0.56) & (np.hypot(*np.meshgrid(g, g)) < reach)
        soft = np.where(rho < 0.60, soft / np.percentile(soft[inner], 99.7), np.nan)
        for row, r in ((0, 0.6), (1, reach)):
            a = fig.add_subplot(gs[row, j])
            sky(a, soft, half, date_of(day) if row == 0 else "", cmap="gray", vmin=0.0, vmax=1.0)
            a.set_facecolor("#3a3a38")
            a.set_xlim(r, -r)
            a.set_ylim(-r, r)
            if j == 0:
                a.set_ylabel(("as seen on the sky", "magnified by age")[row], fontsize=8.5)
            size, text = ((0.5, "0.5″"), (2000 * day / k_ / 1e3, "2,000 km/s"))[row]
            if row or j == 0:
                a.plot([-0.88 * r + size, -0.88 * r], [-0.88 * r] * 2, color="white", lw=2, solid_capstyle="butt", path_effects=GLOW)
                a.text(-0.88 * r, -0.83 * r, text, color="white", fontsize=7.5, ha="right", va="bottom", path_effects=GLOW)
        if j == 0:
            a.text(0.04, 0.96, "still too small for\nHubble to resolve", transform=a.transAxes, color="white", fontsize=7.5, va="top", path_effects=GLOW)
    ax = fig.add_axes([0.075, 0.065, 0.9, 0.285])
    R = X["R"]
    day, size, linked = (np.array(R[q]) for q in ("day", "size", "linked"))
    speed = np.array(R["speed"])
    y = speed * day / k_ / 1e3                                                # arcsec: radius that holds half of the light, from the linked sizes
    m = linked >= 4
    late = day > 5000
    slope = float(np.sum((y * day)[late & m]) / np.sum((day**2)[late & m]))
    ax.plot([0, 14600], [0, slope * 14600 * 1e3], "-", color=S.INK_SECONDARY, lw=1.4)
    dots(ax, day, y * 1e3, S.C_DEBRIS, 7)
    years(ax, 0, 14600)
    ax.set_ylim(0, 360)
    ax.set_ylabel("half of the light within\n(thousandths of an arcsecond)")
    S.annotate(ax, f"a straight line from the day of the explosion:\n{round(slope * k_ * 1e3, -1):,.0f} km/s, no braking", (4000, slope * 4000 * 1e3), (2100, 220), ha="center")
    fig.text(0.055, 0.975, "The debris flies apart freely: same shape, ever larger", fontsize=11, fontweight="bold", va="center")
    S.save(fig, _out("fig09_debris"))


# --- 8. What makes the debris shine? ------------------------------------------------------------------------------------

def fig_heating() -> None:
    """The debris' light against its two sources of energy; and the bright side of the debris against that of the X-ray ring."""
    S.use_style()
    X, XR = _json("debris"), _json("xray")["pictures"]
    h = X["R"]["heating"]
    fig = plt.figure(figsize=(11.2, 7.6))
    ax = fig.add_axes([0.065, 0.565, 0.915, 0.335])
    top = max(h["flux"])
    k = 100 / top
    t, glow, curve = np.array(h["t"]), np.array(h["glow"]) * k, np.array(h["curve"]) * k
    ax.fill_between(t, 0, glow, color="#cde2fb", lw=0)
    known = t < 8400
    ax.plot(t[known], curve[known], "-", color=S.INK_SECONDARY, lw=1.6)
    ax.plot(t[~known], curve[~known], "--", color=S.INK_SECONDARY, lw=1.6)
    dots(ax, h["day"], np.array(h["flux"]) * k, S.C_DEBRIS, 7)
    years(ax, 2500, 14400)
    ax.set_ylim(0, 215)
    ax.set_yticks([0, 50, 100, 150, 200], ["0", "50", "100%", "150", "200"])
    ax.set_ylabel("red light of the debris,\nshare of its maximum")
    ax.set_title("The debris got brighter again, but not as much as the X-ray recipe demands", pad=20)
    ax.text(6500, 8, "glow of radioactive elements, in the end titanium-44", fontsize=8, color=S.INK_SECONDARY, va="center")
    S.annotate(ax, "glow + the ring's X-rays,\nfitted up to 2009 ...", (7900, float(np.interp(7900, t, curve))), (6350, 118), ha="center", va="center")
    S.annotate(ax, "... and carried on", (11300, float(np.interp(11300, t, curve))), (9900, 186), ha="center", va="center")
    bx = fig.add_axes([0.065, 0.075, 0.5, 0.335])
    r = XR["rows"]
    d, w, e = (np.array([q[c] for q in r]) for c in ("day", "ratio", "err"))
    groups, used = [], np.zeros(len(d), bool)
    for i in range(len(d)):                                              # pictures of one season are averaged
        if not used[i]:
            m = (np.abs(d - d[i]) < 120) & ~used
            used |= m
            groups.append((np.average(d[m], weights=1 / e[m] ** 2), np.average(w[m], weights=1 / e[m] ** 2), (1 / e[m] ** 2).sum() ** -0.5))
    g = np.array(groups)
    bx.axhline(1, color=S.INK_SECONDARY, lw=1.0, ls=(0, (3, 2)))
    bx.plot(g[:, 0], g[:, 1], "-", color=S.C_SOFT, lw=1.4)
    dots(bx, g[:, 0], g[:, 1], S.C_SOFT, 6.5)
    bx.plot(X["R"]["day"], X["R"]["west_east"], "-", color=S.C_DEBRIS, lw=1.4)
    dots(bx, X["R"]["day"], X["R"]["west_east"], S.C_DEBRIS, 6.5)
    S.annotate(bx, "debris, red light", (3700, 0.875), (3700, 1.12), ha="center", va="center")
    S.annotate(bx, "X-ray ring", (6250, 0.735), (7500, 0.62), ha="center", va="center")
    years(bx, 2500, 14400)
    bx.set_ylim(0.5, 1.62)
    bx.set_yticks([0.5, 0.75, 1.0, 1.25, 1.5], ["½", "¾", "equal", "1¼", "1½"])
    bx.set_ylabel("west side : east side")
    bx.set_title("Both turned their bright side to the west", pad=20)
    for j, (name, img) in enumerate(XR["stacks"].items()):
        a = fig.add_axes([0.6 + 0.131 * j, 0.115, 0.124, 0.2925])
        img = ndi.zoom(ndi.gaussian_filter(np.array(img), 0.7), 4, order=3)
        half = 2.55
        sky(a, img / img.max(), half, name.replace("-", " to "), cmap="magma", vmin=0, vmax=1)
        a.set_xlim(1.6, -1.6)
        a.set_ylim(-2.0, 2.0)
        tt = np.radians(15.0)
        a.plot([1.7 * np.sin(tt), -1.7 * np.sin(tt)], [1.7 * np.cos(tt), -1.7 * np.cos(tt)], "-", color="white", lw=0.8)
        if j == 2:
            bar(a, 1.6, 1.0, "1″", (0.95, 0.06))
    fig.text(0.6, 0.0895, "Chandra's pictures of the ring; the line divides east (left) from west", fontsize=8, color=S.INK_SECONDARY, va="center")
    S.save(fig, _out("fig10_heating"))


# --- 9. Webb: the source at the centre -------------------------------------------------------------------------------------

def webb_map(name: str, lo: float, hi: float) -> tuple[np.ndarray, tuple]:
    """Light of the source's line between two velocities, placed on Hubble's sky; and the picture's borders (arcsec)."""
    import webb as W
    kind = name.split("_")[0]
    c = W.load(name, 1)
    d, _ = W.subtract_continuum(c, W.LINES[kind], W.side_windows(kind))
    v = c.velocity(W.LINES[kind])
    s = _json("webb")["cubes"][name]["place"]["shift"]
    return np.nansum(d[(v > lo) & (v < hi)], 0), (c.e[0] + s[0] + c.scale / 2, c.e[-1] + s[0] - c.scale / 2, c.n[0] + s[1] - c.scale / 2, c.n[-1] + s[1] + c.scale / 2)


def fig_webb() -> None:
    """Two lines of argon from one spot near the centre: where it is, how it moves."""
    S.use_style()
    X = _json("webb")
    fig = plt.figure(figsize=(11.2, 7.4))
    H = 1.25
    t = np.linspace(0, 360, 361)
    for j, (name, text) in enumerate((("miri_2023", "[Ar II], 6.99 µm"), ("nirspec_2024", "[Ar VI], 4.53 µm"))):
        ax = fig.add_axes([0.01 + 0.253 * j, 0.52, 0.245, 0.3707])
        img, ext = webb_map(name, -420, -120)
        e, n = np.linspace(ext[0], ext[1], img.shape[1] * 2 + 1)[1::2], np.linspace(ext[2], ext[3], img.shape[0] * 2 + 1)[1::2]
        near = np.hypot(*np.meshgrid(e, n)) < 0.3
        ax.imshow(img / np.nanmax(img[near]), extent=ext, origin="lower", cmap="magma", vmin=0, vmax=1.0, interpolation="nearest")
        ax.plot(*N.to_sky(t, 0.82), "-", color="white", lw=0.8, alpha=0.6)
        ax.set_xlim(H, -H)
        ax.set_ylim(-H, H)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.grid(False)
        ax.set_title(f"{text}, {date_of(X['cubes'][name]['day'])}", fontsize=9, pad=4)
        ax.set_facecolor("black")
        ax.text(0.03, 0.03, "the oval marks the ring", transform=ax.transAxes, color="white", fontsize=7.5, path_effects=GLOW)
    bar(ax, H, 0.5, None, (0.95, 0.05))
    for j, (names, title, colour) in enumerate(((("miri_2022", "miri_2023", "miri_2025"), "[Ar II], three years averaged", S.C_AR2), (("nirspec_2024", "nirspec_2025"), "[Ar VI], two years averaged", S.C_AR6))):
        ax = fig.add_axes([0.57, 0.735 - 0.235 * j, 0.42, 0.155])
        v = np.array(X["cubes"][names[0]]["v"])
        y = np.mean([np.interp(v, X["cubes"][k]["v"], X["cubes"][k]["flux"]) for k in names], 0)
        fv = np.array(X["cubes"][names[0]]["fit_v"])
        g = np.mean([np.interp(fv, X["cubes"][k]["fit_v"], np.array(X["cubes"][k]["fit"])) for k in names], 0)
        b = np.mean([np.interp(fv, X["cubes"][k]["fit_v"], np.array(X["cubes"][k]["base"])) for k in names], 0)
        top = (g - b).max()
        ax.step(v, (y - np.interp(v, fv, b)) / top, where="mid", color=S.INK_SECONDARY, lw=1.0)
        ax.plot(fv, (g - b) / top, "-", color=colour, lw=2)
        ax.axvline(0, color=S.INK_SECONDARY, lw=1.0, ls=(0, (3, 2)))
        ax.set_xlim(-1000, 800)
        ax.set_ylim(-0.25, 1.2)
        ax.set_yticks([0, 0.5, 1], ["0", "", "1"])
        ax.set_title(title, fontsize=9, pad=4)
        if j == 0:
            ax.text(20, 1.02, "at rest with the ring", fontsize=8, color=S.INK_SECONDARY, va="center")
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel("velocity along the line of sight, km/s (minus: towards us)")
        S.annotate(ax, f"{np.mean([X['cubes'][k]['lines'][0]['v'] for k in names]):.0f} km/s".replace("-", "−"), (-262, 0.97), (-640, 0.8), ha="center", va="center")
    # where it is: speed across the sky = offset / age
    ax = fig.add_axes([0.075, 0.075, 0.41, 0.375])
    k = C.kms_per_mas_day() * 1e3
    for kind, colour, mk, lab in (("nirspec", S.C_AR6, "o", "[Ar VI], NIRSpec"), ("miri", S.C_AR2, "s", "[Ar II], MIRI")):
        q = [c for n, c in X["cubes"].items() if n.startswith(kind + "_")]
        e, n, s = (np.array([c["place"][x] / c["day"] * k for c in q]) for x in ("e", "n", "err"))
        ax.errorbar(e, n, s, s, fmt="none", ecolor=colour, elinewidth=1.0)
        ax.plot(e, n, mk, color=colour, ms=7.5, mec=S.SURFACE, mew=0.9, label=lab, zorder=3)
    a = X["across"]
    ax.add_patch(matplotlib.patches.Ellipse((a["east"], a["north"]), 2 * a["e_east"], 2 * a["e_north"], fc="none", ec=S.INK, lw=1.4, zorder=2))
    ax.annotate("", (a["east"], a["north"]), (0, 0), arrowprops=dict(arrowstyle="-|>", color=S.INK, lw=1.6, shrinkA=0, shrinkB=0, mutation_scale=11), zorder=4)
    for (e, s_e, n, s_n, day) in ((63, 10, -30, 10, 13500), (39, 22, -31, 22, 12900)):
        ax.errorbar(e / day * k / 1e3, n / day * k / 1e3, s_n / day * k / 1e3, s_e / day * k / 1e3, fmt="D", mfc=S.SURFACE, mec=S.MUTED, ecolor=S.MUTED, ms=6, elinewidth=0.9, label="Larsson et al. 2025" if day == 13500 else None, zorder=1)
    ax.plot(0, 0, "+", color=S.INK, ms=11, mew=1.6)
    ax.text(-12, 22, "centre of\nthe ring", fontsize=8, color=S.INK_SECONDARY, ha="left", va="bottom")
    ax.set_xlim(560, -160)
    ax.set_ylim(-440, 130)
    ax.set_aspect("equal")
    ax.set_xlabel("speed to the east, km/s")
    ax.set_ylabel("speed to the north, km/s")
    ax.legend(loc="lower right", fontsize=8, handletextpad=0.4, borderaxespad=0.2)
    ax.set_title("Seven Webb positions, divided by the age", fontsize=9, pad=6)
    fig.text(0.57, 0.385, "The neutron star's kick", fontsize=11, fontweight="bold", va="center")
    rows = [("across the sky", f"{X['sky']:.0f} ± {X['e_sky']:.0f} km/s"), ("towards us", f"{-X['radial']:.0f} ± {X['e_radial']:.0f} km/s"), ("together", f"{X['kick']:.0f} ± {X['e_kick']:.0f} km/s"), ("published (2025)", "510 ± 55 km/s")]
    for i, (p, q) in enumerate(rows):
        y = 0.33 - 0.045 * i
        fig.text(0.57, y, p, fontsize=9, color=S.INK_SECONDARY, va="center")
        fig.text(0.72, y, q, fontsize=9, color=S.INK, va="center", fontweight="bold" if i == 2 else "normal")
    fig.text(0.57, 0.105, "Assumes that the glowing gas moves with the star,\nand that the star left from the centre of the ring.", fontsize=8, color=S.INK_SECONDARY, va="center", linespacing=1.4)
    fig.text(0.01, 0.955, "Something ionises argon in the innermost debris", fontsize=11, fontweight="bold", va="center")
    S.save(fig, _out("fig11_webb"))


# --- 10. The ring as a clock and a ruler ---------------------------------------------------------------------------------

def fig_distance() -> None:
    """The ring's true size from light-travel delays, its apparent size from Hubble, and the distance that follows."""
    S.use_style()
    import distance as D
    X = _json("distance")
    F = X["fits"]
    free, now = F["ours, free"], F["ours, instant"]
    image = D.image_weights()
    fig = plt.figure(figsize=(11.2, 8.6))
    # the clock: a sketch from the side, for the distance of the double stars and the tilt of our pictures
    ax = fig.add_axes([0.01, 0.55, 0.3, 0.36])
    R, th = X["known"]["radius"][0], np.radians(D.TILT[0])
    ax.set_xlim(-330, 330)
    ax.set_ylim(-250, 290)
    ax.axis("off")
    for s, name in ((1, "near side"), (-1, "far side")):
        x, y = -s * R * np.sin(th), s * R * np.cos(th)
        ax.annotate("", (x, y), (0, 0), arrowprops=dict(arrowstyle="-|>", color=S.YELLOW, lw=1.5, shrinkA=3, shrinkB=5, mutation_scale=10))
        ax.annotate("", (-325, y), (x, y), arrowprops=dict(arrowstyle="-|>", color=S.YELLOW, lw=1.5, shrinkA=5, shrinkB=0, mutation_scale=10))
        ax.plot(x, y, "o", color=S.C_RING, ms=12, mec=S.SURFACE, mew=1)
        ax.text(x + 22, y + (20 if s > 0 else -20), f"{name}:\nday {R * (1 - s * np.sin(th)):.0f}", fontsize=8.5, color=S.INK_SECONDARY, va="center", ha="left")
    ax.plot([R * np.sin(th), -R * np.sin(th)], [-R * np.cos(th), R * np.cos(th)], "-", color=S.C_RING, lw=1.0, alpha=0.6, zorder=0)
    ax.plot(0, 0, "*", color=S.INK, ms=13)
    ax.text(24, 4, "explosion", fontsize=8.5, color=S.INK_SECONDARY, va="center")
    ax.text(-325, 268, "The ring seen from the side; we are far to the left", fontsize=8.5, color=S.INK_SECONDARY, va="center")
    ax.text(-325, -240, "The days are those on which we see each side\nlight up, if double stars give the right distance", fontsize=7.5, color=S.MUTED, va="center")
    # the light curves
    names = {"N III] 1750": "nitrogen, 1750 Å", "C III] 1909": "carbon, 1909 Å", "O III] 1666": "oxygen, 1666 Å"}
    for j, (line, text) in enumerate(names.items()):
        ax = fig.add_axes([0.385, 0.785 - 0.127 * j, 0.605, 0.115])
        d = X["data"][line]
        day, f, e = (np.array(d[q]) for q in ("day", "flux", "err"))
        ax.errorbar(day, f, e, fmt="none", ecolor=S.AXIS, elinewidth=0.8, zorder=1)
        ax.plot(day, f, "o", color=S.INK_SECONDARY, ms=3.6, mec=S.SURFACE, mew=0.4, zorder=2)
        for fit, colour, style, lab in ((now, S.INK, (0, (4, 2)), "shines at once"), (free, S.RED, "-", "needs weeks to brighten")):
            p = fit["best"]
            y = np.exp(p[7 + j]) * D.light(D.delays(p[0], p[1], 1 + p[3] * (image - 1)), np.exp(p[4 + j]), p[2])
            ax.plot(D.GRID, y, ls=style, color=colour, lw=1.8, zorder=3, label=lab)
        ax.set_xlim(0, 800)
        ax.set_ylim(-0.12 * np.percentile(f, 95), 1.3 * np.percentile(f, 97))
        ax.text(0.99, 0.9, text, transform=ax.transAxes, ha="right", va="top", fontsize=8.5, color=S.INK_SECONDARY)
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3))
        if j < 2:
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel("days since the explosion")
        if j == 1:
            ax.set_ylabel("flux, 10⁻¹⁵ erg/s/cm²")
        if j == 0:
            ax.legend(loc="lower center", bbox_to_anchor=(0.5, 0.98), ncols=2, fontsize=8.5, title="best fits if the gas ...", title_fontsize=8.5)
    # the ruler
    ax = fig.add_axes([0.13, 0.075, 0.2, 0.31])
    rows = [("[O III]", "oxygen"), ("H-alpha", "hydrogen, Hα"), ("[N II]", "nitrogen"), ("H-beta", "hydrogen, Hβ")]
    for y, (key, name) in enumerate(rows[::-1]):
        v = X["ruler"][key]
        ax.errorbar(v["size"], y, xerr=v["err"], fmt="none", ecolor=S.C_RING if key != "[O III]" else S.C_OXYGEN, elinewidth=1.4)
        dots(ax, [v["size"]], [y], S.C_RING if key != "[O III]" else S.C_OXYGEN, 8)
    a = X["ruler"]["adopted"]
    ax.axvspan(a["size"] - a["err"], a["size"] + a["err"], color=S.GRID, lw=0, zorder=0)
    ax.axvline(808, color=S.INK_SECONDARY, lw=1.2, ls=(0, (4, 2)))
    ax.text(806, 3.62, "Panagia\n808", fontsize=7.5, color=S.INK_SECONDARY, ha="right", va="center")
    ax.set_yticks(range(4), [n for _, n in rows[::-1]])
    ax.set_ylim(-0.6, 4.1)
    ax.set_xlim(780, 900)
    ax.set_xticks([800, 850, 900])
    ax.set_xlabel("ring radius, thousandths\nof an arcsecond")
    ax.set_title("The ruler: Hubble, 1990 to 1999", fontsize=9, pad=6)
    # the distance
    ax = fig.add_axes([0.55, 0.075, 0.44, 0.31])
    ax.axvspan(49.59 - 0.55, 49.59 + 0.55, color="#cde2fb", lw=0, zorder=0)
    ax.text(49.59, 6.75, "eclipsing binaries\n49.59 ± 0.55", fontsize=7.5, color=S.INK_SECONDARY, ha="center", va="center")
    rows = [("our fluxes, delay free", F["ours, free"]["distance"][1:4], S.RED), ("published fluxes, delay free", F["published, free"]["distance"][1:4], S.RED),
            ("our fluxes, at once", F["ours, instant"]["distance"][1:4], S.INK), ("published fluxes, at once", F["published, instant"]["distance"][1:4], S.INK),
            ("Panagia 1999", (50.2, 51.4, 52.6), S.MUTED), ("Gould & Uza 1998", None, S.MUTED)]
    for y, (name, q, colour) in enumerate(rows[::-1]):
        if q is None:
            ax.annotate("", (43.9, y), (47.0, y), arrowprops=dict(arrowstyle="-|>", color=colour, lw=1.6, shrinkA=0, shrinkB=0))
            ax.plot([47, 47], [y - 0.18, y + 0.18], "-", color=colour, lw=2)
            ax.text(47.25, y, "less than 47", fontsize=7.5, color=S.INK_SECONDARY, va="center")
            continue
        ax.plot([q[0], q[2]], [y, y], "-", color=colour, lw=2)
        ax.plot(q[1], y, "o", color=colour, ms=8, mec=S.SURFACE, mew=0.9)
    ax.set_yticks(range(6), [r[0] for r in rows[::-1]])
    ax.set_ylim(-0.6, 7.3)
    ax.set_xlim(41, 55)
    ax.set_xlabel("distance, kiloparsecs")
    ax.set_title("True size over apparent size: the distance", fontsize=9, pad=6)
    fig.text(0.01, 0.965, "The ring as a clock and as a ruler", fontsize=11, fontweight="bold", va="center")
    S.save(fig, _out("fig12_distance"))


FIGURES = [fig_names, fig_portrait, fig_light_curves, fig_necklace, fig_expansion, fig_outside, fig_southwest, fig_arrival, fig_debris, fig_heating, fig_webb, fig_distance]


def run(names: list[str] | None = None, log=print) -> None:
    for f in FIGURES:
        if not names or any(n in f.__name__ for n in names):
            f()
            log(f"figure {f.__name__[4:]} drawn")


if __name__ == "__main__":
    run(sys.argv[1:])
