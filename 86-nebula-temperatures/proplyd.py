"""The hottest spots of Orion's N+ temperature map are not hot: they are dense.

Many of them sit on "proplyds", young stars whose discs evaporate in the light of theta1 Ori C. The
gas streaming off such a disc is so dense that collisions switch off [N II] 6584, which needs
minutes of peace to shine, but not 5755. The ratio of the two lines then looks like heat.

* ``discs()``          do hot spots and discs really go together? A test against random places;
* ``own_light()``      the light of each disc alone, and the density it asks for;
* ``density_trend()``  how that density falls with distance from the star, against published
  densities and against what the star's light can boil off (``boiled_off``);
* ``light()``          one disc, 177-341, in a MUSE cube taken with adaptive optics: a star is 0.09"
  wide in it, against 0.8" in the mosaic.
"""

from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import atoms as A  # noqa: E402
import config as C  # noqa: E402
import gas as G  # noqa: E402
import linefit as L  # noqa: E402
import literature as Lit  # noqa: E402
import numpy as np  # noqa: E402
import orion as O  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.wcs import WCS  # noqa: E402
from cubes import block_mean  # noqa: E402

CATALOGUE = Lit.IONIZED_DISCS["177-341W"]  #: arcsec east and north of theta1 Ori C: the brightest point
NEIGHBOUR = "177-341E"                    #: faint, and only 1" from it: not counted as a disc of its own
VELOCITY = 27.0                           #: km/s, heliocentric
#: line: (window, wavelength in air, half width of the sum, continuum windows), Angstrom.
LINES = {
    "Hb": ("4848-4876", 4861.33, 5.0, ((4850, 4854), (4868, 4875))),
    "[Cl III] 5518": ("5500-5552", 5517.72, 4.0, ((5505, 5512), (5523, 5532))),
    "[Cl III] 5538": ("5500-5552", 5537.88, 4.0, ((5523, 5532), (5543, 5550))),
    "[N II] 5755": ("5730-5772", 5754.64, 5.0, ((5745, 5749), (5761, 5770))),
    "Ha": ("6530-6600", 6562.80, 6.0, ((6533, 6541), (6592, 6599))),
    "[N II] 6584": ("6530-6600", 6583.45, 5.0, ((6533, 6541), (6592, 6599))),
}


@lru_cache(maxsize=1)
def maps(binning: int = 2) -> dict:
    """Images of the lines (1e-20 erg/s/cm2 per 0.025" pixel, averaged over ``binning``) and the
    arcseconds east and north of theta1 Ori C. The archive's pipeline has taken a spectrum of the
    nebula away as if it were sky: only differences between places mean something. The coordinates
    in the file are 1.4" off; the brightest point is put where Hubble saw it."""
    out = {}
    for name, (window, wave0, half, cont) in LINES.items():
        with fits.open(C.RAW_DIR / "proplyd" / C.PROPLYD / f"{window}.fits") as h:
            hd, data = h["DATA"].header, block_mean(h["DATA"].data.astype(float), binning)
        wave = hd["CRVAL3"] + hd["CD3_3"] * (np.arange(len(data)) + 1 - hd["CRPIX3"])
        out[name] = L.line_sum(wave, data.reshape(len(data), -1).T, wave0, half, cont,
                               velocity=VELOCITY).reshape(data.shape[1:])
    y, x = np.mgrid[0:data.shape[1], 0:data.shape[2]] * binning + (binning - 1) / 2
    ra, dec = WCS(hd).celestial.pixel_to_world_values(x, y)
    out["east"] = (ra - O.THETA1C[0]) * np.cos(np.radians(O.THETA1C[1])) * 3600
    out["north"] = (dec - O.THETA1C[1]) * 3600
    top = np.unravel_index(np.nanargmax(out["[N II] 5755"]), x.shape)
    out["header error"] = tuple(float(out[k][top] - v) for k, v in zip(("east", "north"), CATALOGUE))
    for k, v in zip(("east", "north"), out["header error"]):
        out[k] = out[k] - v
    out["pixels"] = binning ** 2
    return out


def _above(t, e: float, n: float, near: float = 1.0, ring: tuple = (4.0, 7.0)) -> tuple | None:
    """The highest temperature within ``near`` arcsec of a place, and how far it stands above the
    median in the ring around. None where stars hide the gas or the place is off the map."""
    m, step, reach = O.lines(), O.PIXEL, int(ring[1] / O.PIXEL) + 2
    i, j = int(round((m["east"][0, 0] - e) / step)), int(round((n - m["north"][0, 0]) / step))
    if not (reach <= i < t.shape[1] - reach and reach <= j < t.shape[0] - reach):
        return None
    cut = (slice(j - reach, j + reach + 1), slice(i - reach, i + reach + 1))
    d, q = np.hypot(m["east"][cut] - e, m["north"][cut] - n), t[cut]
    inside, around = q[d < near], q[(d > ring[0]) & (d < ring[1])]
    if np.isfinite(inside).mean() < 0.6 or np.isfinite(around).mean() < 0.5:
        return None
    top = float(np.nanmax(inside))
    return top, top - float(np.nanmedian(around))


#: Weilbacher et al.'s (2015) two hottest spots, arcsec east and north of theta1 Ori C.
HOTTEST = {"154-309": (-15.8, 13.9), "140-352": (-36.7, -29.1)}


def _from_discs(e: float, n: float) -> float:
    """Distance (arcsec) of a place from the nearest disc of the Hubble atlas."""
    known = np.array(list(Lit.IONIZED_DISCS.values()))
    return float(np.hypot(known[:, 0] - e, known[:, 1] - n).min())


def _against_chance(places: dict, tries: int = 600) -> dict:
    """How far the N+ temperature stands out at each place, and which share of the random places at
    the same distance from theta1 Ori C (and at least 4" from any disc) stands out more."""
    t = np.where(O.stars(), np.nan, O.gas()["T[N II]"])
    out, rng = {}, np.random.default_rng(1)
    for name, (e, n) in places.items():
        here = _above(t, e, n)
        if here is None:
            continue
        r, turn = np.hypot(e, n), rng.uniform(0, 2 * np.pi, tries)
        there = [_above(t, *q) for q in zip(r * np.sin(turn), r * np.cos(turn))
                 if _from_discs(*q) > 4]
        there = np.array([q[1] for q in there if q])
        out[name] = {"distance": float(r), "T": here[0], "above surroundings": here[1],
                     "random places": len(there), "share of them higher": float(np.mean(
                         there >= here[1]))}
    return out


def _lone_stars(reach: float = 120.0) -> dict:
    """Faint stars that are not hidden and at least 3" from any disc: the control."""
    from scipy.ndimage import maximum_filter
    m, (over, sure) = O.lines(), O.starlight()
    peak = (over == maximum_filter(over, 11)) & (over > 1.06) & (sure > 5) & ~O.stars()
    peak &= np.hypot(m["east"], m["north"]) < reach
    found = zip(m["east"][peak], m["north"][peak])
    return {f"{e:.1f} {n:.1f}": (float(e), float(n)) for e, n in found if _from_discs(e, n) > 3}


@lru_cache(maxsize=1)
def discs(zones: tuple = (0, 25, 50, 80, 120)) -> dict:
    """Do the hot spots of the N+ temperature map sit on the ionized discs of the Hubble atlas? And
    is it the gas, or could a cool star's bumpy spectrum pass for the faint line? Two controls: stars
    without a disc, and discs whose star is too faint to be seen in our map."""
    atlas = {k: v for k, v in Lit.IONIZED_DISCS.items() if k != NEIGHBOUR}
    out = _against_chance({**atlas, **HOTTEST})
    rank = np.array([(v["distance"], v["share of them higher"]) for k, v in out.items()
                     if k not in HOTTEST])
    m, (over, sure) = O.lines(), O.starlight()
    seen = lambda e, n: np.any(((over > 1.06) & (sure > 5))[                      # noqa: E731
        np.hypot(m["east"] - e, m["north"] - n) < 0.8])
    dark = [out[k]["share of them higher"] for k, v in atlas.items() if k in out and not seen(*v)]
    lone = [v["share of them higher"] for v in _against_chance(_lone_stars()).values()]
    hot = lambda q: {"tested": len(q), "hotter than 95% of random places": int(     # noqa: E731
        (np.array(q) <= 0.05).sum())}
    zone = {f"{lo}-{hi} arcsec": {
        "discs": int(((rank[:, 0] >= lo) & (rank[:, 0] < hi)).sum()),
        "hotter than 95% of random places": int(
            ((rank[:, 0] >= lo) & (rank[:, 0] < hi) & (rank[:, 1] <= 0.05)).sum())}
        for lo, hi in zip(zones[:-1], zones[1:])}
    return hot(rank[:, 1]) | {
        "expected by chance": 0.05 * len(rank), "hidden by stars or outside": len(atlas) - len(rank),
        "discs without a visible star": hot(dark), "stars without a disc": hot(lone),
        "zones": zone, "places": out}


def _blob(x, y, images: list, width: float) -> tuple:
    """Light of a round blob (Gaussian, FWHM ``width`` arcsec) at the middle of each image, fitted
    together with a curved background: (sums over the blob, mean square of what is left)."""
    near = np.hypot(x, y) < 2.8
    u, v = x[near], y[near]
    s = width / 2.3548
    shape = np.exp(-0.5 * (u ** 2 + v ** 2) / s ** 2) * O.PIXEL ** 2 / (2 * np.pi * s ** 2)
    columns = np.stack([shape, np.ones_like(u), u, v, u * u, u * v, v * v], 1)
    out, left = [], []
    for image in images:
        q = image[near]
        ok = np.isfinite(q)
        a = np.linalg.lstsq(columns[ok], q[ok], rcond=None)[0]
        out.append(a[0])
        left.append(np.mean((q[ok] - columns[ok] @ a) ** 2))
    return np.array(out), np.array(left)


@lru_cache(maxsize=1)
def own_light(seen: float = 8.0) -> dict:
    """The [N II] light of every ionized disc in the MUSE mosaic, without that of the nebula around
    it, and the density that gives its line ratio at 9,000 K.

    Each disc is a round blob on a curved background; its width comes from 5755, where it stands out
    best. Errors are the scatter of the same fit at 24 places beside it. A disc counts if its 5755
    stands out by ``seen`` errors. If its 6584 does not reach three, the density is a lower limit."""
    m, thin, hidden = O.lines(), O.gas()["n[S II]"], O.stars()
    diag, dens = A.diagnostic("T[N II]"), np.logspace(2.5, 7.0, 300)
    curve = (1 + G.NII_PAIR) * np.array([[float(diag.ratio(t, n)) for n in dens]
                                         for t in (8e3, 9e3, 1e4)])
    east, north, step = m["east"], m["north"], O.PIXEL
    turn, reach = np.radians(np.arange(0, 360, 30)), int(8.0 / step)
    known, out = np.array(list(Lit.IONIZED_DISCS.values())), {}
    for name, (e, n) in Lit.IONIZED_DISCS.items():
        i, j = int(round((east[0, 0] - e) / step)), int(round((n - north[0, 0]) / step))
        cut = (slice(j - reach, j + reach + 1), slice(i - reach, i + reach + 1))
        x, y = east[cut] - e, north[cut] - n
        lines = [m[k][cut] for k in ("[N II] 5755", "[N II] 6584")]
        near = np.hypot(x, y) < 0.8                       # our positions are good to a pixel or two
        top = np.unravel_index(np.nanargmax(np.where(near, lines[0], -np.inf)), x.shape)
        x, y = x - x[top], y - y[top]
        width = min(np.arange(0.8, 1.81, 0.1), key=lambda w: _blob(x, y, lines[:1], w)[1][0])
        flux, _ = _blob(x, y, lines, width)
        beside = []
        for r in (3.2, 4.8):
            for a, b in zip(r * np.sin(turn), r * np.cos(turn)):
                if np.hypot(known[:, 0] - e - a, known[:, 1] - n - b).min() > 1.5:
                    beside.append(_blob(x - a, y - b, lines, width)[0])
        beside = np.array(beside)
        f5, f6 = flux
        e5, e6 = 1.4826 * np.median(np.abs(beside - np.median(beside, 0)), 0)
        if not f5 > seen * e5:
            continue
        ring = (np.hypot(x, y) > 2.2) & (np.hypot(x, y) < 4.0)
        around = {k: float(np.nanmedian(m[k][cut][ring])) for k in ("Ha", "Hb", "[N II] 5755",
                                                                   "[N II] 6584")}
        c = float(A.c_hbeta(around["Ha"] / around["Hb"], 2.88, O.R_V))
        dust = 10 ** (c * (A.reddening(5754.6, O.R_V) - A.reddening(6583.5, O.R_V)))
        measured = bool(f6 > 3 * e6)
        ratio = f5 / (f6 if measured else max(f6, 0) + 3 * e6) * dust
        n8, n9, n10 = (float(np.interp(ratio, q, dens)) for q in curve)
        error = np.hypot(e5 / f5, e6 / f6) if measured else np.nan
        low, high = (float(np.interp(ratio * np.exp(k * error), curve[1], dens)) for k in (-1, 1)
                     ) if measured else (n9, np.nan)
        out[name] = {"distance": float(np.hypot(e, n)), "ratio": float(ratio), "measured": measured,
                     "density": n9, "low": low, "high": high, "density at 8,000 and 10,000 K": [n8, n10],
                     "width": float(width), "5755 over its error": float(f5 / e5),
                     "nebula's density": float(np.nanmedian(np.where(
                         (np.hypot(x, y) > 4) & ~hidden[cut], thin[cut], np.nan))),
                     "nebula's ratio": around["[N II] 5755"] / around["[N II] 6584"] * dust}
    out.pop(NEIGHBOUR, None)
    return out


#: Distance of the nebula (pc) and the rate at which hydrogen catches electrons at 9,000 K (cm3/s).
PARSECS, CAPTURE = 410.0, 2.8e-13


def boiled_off(distance, radius: float) -> np.ndarray:
    """Density (cm-3) of the gas that the star's ultraviolet light can boil off a disc.

    Gas streaming off a ball of ``radius`` arcsec thins out as 1/r2. Just enough atoms catch an
    electron in it to use up the ionizing light: n2 radius / 3 x CAPTURE = light per cm2 at that
    ``distance`` (arcsec) from the star."""
    cm = PARSECS * 1.495978707e13                         # one arcsec at the nebula
    light = Lit.PHOTONS / (4 * np.pi * (np.asarray(distance, float) * cm) ** 2)
    return np.sqrt(3 * light / (CAPTURE * radius * cm))


def density_trend(tries: int = 4000) -> dict:
    """How the discs' density falls with distance from the star: slope of a straight line in the
    logs, with its bootstrap error, from the discs with both lines measured."""
    q = [v for v in own_light().values() if v["measured"]]
    x, y = (np.log10([v[k] for v in q]) for k in ("distance", "density"))
    slope, level = np.polyfit(x, y, 1)
    rng, again = np.random.default_rng(1), []
    for _ in range(tries):
        k = rng.integers(0, len(x), len(x))
        if np.ptp(x[k]) > 0.3:
            again.append(np.polyfit(x[k], y[k], 1)[0])
    from scipy.stats import spearmanr
    rank, found = spearmanr(x, y), own_light()
    both = {k: v / found[k]["density"] for k, v in Lit.RADIO_DENSITY.items()
            if k in found and found[k]["measured"]}
    return {"discs": len(q), "only a lower limit": len(found) - len(q), "slope": float(slope),
            "slope error": float(np.std(again)), "density at 30 arcsec": float(
                10 ** (level + slope * np.log10(30.0))), "rank correlation": float(rank.statistic),
            "by chance": float(rank.pvalue),
            "ours and published": {k: [found[k]["density"], v] for k, v in Lit.DISC_DENSITY.items()},
            "published peak over ours": {k: v / found[k]["density"]
                                         for k, v in Lit.PEAK_DENSITY.items()},
            "radio over ours": both | {"median": float(np.median(list(both.values()))),
                                       "scatter (dex)": float(np.std(np.log10(list(both.values()))))},
            "ours and boiled off by the star": {k: [found[k]["density"], float(
                boiled_off(found[k]["distance"], v))] for k, v in Lit.FRONTS.items()}}


def light(radius: float = 1.35) -> dict:
    """The proplyd's light within ``radius`` (1e-16 erg/s/cm2), less that of its surroundings, and
    the density that makes its [N II] ratio at an ordinary temperature. Its tail is kept out of the
    surroundings."""
    m = maps()
    top = np.unravel_index(np.nanargmax(m["[N II] 5755"]), m["east"].shape)
    e0, n0 = m["east"][top], m["north"][top]
    de, dn = m["east"] - e0, m["north"] - n0
    r, angle = np.hypot(de, dn), np.degrees(np.arctan2(de, dn)) % 360
    inside = r < radius
    around = (r > radius + 0.2) & (r < radius + 0.7) & ~((angle > 110) & (angle < 170))
    flux = {k: float(m["pixels"] * (np.nansum(m[k][inside]) - np.nanmedian(m[k][around])
                                    * inside.sum()) / 1e4) for k in LINES}
    core = r < 0.4                                             # where the dense gas is
    peak = {k: float(np.nansum(m[k][core]) - np.nanmedian(m[k][around]) * core.sum())
            for k in LINES}
    c = float(A.c_hbeta(peak["Ha"] / peak["Hb"], 2.83, O.R_V))
    dust = 10 ** (c * (A.reddening(5754.6, O.R_V) - A.reddening(6583.5, O.R_V)))
    ratio = peak["[N II] 5755"] / peak["[N II] 6584"]
    diag, dens = A.diagnostic("T[N II]"), np.logspace(3, 7, 400)
    find = lambda t: float(np.interp(ratio * dust / (1 + G.NII_PAIR),          # noqa: E731
                                     np.array([float(diag.ratio(t, n)) for n in dens]), dens))
    return {"east": float(e0), "north": float(n0), "flux": flux, "ratio": ratio, "c": c,
            "ratio without dust": float(ratio * dust),
            "density for 8,000, 9,000, 10,000 K": [find(t) for t in (8e3, 9e3, 1e4)],
            "[Cl III] 5538/5518": flux["[Cl III] 5538"] / flux["[Cl III] 5518"]}


if __name__ == "__main__":
    print({k: v for k, v in discs().items() if k != "places"})
    print(density_trend())
    print(light())
