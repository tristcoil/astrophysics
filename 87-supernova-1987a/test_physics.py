"""Self-tests: does each tool give the right answer where the answer is known?

    python test_physics.py

The first part needs no data. The second part looks at a few real exposures (skipped without them), checks the results of
a finished run against the published ones, and that the numbers in README.md are the numbers in results.json.
"""

from __future__ import annotations

import copy
import hashlib
import json
import re
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares
from scipy.signal import fftconvolve
from scipy.special import erf

import align as A
import arrival
import beads
import combine as M
import config as C
import cosmics
import debris as D
import distance
import expansion
import exposures as E
import gaia
import grid
import lightcurves as LC
import lighttravel as LT
import necklace as N
import outside
import photometry as P
import ringfit
import scattered
import southwest
import stars
import uvlines as U
import webb as W
import xray

PASSED, FAILED = [], []


def check(name: str, ok: bool, detail: str = "") -> None:
    (PASSED if ok else FAILED).append(name)
    print(f"{'ok  ' if ok else 'FAIL'}  {name}{': ' + detail if detail else ''}", flush=True)


def close(name: str, got: float, want: float, tol: float) -> None:
    check(name, abs(got - want) <= tol, f"{got:.5g} (expected {want:.5g} +- {tol:.2g})")


# --- the sky ------------------------------------------------------------------------------------------------------------

def test_grid() -> None:
    from astropy.wcs import WCS
    X, Y = np.random.default_rng(1).uniform(0, C.NPIX, (2, 500))
    ra, dec = grid.grid_to_sky(X, Y)
    back = np.hypot(*(np.array(grid.sky_to_grid(ra, dec)) - [X, Y]))
    check("sky -> grid -> sky returns to the start", back.max() < 1e-6, f"{back.max():.1e} px")
    x, y = WCS(grid.header()).all_world2pix(ra, dec, 0)
    check("our grid is the one the FITS header describes (astropy)", np.hypot(x - X, y - Y).max() < 1e-5, f"{np.hypot(x - X, y - Y).max():.1e} px")
    x0, y0 = grid.sky_to_grid(C.RA0 + 1 / 3600 / np.cos(np.radians(C.DEC0)), C.DEC0)
    x1, y1 = grid.sky_to_grid(C.RA0, C.DEC0 + 1 / 3600)
    check("east is left, north is up", abs(x0 - grid.MID + 50) < 0.01 and abs(y1 - grid.MID - 50) < 0.01 and abs(y0 - grid.MID) < 0.01 and abs(x1 - grid.MID) < 0.01)


def test_units() -> None:
    # 1 mas per day at 49.59 kpc, the long way round: angle x distance / time
    want = np.radians(1e-3 / 3600) * C.DISTANCE_KPC * C.KPC_CM / 1e5 / C.DAY_S
    close("1 mas a day is so many km/s", C.kms_per_mas_day(), want, want * 1e-6)
    close("day 0 falls on 23 February 1987", C.year_of(0), 1987 + (31 + 22 + 0.316 - 0.25) / 365.25, 1e-4)      # Julian year 1987.0 = January 1, 6 h
    close("a ring 0.85 arcsec in radius is 243.5 light-days wide at 49.59 kpc", LT.distance_kpc(243.5, 0.850), 49.59, 0.05)
    close("luminosity = flux on a sphere around the star", W.luminosity(1e-15) / (4 * np.pi * (49.59 * 3.0857e21) ** 2 * 1e-15), 1, 1e-4)


def test_moving_frame() -> None:
    one = lambda v: np.array([float(v)])  # noqa: E731
    motion = (1.77, 0.45)

    def star(pmra, pmdec):
        return gaia.GaiaStars(np.array([1]), one(C.RA0 + 0.002), one(C.DEC0 + 0.001), 2017.5, one(pmra), one(pmdec), one(.02), one(.02), one(.02), one(.02), one(0), one(.02), one(1), one(18), one(18), one(18), one(0), one(0))

    p = np.array([gaia.comoving(star(*motion), y, motion)[:2] for y in (1994.1, 2010.0, 2025.7)])[..., 0]
    check("a star that travels with the Cloud stands still in our movie", np.ptp(p, 0).max() < 1e-9)
    p = np.array([gaia.comoving(star(motion[0] + 10, motion[1] - 5), y, motion)[:2] for y in (2000.0, 2020.0)])[..., 0]
    check("a foreground star moves through it", abs(p[1, 0] - p[0, 0] - 0.200) < 0.002 and abs(p[1, 1] - p[0, 1] + 0.100) < 0.002, f"{(p[1, 0] - p[0, 0]) * 1e3:.0f}, {(p[1, 1] - p[0, 1]) * 1e3:.0f} mas in 20 years")


def test_dust() -> None:
    close("dust dims yellow light (V) by R_V x E(B-V)", P.extinction(5494.5, 0.19, 3.1), 0.589, 0.002)
    close("blue minus yellow is E(B-V), by definition", P.extinction(1e4 / 2.27, 1, 3.1) - P.extinction(1e4 / 1.82, 1, 3.1), 1.0, 0.002)
    close("red over yellow (Cardelli et al. 1989, table 3: 0.751)", P.extinction(1e4 / 1.43, 1, 3.1) / 3.1, 0.751, 0.003)


# --- stars, alignment, stacking ---------------------------------------------------------------------------------------------

def test_star_fit() -> None:
    rng = np.random.default_rng(2)
    img = rng.normal(0, 1.0, (200, 200)) + 5
    x, y = rng.uniform(15, 185, (2, 30))
    yy, xx = np.mgrid[:200, :200]
    f = rng.uniform(300, 3000, 30)
    alone = np.array([np.sort(np.hypot(x - a, y - b))[1] > 12 for a, b in zip(x, y)])
    x, y, f = x[alone], y[alone], f[alone]
    for a, b, s in zip(x, y, f):                              # stars integrated over the pixels
        g = lambda c, u: 0.5 * np.diff(erf((np.arange(201) - 0.5 - c) / 1.1 / np.sqrt(2)))[u]  # noqa: E731
        img += s * g(b, yy[:, 0])[:, None] * g(a, xx[0])[None]
    r = stars.fit(img, np.ones(img.shape), np.zeros(img.shape, bool), x + 0.3, y - 0.2, 1.1)
    z = np.r_[(r["x"] - x) / r["ex"], (r["y"] - y) / r["ey"]]
    check("star positions are right within their errors", abs(z.std() - 1) < 0.35 and abs(z.mean()) < 0.5, f"{len(x)} stars, scatter {z.std():.2f} of the stated error")
    z = (r["flux"] - f) / r["e_flux"]
    check("and so is their light", abs(z.std() - 1) < 0.45, f"scatter {z.std():.2f} of the stated error")


def test_alignment() -> None:
    rng = np.random.default_rng(3)
    n = 60
    x, y = rng.uniform(-900, 900, (2, n))
    a, b = 3e-4, -2e-4                                            # scale and rotation
    e = np.full(n, 0.02)
    dx, dy = 0.71 + a * x - b * y + rng.normal(0, 0.05, n), -1.32 + b * x + a * y + rng.normal(0, 0.05, n)
    dx[:6] += rng.uniform(2, 9, 6)                              # wrong stars
    al, use, *_ = A.solve(dict(Xh=grid.MID + x, Yh=grid.MID + y, dX=dx, dY=dy, e_fit=e, e_star=e), 1.0)
    check("shift found among wrong stars", np.hypot(al.shift[0] - 0.71, al.shift[1] + 1.32) < 0.03, f"{np.hypot(al.shift[0] - 0.71, al.shift[1] + 1.32) * A.MAS:.2f} mas off, error given {al.err:.2f}")
    check("rotation and scale found", abs(al.M[0, 0] - a) < 3e-5 and abs(al.M[1, 0] - b) < 3e-5, f"{al.M[0, 0] * 1e6:.0f} and {al.M[1, 0] * 1e6:.0f} ppm (300 and -200 built in)")
    check("wrong stars thrown out", not use[:6].any() and use[6:].sum() >= n - 8)
    al, *_ = A.solve(dict(Xh=grid.MID + x[:2], Yh=grid.MID + y[:2], dX=dx[:2], dY=dy[:2], e_fit=e[:2], e_star=e[:2]), 1.0)
    check("two stars are too few: no alignment is claimed", al.n < A.LEAST)


def test_drizzle() -> None:
    ny = nx = 90
    yy, xx = np.mgrid[:ny, :nx].astype(float)
    t, k = np.radians(27), 2.28                                   # a camera of 45.6-mas pixels, turned
    pm = np.stack([500 + k * (np.cos(t) * (xx - 45) - np.sin(t) * (yy - 45)), 500 + k * (np.sin(t) * (xx - 45) + np.cos(t) * (yy - 45))], -1)
    img, _, _ = M._drizzle([(np.full((ny, nx), 3.0, np.float32), np.ones((ny, nx)), np.full((ny, nx), 0.04), pm)], 1.0, var=True)
    mid = np.s_[460:540, 460:540]
    check("stacking keeps surface brightness", bool(np.allclose(img[mid], 3.0, atol=1e-4)))
    star = np.exp(-0.5 * ((xx - 46.3) ** 2 + (yy - 43.8) ** 2) / 1.4**2)
    out = np.nan_to_num(M._drizzle([(star.astype(np.float32), np.ones((ny, nx)), None, pm)], 1.0)[0][400:600, 400:600])
    j, i = np.mgrid[400:600, 400:600]
    want = [ndi.map_coordinates(pm[..., q], [[43.8], [46.3]], order=1)[0] for q in (0, 1)]
    off = np.hypot((out * i).sum() / out.sum() - want[0], (out * j).sum() / out.sum() - want[1])
    check("and the place of a star", off < 0.01, f"{off * A.MAS:.2f} mas off")
    close("and its light", float(out.sum() / k**2 / star.sum()), 1.0, 2e-3)


def test_cosmics() -> None:
    rng = np.random.default_rng(4)
    yy, xx = np.mgrid[:120, :120]
    sky = 10 + 400 * np.exp(-0.5 * ((xx - 60.2) ** 2 + (yy - 59.7) ** 2) / 1.3**2)
    img = sky + rng.normal(0, 1, sky.shape) * np.sqrt(4 + sky)
    hits = np.zeros(sky.shape, bool)
    hits[rng.integers(5, 115, 60), rng.integers(5, 115, 60)] = True
    hits &= np.hypot(xx - 60, yy - 60) > 8
    f = E.Frame("made-up", "UVIS", "F625W", "x", 1, img + 300.0 * hits, np.zeros(sky.shape, bool), None, 55000.0, 100.0, 4.0, 1.0, 0.04)
    got = cosmics.flag_against(f, sky)
    check("cosmic rays are found against the model of the sky", got[hits].all() and got[~ndi.binary_dilation(hits, cosmics.BOX)].mean() < 1e-3, f"{got[hits].sum()} of {hits.sum()}, false alarms {got[~ndi.binary_dilation(hits, cosmics.BOX)].mean() * 100:.2f}%")
    check("and the star is left alone", not got[np.hypot(xx - 60, yy - 60) < 5].any())


# --- the ring -----------------------------------------------------------------------------------------------------------------

def _ring_picture(a=0.80, q=0.73, pa=83.0, s=0.06, spots=(), blur=0.035, inside=0.0) -> np.ndarray:
    """A made-up ring on the mosaic grid: Gaussian across, hot spots [(phi, strength)], blurred like a star. Peak brightness about 1."""
    k = np.arange(C.NPIX)
    E_, N_ = np.meshgrid(-(k - grid.MID) * C.SCALE, (k - grid.MID) * C.SCALE)
    phi, rho = N.from_sky(E_, N_, 0.0, 0.0, q, pa)
    w = 1 + sum(f * np.exp(-0.5 * (((phi - p + 180) % 360 - 180) / 4) ** 2) for p, f in spots)
    img = np.exp(-0.5 * ((rho - a) / s) ** 2) * w + inside * np.exp(-0.5 * (E_**2 + N_**2) / 0.08**2)
    return ndi.gaussian_filter(img, blur / C.SCALE)


def test_ring_geometry() -> None:
    p, r = np.random.default_rng(5).uniform([0, 0.5], [360, 1.5], (100, 2)).T
    phi, rho = N.from_sky(*N.to_sky(p, r, 0.01, -0.02, 0.73, 83.0), 0.01, -0.02, 0.73, 83.0)
    check("ring plane -> sky -> ring plane", np.abs((phi - p + 180) % 360 - 180).max() < 1e-6 and np.abs(rho - r).max() < 1e-9)
    e, n = N.to_sky(83.0, 1.0, 0, 0, 0.73, 83.0)
    close("the long axis points to position angle 83 (north through east)", np.degrees(np.arctan2(e, n)) % 180, 83.0, 1e-6)
    pol = N.unroll(_ring_picture(), 0.0)
    f = N.ellipse(*expansion.radii(pol, "ridge"), clip=4)
    check("an unrolled made-up ring is straight", abs(f["a"] - 0.80) < 0.004 and abs(f["q"] - 0.73) < 0.006 and abs(f["pa"] - 83) < 1.0, f"a {f['a'] * 1e3:.1f} mas (800), q {f['q']:.3f} (0.73), PA {f['pa']:.1f} (83)")


def test_ring_fit() -> None:
    rng = np.random.default_rng(6)
    n, pix, turn = 60, 0.0455, np.radians(35)                    # a cutout of WFPC2's camera, rolled by 35 degrees
    A_ = np.array([[-np.cos(turn), np.sin(turn)], [np.sin(turn), np.cos(turn)]]) / pix
    over = 3
    k = np.arange(-12 * over, 12 * over + 1) / over
    psf = np.exp(-0.5 * (k[:, None] ** 2 + k[None] ** 2) / 0.8**2)
    blank = ringfit.Shot(np.zeros((n, n)), np.ones((n, n)), np.zeros((n, n), bool), np.array([29.3, 30.4]), A_, psf, over)
    parts = ringfit.ring_parts(blank.E, blank.N, 0.012, -0.007, 0.821, 0.731, 82.0, 0.05)
    sky = blank.blur(100 * (parts[0] + 0.25 * parts[1] - 0.15 * parts[2]) + 60 * np.exp(-0.5 * (blank.E**2 + blank.N**2) / 0.06**2)) + 4
    shots = [ringfit.Shot(sky + rng.normal(0, 1.5, sky.shape), np.full(sky.shape, 1.5), blank.bad, blank.p0, A_, psf, over) for _ in range(2)]
    f = ringfit.fit(shots)
    check("the ring's size is recovered from noisy, blurred pixels", abs(f["a"] - 0.821) < 4 * f["err"]["a"] and f["err"]["a"] < 0.002, f"{f['a'] * 1e3:.2f} +- {f['err']['a'] * 1e3:.2f} mas (821 built in)")
    check("so are its shape and direction", abs(f["q"] - 0.731) < 4 * f["err"]["q"] and abs(f["pa"] - 82) < 4 * f["err"]["pa"], f"q {f['q']:.4f} (0.731), PA {f['pa']:.2f} (82)")
    close("and the fit is as good as the noise allows", f["chi2"], 1.0, 0.06)


def test_expansion() -> None:
    day = np.arange(7800.0, 11400.0, 450.0)
    k = C.kms_per_mas_day()
    pol = [N.unroll(_ring_picture(a=0.80 + 680 / k * (d - 7800) / 1e3), 0.0) for d in day]
    for kind in expansion.KINDS:
        a = np.array([N.ellipse(*expansion.radii(p, kind), clip=4)["a"] * 1e3 for p in pol])
        v, e = expansion.speed(day, a, 7700, 11500)
        close(f"a ring that grows by 680 km/s, measured by its {kind}", v, 680, 30)
    # a ring that stands still while its outer rim gets brighter: only the crest is honest
    pol = [N.unroll(_ring_picture(a=0.80) + 0.25 * (d - 7800) / 3600 * _ring_picture(a=0.95, s=0.05), 0.0) for d in day]
    v = {kind: expansion.speed(day, np.array([N.ellipse(*expansion.radii(p, kind), clip=4)["a"] * 1e3 for p in pol]), 7700, 11500)[0] for kind in expansion.KINDS}
    check("new light outside fakes an expansion in the wide Gaussian and the centre of light, hardly in the crest", abs(v["ridge"]) < 120 and v["gauss"] > 200 and v["centroid"] > 400, ", ".join(f"{a} {b:.0f}" for a, b in v.items()) + " km/s")


def test_apertures() -> None:
    img = np.full((C.NPIX, C.NPIX), 2.0)
    f, holes = P.aperture_sum(img, 0.9, 0.73, 83.0)
    close("an even sky gives brightness x area", f, 2 * np.pi * 0.9**2 * 0.73, 2 * np.pi * 0.9**2 * 0.73 * 2e-3)
    img[500:506, 500:506] = np.nan
    g, holes = P.aperture_sum(img, 0.9, 0.73, 83.0)
    check("missing pixels are filled in, not lost", abs(g / f - 1) < 1e-3 and holes > 0, f"{holes * 100:.2f}% missing")
    close("3,000 km/s reach 0.5 arcsec on day 14,300", P.semi_major(3000, 14300), 0.4996, 0.001)


def test_light_curve() -> None:
    """Three cameras with different scales, a detector that ages, a peak: all built in, all recovered?"""
    day = np.r_[np.linspace(2600, 5400, 8), np.linspace(5800, 7250, 7), np.linspace(7350, 8050, 3), np.linspace(8300, 14000, 16)]
    group = np.array(["WFPC2"] * 8 + ["HRC"] * 7 + ["WFPC2 late"] * 3 + ["UVIS"] * 16)
    truth = np.log(0.25 + 0.75 * np.exp(-0.5 * ((day - 8200) / np.where(day < 8200, 1100, 3200)) ** 2))
    loss = np.where([g.startswith("WFPC2") for g in group], -0.021 * (day - day[0]) / 1e3, 0.0)
    off, peak, sig = [], [], []
    for seed in range(6):
        rng = np.random.default_rng(seed)
        y = truth + 0.8 * loss + np.select([np.char.startswith(group, "WFPC2"), group == "HRC"], [0.12, 0.05], 0.0) + rng.normal(0, 0.01, len(day))
        s = LC.smooth(day, y, group, loss)
        p = LC.peak(s | dict(red=1.0), 6000, 11000)
        off.append([-s["offsets"][c][0] + v for c, v in (("WFPC2", 0.12), ("HRC", 0.05))])
        peak.append(p["day"])
        sig.append(0.5 * (p["high"] - p["low"]))
    off = np.array(off)
    check("the cameras' factors come out of the light curve itself", np.abs(off.mean(0)).max() < 0.02 and np.abs(off).max() < 0.05, f"off by {off.mean(0)[0] * 100:+.1f}% and {off.mean(0)[1] * 100:+.1f}% on average, at most {np.abs(off).max() * 100:.1f}%")
    check("the day of greatest light; a smooth curve places so lopsided a top a little late", abs(np.mean(peak) - 8200) < 300 and np.mean(np.abs(np.array(peak) - 8200) < 2 * np.array(sig)) > 0.8, f"{np.mean(peak):.0f} (8200), given error {np.mean(sig):.0f}")


def test_beads() -> None:
    day = np.linspace(2600, 14000, 34)
    f = 1.0 + 9 / (1 + np.exp(-(day - 6200) / 220)) * np.where(day > 7900, np.exp(-(day - 7900) / 4500), 1)
    h = beads.history(day, f * np.random.default_rng(7).normal(1, 0.015, 34))
    check("one hot spot: quiet level, day of half light, day of greatest light", abs(h["quiet"] - 1) < 0.08 and abs(h["half_day"] - 6200) < 150 and abs(h["peak_day"] - 7900) < 450, f"{h['quiet']:.2f} (1), day {h['half_day']:.0f} (6200), day {h['peak_day']:.0f} (7900)")


def test_outside() -> None:
    rng = np.random.default_rng(8)
    day = np.linspace(8300, 14100, 16)
    where = np.ones((len(outside.RHO), len(outside.PHI)), bool)
    where[outside.RHO < 0.985] = where[outside.RHO > 1.6] = False
    p, r = np.meshgrid(outside.PHI, outside.RHO)
    e, n = N.to_sky(p, r, **N.GEOMETRY)
    real = [(40.0, 1.10, 9000), (150.0, 1.20, 11000), (290.0, 1.05, 12000)]            # azimuth, distance, day of switching on

    def film(colour: float) -> np.ndarray:
        out = []
        for d in day:
            img = np.exp(-(r - 0.8) / 0.08) * 3e-16 * (1 + 0.1 * np.sin(np.radians(p)))         # the ring's outer slope
            for a, b, t in real:
                x, y = N.to_sky(a, b, **N.GEOMETRY)
                img = img + colour * 6e-19 * np.clip((d - t) / 800, 0, 1) / (2 * np.pi * outside.STAR_SIGMA**2) * np.exp(-0.5 * ((e - x) ** 2 + (n - y) ** 2) / outside.STAR_SIGMA**2)
            img = img + ndi.gaussian_filter(rng.normal(0, 1, img.shape), (2, 3), mode=("nearest", "wrap")) * 6e-17
            out.append(outside.matched(outside.knots(img)))
        return np.array(out)

    R, B = film(1.0), film(0.8)
    got = outside.search(R, B, where, day, day)
    hit = [any(abs((q["phi"] - a + 180) % 360 - 180) < 4 and abs(q["rho"] - b) < 0.04 for q in got) for a, b, _ in real]
    check("three made-up lights outside the ring are found, and nothing else", all(hit) and len(got) == 3, f"{sum(hit)} of 3, {len(got) - sum(hit)} false")
    f = {round(q["phi"], -1): q["change"] for q in got}
    check("their brightness is right", all(abs(v / 6e-19 - 1) < 0.25 for v in f.values()), ", ".join(f"{v / 6e-19:.2f}" for v in f.values()))
    q = min(got, key=lambda q: abs(q["phi"] - 40))
    close("and so is the day of half light", outside.switch_on(day, np.array(q["flux"])), 9400, 250)
    check("run backwards in time the search finds none", len(outside.search(R[::-1], B[::-1], where, day[::-1], day[::-1])) == 0)


# --- the light echo -----------------------------------------------------------------------------------------------------------

def _echo(t: np.ndarray, R: float, tilt: float, tau: float, width: float) -> np.ndarray:
    """The echo of an even ring by brute force: a million points of it, each switched on at its own moment and fading."""
    rng = np.random.default_rng(20)
    r, phi = R * (1 + width / 2.3548 * rng.normal(size=1_000_000)), rng.uniform(0, 2 * np.pi, 1_000_000)
    d = np.sort(r * (1 - np.sin(np.radians(tilt)) * np.cos(phi)))
    up = np.cumsum(np.exp((d - 1000) / tau))
    k = np.searchsorted(d, t)
    return np.where(k > 0, up[np.maximum(k - 1, 0)], 0) * np.exp(-(t - 1000) / tau) / len(d)


def test_echo_curve() -> None:
    even = np.ones(180)
    t = np.arange(1.0, 700.0, 3.0)
    b = np.interp(t, distance.GRID, distance.light(distance.delays(243.0, 43.0, even), 300.0, 0.0))
    c = _echo(t, 243.0, 43.0, 300.0, distance.WIDTH)
    check("the light curve of a flashed ring, against a sum over a million points of it", np.abs(b - c).max() < 0.035 * c.max() and np.sqrt(np.mean((b - c) ** 2)) < 0.005 * c.max(), f"within {np.abs(b - c).max() / c.max() * 100:.1f}% of the peak everywhere, {np.sqrt(np.mean((b - c) ** 2)) / c.max() * 100:.2f}% on average")
    s = LT.curve(t, 243.0, 43.0, 1e9)
    first, last = 243 * (1 - np.sin(np.radians(43))), 243 * (1 + np.sin(np.radians(43)))
    check("the near side lights up first, the far side last", (s[t < first - 3] == 0).all() and (s[t > last + 3] > 0.999).all() and (s[(t > first + 6) & (t < last - 6)] < 0.995).all(), f"days {first:.0f} and {last:.0f}")
    close("first + last day = twice the radius in light-days, whatever the tilt", first + last, 486, 1e-9)


def test_echo_fit() -> None:
    rng = np.random.default_rng(9)
    image = np.ones(180)
    t = np.sort(rng.uniform(50, 790, 70))
    data = []
    for amp, tau in ((400, 330), (150, 250), (60, 300)):
        f = amp * _echo(t, 243.0, 43.3, tau, distance.WIDTH)
        data.append((t, f + rng.normal(0, 0.05 * f.max(), len(t)), np.full(len(t), 0.05 * f.max())))
    s = distance.sample(data, image, rise_max=0.04, steps=900)
    R, e = s["median"][0], 0.5 * (s["high"][0] - s["low"][0])
    check("the ring's true size is recovered from a noisy echo", abs(R - 243) < 3 * e and e < 8, f"{R:.1f} +- {e:.1f} light-days (243 built in)")
    late = distance.light(distance.delays(215.0, 43.3, image), 300.0, 45.0)
    fast = distance.light(distance.delays(243.0, 43.3, image), 300.0, 0.0)
    near = lambda c: np.interp(0.5, c[:900] / c.max(), distance.GRID[:900])  # noqa: E731
    check("why the ring gives two distances: a small ring that glows up slowly peaks when a big one does that glows at once", abs(distance.GRID[late.argmax()] - distance.GRID[fast.argmax()]) < 30 and abs(near(late) - near(fast)) < 30,
          f"half light on days {near(late):.0f} and {near(fast):.0f}, peak on days {distance.GRID[late.argmax()]:.0f} and {distance.GRID[fast.argmax()]:.0f}")


def test_ultraviolet_lines() -> None:
    rng = np.random.default_rng(10)
    w = np.arange(1150.0, 1978.0, 1.68)
    tw = np.arange(1150.0, 1978.0, 0.4)
    tf = 4e-14 * (1 - 0.5 * sum(np.exp(-0.5 * ((tw - c) / 2.5) ** 2) for c in (1260, 1302, 1335, 1394, 1403, 1527, 1548, 1608, 1671)))
    z = 1 + C.V_SYSTEM / C.C_KMS
    ratio, moved = [], []
    for _ in range(12):
        shift, F = rng.uniform(-1.5, 1.5), 2.5e-13
        G = sum(a * np.exp(-0.5 * ((w - l * z) / 2.548) ** 2) for l, a in U.LINES["N III] 1750"][0]) / (np.sqrt(2 * np.pi) * 2.548)
        f = 1.1 * np.interp(w - shift, tw, tf) + F * G
        e = np.full(len(w), 2.5e-15)
        s = dict(w=w, f=f + rng.normal(0, 1, len(w)) * e, s=e, q=np.zeros(len(w), int))
        s["shift"], s["scale"] = U.align(s, tw, tf)
        s["move"] = 0.0
        ratio.append(U.measure(s, tw, tf, "N III] 1750")[0] / F)
        moved.append(s["shift"] - shift)
    check("a line of known strength between the neighbours' starlight", abs(np.mean(ratio) - 1) < 0.05, f"{np.mean(ratio):.3f} +- {np.std(ratio) / np.sqrt(12):.3f} of what was put in")
    check("wavelength slips are found from the neighbours' own lines", np.std(moved) < 0.2, f"to {np.std(moved):.2f} A")


# --- the debris -------------------------------------------------------------------------------------------------------------------

def _debris(day: float, blur: float) -> np.ndarray:
    """A lopsided blob in free expansion, as our cutouts show it."""
    half = int(round(D.HALF / C.SCALE))
    k = np.arange(-half, half + 1) * C.SCALE
    e, n = np.meshgrid(-k, k)
    one = P.semi_major(1000.0, day)
    img = sum(f * np.exp(-0.5 * ((e / one - a) ** 2 + (n / one - b) ** 2) / s**2) for f, a, b, s in ((1, 0.2, 0.9, 0.5), (0.8, -0.3, -0.8, 0.6), (0.5, 0.9, -0.2, 0.4), (0.4, -0.8, 0.5, 0.4)))
    return ndi.gaussian_filter(img, blur / C.SCALE)


def test_debris() -> None:
    f, r, e = D.stretch(_debris(7000, 0.0267), 0.0267, 7000, _debris(14000, 0.0345), 0.0345, 14000)
    check("twice the age, twice the size: the stretch between two pictures", abs(f - 2) < 0.03 and r > 0.99, f"x{f:.3f}")
    day = np.array([5000.0, 6000, 7000, 8300, 9500, 11000, 12500, 14100])
    size = 0.03 * (day - 400) * np.random.default_rng(11).normal(1, 0.006, 8)
    w = D.wind_back(day, size, 0.006 * size / size)
    check("winding the growth back finds the day it began", abs(w["start"] - 400) < 3 * w["e_start"] + 60, f"day {w['start']:.0f} +- {w['e_start']:.0f} (400 built in)")
    img = _debris(14000, 0.0345)
    check("west and east: a picture turned over gives the inverse", abs(D.sides(img, 14000) * D.sides(img[::-1, ::-1], 14000) - 1) < 1e-6)


# --- X-rays -----------------------------------------------------------------------------------------------------------------------

def test_xray() -> None:
    rng = np.random.default_rng(12)
    e = xray.HC / np.exp(np.arange(np.log(xray.HC / 8.5), np.log(xray.HC / 0.45), xray.STEP) + 0.5 * xray.STEP)
    per_kev = 5e-2 * np.exp(-e / 0.5) + 9e-4 * np.exp(-e / 1.5)          # photons/s/cm2/keV, about as bright as the supernova
    n_bin = per_kev * e * xray.STEP                                    # photons/s/cm2 in each bin
    expo = 1e5 * 80 / (1 + ((e - 1.8) / 2) ** 2)                         # seconds x cm2
    for band, (lo, hi) in xray.BANDS.items():
        m = (e >= lo) & (e < hi)
        want = float((n_bin * e)[m].sum() * xray.KEV * 1e13)
        got = np.array([xray.flux([dict(energy=e, net=c, var=c, expo=expo)], band) for c in rng.poisson(n_bin * expo, (40, len(e))).astype(float)])
        check(f"X-ray flux from photon counts, {band} band", abs(got[:, 0].mean() / want - 1) < 0.02 and 0.6 < got[:, 0].std() / got[:, 1].mean() < 1.5, f"{got[:, 0].mean() / want:.3f} of what was put in; error given / true {got[:, 1].mean() / got[:, 0].std():.2f}")
    p = np.array([0.03, -0.05, 0.85, 0.28, np.log(9000), -0.25, -0.2, 0.0, 0.0, np.log(0.02)])
    model = xray.ring_model(p)
    r = [xray.west_east(rng.poisson(model).astype(float)) for _ in range(2)]
    clean = xray.west_east(model)
    check("radius of a made-up X-ray ring", all(abs(q["radius"] - 0.85) < 0.03 for q in r), ", ".join(f"{q['radius']:.3f}" for q in r) + " arcsec (0.85)")
    check("which side is brighter", clean["ratio"] > 1.2 and all(abs(q["ratio"] - clean["ratio"]) < 4 * q["err"] for q in r), ", ".join(f"{q['ratio']:.2f} +- {q['err']:.2f}" for q in r) + f" (without noise {clean['ratio']:.2f})")


# --- Webb and the southwest ---------------------------------------------------------------------------------------------------------

def _cube(rng, at=(0.04, -0.07), fwhm=0.2, line=4.5292, speed=-265.0) -> tuple[W.Cube, float]:
    """A point with one line on top of smooth surroundings."""
    k = np.arange(-15, 16) * 0.05
    e, n = -k, k
    wave = np.arange(4.50, 4.56, 0.0006)
    Em, Nm = np.meshgrid(e, n)
    v = (wave / line - 1) * C.C_KMS - C.V_SYSTEM
    s = fwhm / 2.3548
    spec = 3.0 * np.exp(-0.5 * ((v - speed) / 60) ** 2)                 # MJy/sr x arcsec^2
    point = np.exp(-0.5 * ((Em - at[0]) ** 2 + (Nm - at[1]) ** 2) / s**2) / (2 * np.pi * s * s)
    smooth = 20 + 15 * Em - 9 * Nm + 12 * Em * Nm
    d = spec[:, None, None] * point + smooth[None] + rng.normal(0, 0.5, (len(wave), 31, 31))
    return W.Cube("made-up", 14000.0, wave, d, np.full(d.shape, 0.5), e, n, 0.05), float((spec * np.gradient(wave)).sum())


def test_point_source() -> None:
    rng = np.random.default_rng(13)
    c, want = _cube(rng)
    s, err = W.point_spectrum(c, c.e, c.n, (0.04, -0.07), 0.2, 0.4)
    v = c.velocity(4.5292)
    close("light of a point buried in smooth surroundings", float((s * np.gradient(c.wave)).sum() / want), 1, 0.06)
    f = W.gaussians(v, s, err, [(-250.0, 150.0, 1.0)])["lines"][0]
    check("and its speed along our line of sight", abs(f["v"] + 265) < 4 * f["e_v"] and f["e_v"] < 5, f"{f['v']:.1f} +- {f['e_v']:.1f} km/s (-265)")
    d = W.line_map(c, 4.5292, -500, -50, ((-1900, -900), (300, 1300)))
    E_, N_ = np.meshgrid(c.e, c.n)
    p = W.fit_spot(E_.ravel(), N_.ravel(), d.ravel(), start=(0.0, 0.0))
    check("and its place", np.hypot(p["e"] - 0.04, p["n"] + 0.07) < 0.004, f"{np.hypot(p['e'] - 0.04, p['n'] + 0.07) * 1e3:.1f} mas off")
    # 1 MJy/sr x arcsec^2 at 5 micron: 1e-17 erg/s/cm2/Hz/sr x sr x c/lambda^2
    one = W.to_flux(W.Cube("x", 0, np.array([5.0]), None, None, None, None, 0.1), np.array([1.0]))[0]
    close("astronomers' units (MJy per steradian) to a flux", one, 1e-17 * (np.pi / 648000) ** 2 * 2.99792458e10 / (5e-4) ** 2 / 1e4, one * 1e-6)


def test_vacuum() -> None:
    for name, air, vac in (("[O III]", 5006.843, 5008.240), ("[O III], the weak twin", 4958.911, 4960.295), ("H-beta", 4861.333, 4862.691), ("H-alpha", 6562.80, 6564.614)):
        close(f"wavelength in vacuum: {name}", float(arrival.vacuum(np.array(air))), vac, 0.01)


def test_in_space() -> None:
    day, v = 14000.0, 2000.0
    k = C.kms_per_mas_day() * 1e3 / day
    s = arrival.in_space(0.3, -0.4, v, day)
    close("free flight: depth = speed x age", s["depth"], v / k, 1e-9)
    close("and the whole speed is the distance over the age", s["speed"], np.hypot(0.5 * k, v), 1e-6)
    # a point of the ring's plane, its northern side nearer to us (approaching)
    q, pa = N.GEOMETRY["q"], np.radians(N.GEOMETRY["pa"])
    minor = 0.8 * q                                                   # a point on the short axis, to the north
    e, n = -minor * np.cos(pa), minor * np.sin(pa)
    depth = -0.8 * np.sqrt(1 - q * q)
    close("a point in the ring's plane has no height above it", arrival.in_space(e, n, depth * k, day)["height"], 0, 1e-9)


def test_twins() -> None:
    """Oxygen's two lines: is their ratio recovered through noise and a curved background?"""
    rng = np.random.default_rng(14)
    w = np.r_[np.arange(0.4980, 0.5120, 2e-6), np.arange(0.4930, 0.4980, 2e-6)]
    w.sort()
    shape = lambda line: sum(f * np.exp(-0.5 * (((w / line - 1) * C.C_KMS - C.V_SYSTEM - v) / s) ** 2) for f, v, s in ((1, 2220, 45), (0.8, 2440, 60)))  # noqa: E731
    v = np.arange(2060.0, 2620.0, 20.0)
    got = []
    for _ in range(20):
        y = 2.98 * shape(arrival.O3) + shape(arrival.O3_TWIN) + 5 + 300 * (w - 0.5) ** 2 + rng.normal(0, 0.15, len(w))
        a, b = arrival.profile([(w, y, 0)], arrival.O3, v), arrival.profile([(w, y, 0)], arrival.O3_TWIN, v)
        x = (v - v.mean()) / 300
        got.append(least_squares(lambda q: (a - q[0] * b - np.polyval(q[1:], x)) / np.sqrt(1 + q[0] ** 2), np.r_[3.0, np.zeros(4)]).x[0])
    check("ratio of the two oxygen lines, recovered through noise and a curved background", abs(np.mean(got) - 2.98) < 3.5 * np.std(got) / np.sqrt(20) + 0.01, f"{np.mean(got):.3f} +- {np.std(got) / np.sqrt(20):.3f} (2.98)")


def test_southwest_split() -> None:
    pol = N.unroll(_ring_picture(), 0.0)
    a, b = southwest.split(pol)
    close("30 of 360 degrees of an even ring", a / (a + b), 30 / 360, 0.01 * 30 / 360)
    img = _ring_picture()
    f, _ = P.aperture_sum(img, southwest.ZONE[1], N.GEOMETRY["q"], N.GEOMETRY["pa"])
    g, _ = P.aperture_sum(img, southwest.ZONE[0], N.GEOMETRY["q"], N.GEOMETRY["pa"])
    close("unrolling the ring keeps its light", (a + b) / (f - g), 1, 0.01)


# --- real exposures ---------------------------------------------------------------------------------------------------------------------

def _exposure(name: str) -> C.Exposure:
    return next(e for e in C.exposures() if e.name == name)


def test_lost_exposures() -> None:
    """In February 1996 the archive's pointing of two exposures is wrong by 1.4 arcsec. An early version of this program took them
    as they were, and the ring was 31% too faint in that picture."""
    e = _exposure("u32h040ht")
    if not e.path.exists():
        print("      no exposures here: skipped")
        return
    import mosaics
    g, motion = mosaics.stars_and_motion()
    f = E.load(e)
    al, *_ = A.align(f, g, motion[:2])
    off = np.hypot(*al.shift) * C.SCALE
    check("an exposure whose header is off by more than an arcsecond is found again", al.n >= 30 and al.rms < 12 and 1.2 < off < 1.6, f"{al.n} stars, header off by {off:.2f} arcsec, scatter {al.rms:.1f} mas")
    f = E.load(_exposure("u2og0301t") if any(q.name == "u2og0301t" for q in C.exposures()) else next(q for q in C.exposures("2003-01-05") if q.band == "R"))
    al, *_ = A.align(f, g, motion[:2])
    lost = copy.copy(f)
    lost.wcs = copy.deepcopy(f.wcs)
    k = getattr(lost.wcs, "w", lost.wcs)                             # push the header 1.2 arcsec east and 1.3 north
    k.wcs.crval = k.wcs.crval + np.array([1.2 / 3600 / np.cos(np.radians(C.DEC0)), 1.3 / 3600])
    b, *_ = A.align(lost, g, motion[:2])
    moved = (b.shift - al.shift) * C.SCALE
    check("so is one that we misplace ourselves", np.hypot(moved[0] - 1.2, moved[1] + 1.3) < 0.002 and b.n > 0.9 * al.n, f"{np.hypot(moved[0] - 1.2, moved[1] + 1.3) * 1e3:.2f} mas from where it was; {al.n} and {b.n} stars")
    few = g[np.argsort(np.where(g.g > 17, g.g, 99))[:3]]
    c, *_ = A.align(f, few, motion[:2])
    check("with three stars there is no alignment, and the exposure is left out", c.n < A.LEAST, f"{c.n} stars (at least {A.LEAST} needed)")
    info = mosaics.info()
    n = [v["stars"] for q in info.values() for v in q["frames"].values()]
    check("every exposure used has enough stars", min(n) >= A.LEAST and len(n) == sum(1 for _ in C.exposures()), f"{len(n)} exposures, at least {min(n)} stars, typically {int(np.median(n))}")


def test_scattered() -> None:
    """The ring's light that the telescope scatters inward, on a made-up ring with nothing inside."""
    if not (C.WORK / "frames.json").exists():
        print("      no pictures here: skipped")
        return
    K, _ = scattered.star_image("UVIS", "R")
    sharp = _ring_picture(blur=0.0001, s=0.045, spots=((40, 1.5), (130, 1.0), (250, 2.0), (300, 0.7)))
    img = fftconvolve(sharp, K, mode="same") * 1e-15
    model, places, q = scattered.ring_light(img, "UVIS", "R")
    day = 13000.0
    a = P.semi_major(P.DEBRIS["speed"], day)
    got, want = scattered.inside(model, places, a, P.DEBRIS["q"], P.DEBRIS["pa"]), P.aperture_sum(img - P.background(img)[0], a, P.DEBRIS["q"], P.DEBRIS["pa"])[0]
    check("light scattered into an empty middle", abs(got / want - 1) < 0.08, f"{got / want:.3f} of the truth")


# --- the finished run -------------------------------------------------------------------------------------------------------------------------

def test_results() -> None:
    if not C.RESULTS.exists():
        print("no results.json yet: run.py first")
        return
    r = json.loads(C.RESULTS.read_text())
    p = r["published"]
    check("441 exposures, 113 pictures", sum(r["exposures"].values()) == 441 and r["pictures"] == 113)
    check("exposures sit on the Gaia stars to better than a milliarcsecond", all(v["error_mas"] < 1.0 for v in r["alignment"].values()), ", ".join(f"{k} {v['error_mas']:.2f} mas" for k, v in r["alignment"].items()))
    for n, v in r["against_rosu"].items():
        check(f"brightness as published by Rosu et al. 2024, {n}", 0.96 < v["ring"][0] and v["ring"][1] < 1.04 and 0.96 < v["debris_as_measured"][0] and v["debris_as_measured"][1] < 1.05, f"ring {v['ring'][0]:.3f}-{v['ring'][1]:.3f}, debris {v['debris_as_measured'][0]:.3f}-{v['debris_as_measured'][1]:.3f}")
    a = r["ring"]["red"]
    check("the ring was brightest when others say it was", a["peak_between"][0] < p["ring_peak_day"][1] and a["peak_between"][1] > p["ring_peak_day"][0], f"day {a['peak_between'][0]:.0f}-{a['peak_between'][1]:.0f}")
    v, e = r["expansion"]["red"]["gauss"]["7700-11500"]
    check("the ring's growth, measured as Larsson et al. 2019 did", abs(v - p["ring_speed"][0]) < 2 * np.hypot(e, p["ring_speed"][1]), f"{v:.0f} +- {e:.0f} against {p['ring_speed'][0]:.0f} +- {p['ring_speed'][1]:.0f} km/s")
    x = r["xrays"]
    check("the X-ray ring's growth (Ravi et al. 2024)", abs(x["speed"] - p["xray_ring_speed"][0]) < 3 * np.hypot(x["e_speed"], p["xray_ring_speed"][1]), f"{x['speed']:.0f} +- {x['e_speed']:.0f} against {p['xray_ring_speed'][0]:.0f} +- {p['xray_ring_speed'][1]:.0f} km/s")
    check("26 hot spots, as others count", r["spots"]["red"]["number"] == p["spots"])
    c = r["centre"]
    check("the kick (Larsson et al. 2025)", abs(c["kick"][0] - p["kick"][0]) < 2 * np.hypot(c["kick"][1], p["kick"][1]), f"{c['kick'][0]:.0f} +- {c['kick'][1]:.0f} against {p['kick'][0]:.0f} +- {p['kick'][1]:.0f} km/s")
    speeds = [(k, q["core"], q["e_core"]) for k, q in c["cubes"].items() if q["significance"] > 5]
    check("the glow near the centre comes towards us as published", all(abs(v - (p["argon2_speed"] if k.startswith("miri") else p["argon6_speed"])[0]) < 25 for k, v, _ in speeds), ", ".join(f"{k} {v:.0f}" for k, v, _ in speeds))
    d = r["distance"]["fits"]
    late, now = d["ours, free"], d["ours, instant"]
    check("the ring's echo gives a distance near Panagia's if the gas glows at once, below Gould's limit if it may take its time", abs(now["distance"] - p["distance_panagia"][0]) < 2 * np.hypot(now["error"], p["distance_panagia"][1]) and late["distance"] < p["distance_gould_below"], f"{now['distance']:.1f} and {late['distance']:.1f} kpc")
    check("our own ultraviolet fluxes and the published ones give the same distances", all(abs(d[f"ours, {k}"]["distance"] - d[f"published, {k}"]["distance"]) < 1.5 for k in ("free", "instant")))
    u = r["arrival"]["uves"]
    check("the new light in the southwest is oxygen: its two lines have the ratio of atomic physics", abs(u["ratio"] - u["theory"]) < 2 * u["e_ratio"], f"{u['ratio']:.2f} +- {u['e_ratio']:.2f} ({u['theory']})")
    w = r["southwest"]
    check("the southwest brightens in every one of the last visits, far beyond the wander of other places", all(b > a_ for a_, b in zip(w["new_light"][1:], w["new_light"][2:])) and w["new_light"][-1] > 10 * w["error"][-1] and w["ratio_2025"] > w["others_2025"][1])


def test_readme() -> None:
    """Numbers quoted in README.md, written the way it writes them, computed from results.json."""
    p = C.HERE / "README.md"
    if not (p.exists() and C.RESULTS.exists()):
        return
    text, r = " ".join(p.read_text().split()).replace("−", "-"), json.loads(C.RESULTS.read_text())
    q = r["published"]
    pm = lambda v, d=0, u=" km/s": f"{v[0]:,.{d}f} ± {v[1]:,.{d}f}{u}"  # noqa: E731
    span = lambda v, d=0, s="–": f"{min(v):,.{d}f}{s}{max(v):,.{d}f}"  # noqa: E731
    five = lambda x: f"{5 * round(x / 5):,.0f}"  # noqa: E731
    red, blue, oxy, soft, hard = r["ring"]["red"], r["ring"]["blue"], r["ring"]["oxygen"], r["xrays"]["soft"], r["xrays"]["hard"]
    al, sp, sb, ex, xr = r["alignment"], r["spots"]["red"], r["spots"]["blue"], r["expansion"]["red"], r["xrays"]
    dr, db, c, sw, ar = r["debris"]["red"], r["debris"]["blue"], r["centre"], r["southwest"], r["arrival"]
    fits, rad, k = r["distance"]["fits"], r["distance"]["ring_radius_mas"], ar["knots"]
    now, late = fits["ours, instant"], fits["ours, free"]
    lines = {v["ion"]: v for v in ar["lines"]}
    argon2, argon6 = ([v["light"] / q[a] for n, v in c["cubes"].items() if n.startswith(b)] for a, b in (("argon2_light", "miri_"), ("argon6_light", "nirspec_")))
    late_by = [v["rehearsal"]["lopsided"]["late_by"] for v in (red, blue, oxy)]
    ours, theirs = (lambda b: r["scattered_on_shared_visits"][b][0]), (lambda b: r["scattered_on_shared_visits"][b][1])
    want = {
        "exposures": f"{sum(r['exposures'].values())} Hubble exposures", "pictures": f"{r['pictures']} pictures from {r['visits']} dates",
        "ring, rise": f"{red['rise']:.1f} times brighter than before", "ring, left": f"In August 2025 {red['left'] * 100:.0f}% of that was left",
        "growth, their way": f"as its authors did: {ex['gauss']['7700-11500'][0]:.0f} ± {ex['gauss']['7700-11500'][1]:.0f}", "growth, crest": f"moved at {pm(ex['ridge']['7700-11500'])} in the same years",
        "debris, rise": f"brightened {dr['rise']:.1f} times", "argon towards us": f"comes towards us at {pm(c['towards_us'])}", "kick": f"kick of {pm(c['kick'])}", "distance, at once": f"{pm((now['distance'], now['error']), 1, '')} kiloparsecs", "distance, slow": f"{pm((late['distance'], late['error']), 1, '')} if the gas may take its time",
        "Rosu, ring": f"red {span(r['against_rosu']['red']['ring'], 3)}, blue {span(r['against_rosu']['blue']['ring'], 3)}", "peak": f"day {red['peak_day']:,.0f} ({red['peak_between'][0]:,.0f}–{red['peak_between'][1]:,.0f})", "spots": f"{sp['number']}, typically brightest on day {sp['peak_median']:,.0f}",
        "table, growth": f"{pm(ex['gauss']['7700-11500'])} their way, {pm(ex['ridge']['7700-11500'], u='')} for its crest", "X-ray ring": f"| {pm((xr['speed'], xr['e_speed']))} |", "argon speed": f"| {pm(c['towards_us'])} | 260.6", "table, kick": f"| {pm(c['kick'])} |",
        "table, distance": f"{pm((now['distance'], now['error']), 1, '')} or {pm((late['distance'], late['error']), 1)}".replace(" km/s", " kpc"),
        "alignment": f"good to {al['WFPC2']['error_mas']:.1f} mas for Hubble's camera of the 1990s and {al['UVIS']['error_mas']:.1f} mas for the present one",
        "ageing": f"lost {-red['wfpc2_fades_per_1000_days'] * 100:.1f}% of its red and {-blue['wfpc2_fades_per_1000_days'] * 100:.1f}% of its blue light", "oxygen peak": f"around day {oxy['peak_day']:,.0f}, early in 2007", "red peak": f"around day {red['peak_day']:,.0f}, in 2009", "blue peak": f"peaked around day {blue['peak_day']:,.0f}",
        "soft X-rays, peak": f"around day {soft['peak_day']:,.0f}, in 2015", "soft X-rays, now": f"stands at {soft['left'] * 100:.0f}% of that", "peak placed late": f"{span(late_by)} days late",
        "first spot": f"{sp['growth_by_2000']['most']:.1f} times brighter in red by November 2000, and {sb['growth_by_2000']['most']:.1f} times", "east": f"half-way up by day {five(sp['half_lit_east'])}", "west": f"only by day {five(sp['half_lit_west'])}", "spots, left": f"Between {sp['left'][0] * 100:.0f}% and {sp['left'][1] * 100:.0f}% of their peak",
        **{f"growth, {a}": f"| {pm(ex[a]['7700-11500'])} | {pm(ex[a]['7700-14100'])} |" for a in ("ridge", "gauss", "centroid")}, "crest of late": f"{pm(ex['ridge']['11000-14100'])} since 2017", "X-ray ring ahead": f"runs ahead at {pm((xr['speed'], xr['e_speed']))}",
        "faint lights": f"{r['outside']['spot_over_brightest']:.0f} times fainter than a typical spot", "southwest": f"became {sw['stretch_growth']:.1f} times brighter, while the rest of the ring lost {(1 - sw['rest_change']) * 100:.0f}%", "e-folding": f"every {pm(sw['efold_days'], u=' days')}", "beside the star": f"peaks {-sw['star_offset_mas'][0]:.0f} ± {sw['e_star_offset_mas'][0]:.0f} mas west of it",
        "expected speed": f"{sw['predicted_flight']['total']:,.0f} km/s in all, and {sw['predicted_flight']['away']:,.0f} of them", "oxygen pair": f"the ratio is {pm((ar['uves']['ratio'], ar['uves']['e_ratio']), 2, '')}", "oxygen in the ring": f"hydrogen is {1 / ar['uves']['ring_oxygen_to_hydrogen']:.0f} times",
        "knots": f"{k['1']['v']:,.0f}".replace("1,869", "1,870") + f", {round(k['3']['v'], -1):,.0f} and {round(k['2']['v'], -1):,.0f} km/s", "sulphur": f"grew {lines['[S IV]']['growth']:.0f} times, one of calcium {lines['[Ca V]']['growth']:.0f} times", "shell": f"{span(ar['shell']['late'], 2)}″ in 2025",
        "filter": f"passes {k['1']['share'] * 100:.0f}% of the light of knot 1, {k['3']['share'] * 100:.0f}% of knot 3 and {k['2']['share'] * 100:.0f}% of knot 2", "explained": f"accounts for {ar['share_explained'] * 100:.0f}% of the new light", "forecast": f"will be {sw['forecast']['over_2025']:.1f} times that of August 2025",
        "free flight": f"{pm((dr['size']['exponent'], dr['size']['e_exponent']), 2, '')} in red and {pm((db['size']['exponent'], db['size']['e_exponent']), 2, '')} in blue", "half of the light": f"within {round(dr['half_of_light_within_kms'], -1):,.0f} km/s of the centre", "debris, both": f"{dr['rise']:.1f} times in red and {db['rise']:.1f} times in blue",
        "radioactive": f"at most {dr['radioactive_share'] * 100:.0f}% of today's red and {db['radioactive_share'] * 100:.0f}% of today's blue light", "recipe": f"{dr['xray_recipe_over_measured']:.1f} times too much red and {db['xray_recipe_over_measured']:.1f} times too much blue", "debris, west": f"{dr['west_east'][-1]:.2f} times brighter in the west",
        "X-rays, west": f"was {xr['west_east']['4900-6000']:.2f} times as bright as its east around 2001, and {xr['west_east']['13200-14400']:.2f} times since 2023", "across the sky": f"at {pm(c['across'])} across the sky", "argon light": f"is {np.mean([v['light'] for n, v in c['cubes'].items() if n.startswith('miri_')]) / 3.828e33 * 100:.0f}% of the Sun's whole output",
        "scatter of the places": f"scatter by {span(c['scatter'])} km/s", "spectra": f"measured {r['distance']['spectra']} of its spectra", "clock, at once": f"| {now['radius_light_days']:.0f} light-days | {pm((now['distance'], now['error']), 1, ' kpc')} |", "clock, slow": f"(best fit: {late['delay_days']:.0f} days) | {late['radius_light_days']:.0f} light-days | {pm((late['distance'], late['error']), 1, ' kpc')} |",
        "tilt": f"tilted by {now['tilt']:.0f}° instead of the {r['distance']['tilt_from_images']:.0f}°", "ruler": f"{rad['H-beta']['size']:.0f}–{rad['H-alpha']['size']:.0f} mas from its centre, in oxygen light {rad['[O III]']['size']:.0f} mas", "our ruler": f"With our {rad['adopted']['size']:.0f} mas", "their clock": f"would have given {r['distance']['panagia_with_our_radius']:.1f} kpc",
        "third way": f"We get {ar['shell']['distance']:.1f} kpc, with a scatter of {ar['shell']['spread']:.1f}", "delay, distance known": f"the gas needed {r['distance']['known']['ours']['delay'][1]:.0f} days, and less than {r['distance']['known']['ours']['delay'][3]:.0f} at 95% confidence",
        "scattered light": f"that {dr['scattered_ring_light'][1] * 100:.0f}% of the red light", "scattered, both": f"take away {span(theirs('red'))}%, we {span(ours('red'))}%", "debris, fainter": f"{span([100 * (1 - v) for v in r['against_rosu']['red']['debris']])}% fainter than theirs in red",
        "X-ray factors": f"factor of {soft['factor']:.2f} in soft and {hard['factor']:.2f} in hard", "published growth": f"| {pm(q['ring_speed'])} (Larsson et al. 2019) |", "published X-ray ring": f"| {pm(q['xray_ring_speed'])} (Ravi", "published argon": f"| {-q['argon2_speed'][0]:.1f} ± {q['argon2_speed'][1]:.1f} and {-q['argon6_speed'][0]:.1f} ± {q['argon6_speed'][1]:.1f} km/s in two lines",
        "published kick": f"| {pm(q['kick'])} (Larsson et al. 2025) |", "published echo": f"| {pm(q['distance_panagia'], 1, '')} (Panagia 1999, 2003), below {q['distance_gould_below']:.0f} (Gould", "other distances": f"| {pm(q['distance_eclipsing_binaries'], 2, ' kpc')} (double stars), {pm(q['distance_cepheids'], 1, '')} (our Cepheids",
        "published spots": f"| {q['spots']}, day {q['spots_peak_day']:,} (Tegkelidis", "published peak": f"| day {q['ring_peak_day'][0]:,}–{q['ring_peak_day'][1]:,} (Fransson", "argon, fainter": f"{100 * (1 - max(argon2 + argon6)):.0f}–{100 * (1 - min(argon2 + argon6)):.0f}% less than Larsson",
    }
    missing = {k: v for k, v in want.items() if v.replace("−", "-") not in text}
    check(f"{len(want)} numbers in README.md are those of results.json", not missing, "missing: " + "; ".join(f"{k}: '{v}'" for k, v in missing.items()) if missing else "")
    links = [m for m in re.findall(r"\]\(([^)#]+)\)", " ".join(p.read_text().split())) if not m.startswith("http")]
    dead = [m for m in links if not (C.HERE / m).exists()]
    check(f"{len(links)} links to files work", len(links) > 10 and not dead, ", ".join(dead))
    late_error = r["distance"]["fits"]
    check("the statement about the fits: the slow gas fits better, the more so with the tilt from the images", late_error["ours, free"]["lnp"] > late_error["ours, instant"]["lnp"] > late_error["ours, instant, tilt from images"]["lnp"])


def test_manifest() -> None:
    if not C.MANIFEST.exists():
        return
    m = json.loads(C.MANIFEST.read_text())
    here = {k: v for k, v in m.items() if (C.DATA / k).exists()}
    if not here:
        print("      no downloads here: skipped")
        return
    wrong = [k for k, v in here.items() if (C.DATA / k).stat().st_size != v["bytes"]]
    check("downloaded files have their size of the first day", not wrong, f"{len(here)} files" if not wrong else ", ".join(wrong[:5]))
    keys = sorted(here)
    some = [keys[i] for i in np.random.default_rng(0).choice(len(keys), min(40, len(keys)), replace=False)]
    bad = [k for k in some if hashlib.sha256((C.DATA / k).read_bytes()).hexdigest() != here[k]["sha256"]]
    check("and their content (a sample)", not bad, f"{len(some)} files" if not bad else ", ".join(bad[:5]))


def main() -> int:
    only = sys.argv[1:]
    for k, v in list(globals().items()):
        if k.startswith("test_") and callable(v) and (not only or any(o in k for o in only)):
            try:
                v()
            except Exception as e:                                       # noqa: BLE001
                check(k, False, f"{type(e).__name__}: {e}")
    print(f"\n{len(PASSED)} passed, {len(FAILED)} failed" + (": " + "; ".join(FAILED) if FAILED else ""))
    return 1 if FAILED else 0


if __name__ == "__main__":
    raise SystemExit(main())
