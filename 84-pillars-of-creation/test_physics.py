"""Self-tests: does each tool give the right answer where the answer is known?

    python test_physics.py

The first part needs no data. The second part checks the results of a finished run (skipped without one), and that
the numbers in README.md are the numbers in results.json.
"""

from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
from scipy import ndimage as ndi

import align as A
import colour as K
import combine as M
import config as C
import cosmics
import drift
import dust
import exposures as E
import gaia
import grid
import flow
import jets
import layers
import literature as L
import motions as V
import simulate
import sources
import webb

PASSED, FAILED = [], []


def check(name: str, ok: bool, detail: str = "") -> None:
    (PASSED if ok else FAILED).append(name)
    print(f"{'ok  ' if ok else 'FAIL'}  {name}{': ' + detail if detail else ''}", flush=True)


def close(name: str, got: float, want: float, tol: float) -> None:
    check(name, abs(got - want) <= tol, f"{got:.5g} (expected {want:.5g} +- {tol:.2g})")


# --- the sky -----------------------------------------------------------------------------------------------------

def test_grid() -> None:
    from astropy.wcs import WCS
    X, Y = np.random.default_rng(1).uniform(0, C.NPIX, (2, 500))
    ra, dec = grid.grid_to_sky(X, Y)
    back = np.hypot(*(np.array(grid.sky_to_grid(ra, dec)) - [X, Y]))
    check("sky -> grid -> sky returns to the start", back.max() < 1e-6, f"{back.max():.1e} px")
    x, y = WCS(grid.header()).all_world2pix(ra, dec, 0)
    check("our projection equals astropy's", np.hypot(x - X, y - Y).max() < 1e-5, f"{np.hypot(x - X, y - Y).max():.1e} px")
    n, e = np.array(grid.rotate(0.0, 1.0)), np.array(grid.rotate(1.0, 0.0))
    check("the picture is not mirrored: east is to the left of north", n[0] * e[1] - n[1] * e[0] > 0.999)
    close("up is position angle 317.7", float(np.degrees(np.arctan2(*grid.unrotate(0, 1))) % 360), 317.7, 1e-6)
    close("1 mas/yr at our distance, km/s", float(drift.kms(19.43, 19.43)), 4.740470463 * 1.706, 1e-6)


def test_gaia_motion() -> None:
    g = gaia.GaiaStars(*[np.array([v]) if k != 3 else v for k, v in enumerate(
        (1, C.RA0, C.DEC0, 2017.5, 100.0, -50.0, 0.1, 0.1, 0.02, 0.02, 0.0, 0.1, 1.0, 16.0, 16.5, 15.5, 0.0, 0.0))])
    x0, y0 = grid.tangent(*g.at(2017.5)[:2])
    x1, y1 = grid.tangent(*g.at(1995.25)[:2])
    close("a star of +100 mas/yr stood 2.225 arcsec west in 1995", float((x1 - x0)[0]), -2.225, 2e-4)
    close("a star of -50 mas/yr stood 1.1125 arcsec north in 1995", float((y1 - y0)[0]), 1.1125, 2e-4)
    close("and its error grew to", float(g.at(1995.25)[2][0]), float(np.hypot(0.1, 22.25 * 0.02)), 1e-9)
    g.parallax[:] = 100.0
    s = np.array([np.ravel(grid.tangent(*A.star_positions(g, 2017.5 + t)[:2])) for t in np.arange(0, 1, 1 / 24)])
    s = s - np.outer(np.arange(0, 1, 1 / 24), [0.1, -0.05])
    close("a parallax of 100 mas swings a star by +-100 mas along the ecliptic", 1e3 * float(np.ptp(s[:, 0]) / 2), 100, 3)


# --- light -----------------------------------------------------------------------------------------------------------

def test_dust() -> None:
    close("A(V)/A(V) = 1 at 0.55 micron", dust.ccm(1 / 1.82), 1.0, 1e-9)
    check("dust dims H-alpha more than Paschen-alpha", dust.ccm(0.6563) > 4 * dust.ccm(1.8751), f"{dust.ccm(0.6563):.3f} against {dust.ccm(1.8751):.3f}")
    for av in (0.0, 2.5):
        q = dict(ha=np.array([dust.INTRINSIC * 10 ** (-0.4 * av * dust.ccm(0.6563))]), paa=np.array([10 ** (-0.4 * av * dust.ccm(1.8751))]))
        close(f"a screen of A_V = {av} is found again", float(dust.extinction(q)[0]), av, 1e-5)


def test_eye_and_stretch() -> None:
    lam = np.arange(400, 700, 1.0)
    y = np.array([K.eye(v)[1] for v in lam])
    close("the eye is most sensitive at 555 nm", float(lam[y.argmax()]), 555, 5)
    v = np.linspace(-0.5, 1.5, 101)
    s = K.level(v, 0, 1, 0.3)
    check("the stretch keeps the order of brightness and stays within 0-1", bool((np.diff(s) >= 0).all() and s.min() == 0 and abs(s.max() - 1) < 1e-12))
    white = K.compose([(np.ones((1, 1)), c) for c in ((1, 0, 0), (0, 1, 0), (0, 0, 1))])
    check("full red, green and blue make white", bool(np.allclose(white, 1)))
    red, green = (K.eye(q) @ K.XYZ_TO_RGB.T for q in (656.3, 520.0))
    check("H-alpha light is red, 520 nm light is green", bool(red.argmax() == 0 and green.argmax() == 1))


def test_press_release() -> None:
    j = L.jet_from_press()
    close("60 billion miles at 2,000 pc, arcsec", j["arcsec"], 0.323, 0.002)
    close("60 billion miles in 19.4 years, km/s", j["kms_from_length"], 158, 1)
    close("450,000 miles per hour, km/s", j["kms_quoted"], 201.2, 0.1)


# --- exposures ----------------------------------------------------------------------------------------------------------

def _frame(img: np.ndarray, gain: float = 1.0, read: float = 5.0) -> E.Frame:
    return E.Frame("1995", "WFPC2", "F656N", "made-up", 2, img.astype(np.float32), np.zeros(img.shape, bool), None, 1995.25, 100.0, read**2, gain, 0.1)


def _scene(rng, n: int = 200) -> tuple[np.ndarray, list]:
    """Smooth nebula plus stars blurred by a telescope."""
    sky = 200 + 60 * ndi.gaussian_filter(rng.normal(size=(n, n)), 12) / 0.024
    stars = [(rng.uniform(15, n - 15), rng.uniform(15, n - 15), rng.uniform(2e3, 2e4)) for _ in range(12)]
    yy, xx = np.mgrid[0:n, 0:n]
    for x, y, f in stars:
        sky = sky + f / (2 * np.pi * 1.1**2) * np.exp(-0.5 * ((xx - x) ** 2 + (yy - y) ** 2) / 1.1**2)
    return np.clip(sky, 20, None), stars


def test_cosmic_rays() -> None:
    rng = np.random.default_rng(2)
    sky, stars = _scene(rng)
    hits = []
    pair = []
    for _ in range(2):
        img = rng.poisson(sky) + rng.normal(0, 5, sky.shape)
        h = np.zeros(sky.shape, bool)
        for _ in range(40):
            i, j = rng.integers(5, 195, 2)
            for s in range(rng.integers(1, 5)):
                h[min(199, i + s), j] = True
        img[h] += rng.uniform(300, 3000, h.sum())
        hits.append(h)
        pair.append(_frame(img))
    img, sig, bad, crs = cosmics.clean_pair(*pair)
    for h, c in zip(hits, crs):
        check("pair of exposures: cosmic rays found", (c & h).sum() / h.sum() > 0.97, f"{(c & h).sum()} of {h.sum()} pixels, {(c & ~ndi.binary_dilation(h, iterations=2)).sum()} false")
    z = (img - sky)[~bad] / sig[~bad]
    close("cleaned image scatters by its stated noise", float(1.4826 * np.median(np.abs(z))), 1.0, 0.06)
    c = cosmics.lacosmic(pair[0])
    core = [c[int(round(y)), int(round(x))] for x, y, _ in stars]
    check("one exposure alone: most cosmic rays found by their sharp edges, no star touched", (c & hits[0]).sum() / hits[0].sum() > 0.85 and not any(core), f"{(c & hits[0]).sum() / hits[0].sum() * 100:.0f} %, {sum(core)} of 12 stars hit")


def test_drizzle() -> None:
    ny = nx = 120
    yy, xx = np.mgrid[0:ny, 0:nx].astype(float)
    th = np.radians(33)
    pm = np.stack([2000 + 2.49 * (np.cos(th) * (xx - 60) - np.sin(th) * (yy - 60)), 2000 + 2.49 * (np.sin(th) * (xx - 60) + np.cos(th) * (yy - 60))], -1)
    img, wht, err = M._drizzle([(np.full((ny, nx), 3.0, np.float32), np.ones((ny, nx)), np.full((ny, nx), 0.04), pm)], 1.0, var=True)
    mid = np.s_[1950:2050, 1950:2050]
    check("drizzling keeps surface brightness", bool(np.allclose(img[mid], 3.0, atol=1e-4)), f"{np.nanmin(img[mid]):.5f}-{np.nanmax(img[mid]):.5f}")
    star = np.exp(-0.5 * ((xx - 61.3) ** 2 + (yy - 58.8) ** 2) / 1.5**2)
    out, _, _ = M._drizzle([(star.astype(np.float32), np.ones((ny, nx)), None, pm)], 1.0)
    o = np.nan_to_num(out[1800:2200, 1800:2200])
    j, i = np.mgrid[1800:2200, 1800:2200]
    want = [ndi.map_coordinates(pm[..., k], [[58.8], [61.3]], order=1)[0] for k in (0, 1)]
    off = np.hypot((o * i).sum() / o.sum() - want[0], (o * j).sum() / o.sum() - want[1])
    check("and the place of a star", off < 0.005, f"{off * 40:.3f} mas off")
    close("and its light", float(o.sum() / 2.49**2 / star.sum()), 1.0, 1e-3)


def test_stripes() -> None:
    rng = np.random.default_rng(3)
    rows = rng.normal(0, 2, (512, 4))
    img = np.repeat(rows, 128, 1) + rng.normal(0, 3, (512, 512))
    s = M.stripes(img, np.zeros(img.shape, bool))
    left = np.repeat(rows - np.median(rows, 0), 128, 1) - s
    check("read-out stripes are measured", left.std() < 0.35, f"stripes of 2.0 leave {left.std():.2f}")


# --- motions --------------------------------------------------------------------------------------------------------------

def _chip(rng, shift, noise: float, contrast: float = 1.0, n: int = 90, template_noise: float = 0.0) -> V.Chip:
    """A made-up 1995 chip (0.1-arcsec pixels) of a random nebula that moved by `shift` grid pixels until 2014."""
    size = int(n * 2.49) + 40
    neb = ndi.gaussian_filter(rng.normal(size=(size, size)), 5)
    neb = 100 * (1 + 0.25 * contrast * neb / neb.std())
    coef = ndi.spline_filter(neb, order=3)
    yy, xx = np.mgrid[0:n, 0:n] * 2.49 + 20.0
    early = ndi.map_coordinates(coef, [yy + shift[1], xx + shift[0]], order=3, prefilter=False)
    late = neb + ndi.gaussian_filter(rng.normal(size=neb.shape), 1.2) * template_noise * 4.25 if template_noise else neb
    return V.Chip(0.9 * early + 7 + rng.normal(0, noise, early.shape), np.full(early.shape, noise), np.ones(early.shape, bool), xx, yy, ndi.spline_filter(late, order=3), 1.0, 0.0, np.ones(1), 1.0, "made-up_2")


def test_motion() -> None:
    rng = np.random.default_rng(4)
    true = np.array([0.37, -0.81])
    c = _chip(rng, true, 1.0)
    r = V.solve_patch(c, np.where((np.abs(c.X - 120) < 25) & (np.abs(c.Y - 120) < 25)), plane=True)
    e = np.sqrt(np.diag(r["cov"]))
    check("the motion of one patch is found", bool((np.abs(r["m"] - true) < 4 * e + 0.005).all()), f"{r['m'].round(3)} +- {e.round(3)} for {true}")
    close("although its brightness and zero level differ", r["a"], 0.9, 0.01)


def test_pull_to_start() -> None:
    """The trap of flow.py: the average over patches that are too weak follows the start of the fit."""
    rng = np.random.default_rng(5)
    true, starts = np.array([0.4, -1.0]), ([0.0, 0.0], [0.8, -2.0])
    c = _chip(rng, true, 6.0, contrast=0.10, n=300, template_noise=3.0)
    P = V.patches_in(c, c.good, 30.0)
    single = [np.median([r["m"][1] for p in P if (r := V.solve_patch(c, p, m0=s, plane=True))]) for s in starts]
    joint = [V.joint_fit(c, P, np.array(s) * V.MAS) for s in starts]
    check("weak patches one by one: the answer follows the start", single[0] - single[1] > 0.5, f"{single[0]:+.2f} and {single[1]:+.2f}, truth {true[1]:+.2f}")
    m = np.array([q[0] for q in joint]) / V.MAS
    check("all patches together: it does not", bool(np.abs(m[0] - m[1]).max() < 0.05), f"{m[0].round(2)} and {m[1].round(2)}")
    check("and it is right", bool((np.abs(m[0] - true) < 4 * joint[0][1] / V.MAS).all()), f"{m[0].round(2)} +- {(joint[0][1] / V.MAS).round(2)} for {true}")


def test_every_shift_tried() -> None:
    """The way out in flow.py: no start at all, and an honest "no answer" where there is none."""
    rng = np.random.default_rng(9)
    true = np.array([0.7, -1.3])
    c = _chip(rng, true, 6.0, contrast=0.15, n=220, template_noise=3.0)
    r = V.joint_scan(c, V.patches_in(c, c.good, 30.0), boot=200)
    span = (r["high"] - r["low"])[1]
    check("weak patches, every common shift tried: the lowest misfit is the truth", bool((np.abs(r["best"] / V.MAS - true) < 4 * r["err"] / V.MAS + 0.05).all()), f"{(r['best'] / V.MAS).round(2)} +- {(r['err'] / V.MAS).round(2)} for {true}")
    check("and its resampled answers stay together", span < flow.CLEAR * np.ptp(r["up"]), f"95% of them within {span:.0f} of {np.ptp(r['up']):.0f} mas")
    c.data = 90 + rng.normal(0, 6.0, c.data.shape)
    r = V.joint_scan(c, V.patches_in(c, c.good, 30.0), boot=200)
    span = (r["high"] - r["low"])[1]
    check("an image without any nebula: they jump about, so it is not taken for an answer", span > flow.CLEAR * np.ptp(r["up"]), f"95% of them within {span:.0f} of {np.ptp(r['up']):.0f} mas")


def test_made_up_knots() -> None:
    """A knot that came out wrong must be counted, not hidden behind a median."""
    good = dict(truth=[240.0, 0.0], found=[230.0, 5.0], along=230.0, across=5.0, err=[15.0, 15.0])
    each = [dict(good, n=0), dict(good, n=1), dict(good, n=2, found=[-200.0, 0.0], along=-200.0, across=0.0), dict(n=3, truth=[0.0, 240.0], found=None)]
    s = simulate.knot_score(each)
    check("two of four made-up knots are right, a wrong one and a lost one are named", (s["tried"], s["right"], [k["n"] for k in s["wrong"]]) == (4, 2, [2, 3]), f"{s['right']} right, wrong: {[k['n'] for k in s['wrong']]}")


def test_retreat() -> None:
    """Drift and erosion separate: the first moves all edges the same way, the second each along its own normal."""
    rng = np.random.default_rng(6)
    n = 200
    th = rng.uniform(0, 2 * np.pi, n)
    nrm = np.stack([np.cos(th), np.sin(th)], 1)
    along = np.stack([-nrm[:, 1], nrm[:, 0]], 1)
    cov = 4.0**2 * np.einsum("ni,nj->nij", nrm, nrm) + 60.0**2 * np.einsum("ni,nj->nij", along, along)       # an edge hides motion along itself
    noise = nrm * rng.normal(0, 4, n)[:, None] + along * rng.normal(0, 60, n)[:, None]
    for r in (0.0, 10.0):
        m = np.array([18.0, -27.0]) - r * nrm + noise
        q, e, _ = drift.fit_edges(dict(m=m, cov=cov), nrm, np.ones(n, bool))
        check(f"a retreat of {r:.0f} mas under a drift of (18, -27)", bool((np.abs(q - [18, -27, r]) < 4 * e).all()), f"{q.round(1)} +- {e.round(1)}")
    lit = (nrm @ np.array(drift.SUNWARD) > 0)[:, None]
    m = np.array([18.0, -27.0]) - 10.0 * nrm * lit + noise
    q, e, _ = drift.fit_edges(dict(m=m, cov=cov), nrm * lit, np.ones(n, bool))
    check("a retreat of 10 mas of the starlit sides only", abs(q[2] - 10) < 4 * e[2], f"{q[2]:.1f} +- {e[2]:.1f}, from {int(lit.sum())} of {n} edges")


def test_webb_as_referee() -> None:
    rng = np.random.default_rng(7)
    n = 120
    y, x = np.mgrid[0:n, 0:n].astype(np.float32)
    knots = [(rng.uniform(42, 78), rng.uniform(42, 78), rng.uniform(1, 3)) for _ in range(6)]
    sky = lambda dx, dy: 1 + 0.004 * x + sum(a * np.exp(-0.5 * ((x - u - dx) ** 2 + (y - v - dy) ** 2) / 3.0**2) for u, v, a in knots)  # noqa: E731
    early, late = sky(0, 0) + rng.normal(0, 0.03, (n, n)), 2.5 * sky(1.7, -0.9) + 0.4
    c = V.Chip(early, np.full((n, n), 0.03), np.ones((n, n), bool), x, y, ndi.spline_filter(late.astype(float), order=3), 0.4, 0.0, np.ones(1), 1.0, "made-up")
    r = webb.shift(c, (35, 85, 35, 85), (0.0, 0.0))
    check("a knot that moved by (68, -36) mas is found in an image of another line", np.hypot(*(r["m"] - [68, -36])) < 2.0, f"{r['m'].round(1)} mas, misfit {r['misfit']:.2f}")


# --- the skin and the hidden sources ----------------------------------------------------------------------------------------

def test_layers() -> None:
    t = layers.ALONG
    close("a glowing layer 3.3 pixels outside the surface is found there", layers.peak(np.exp(-0.5 * ((t - 3.3) / 3.0) ** 2), -8, 20), 3.3, 0.02)
    check("a glow that only grows outward has no peak", bool(np.isnan(layers.peak(t + 100.0, -8, 20))))
    close("a glow that falls as exp(-x/14) has faded to 1/e after 14 pixels", layers.fade(0.2 + np.exp(-np.abs(t) / 14.0), 0.0), 14, 1.5)
    close("a glow that grows by 1% per pixel is 10% brighter 0.4 arcsec further out", layers.further_out({"[O III]": 1 + 0.01 * t}, 0.0)["[O III]"], 1.10, 1e-3)


def test_hidden_sources() -> None:
    star = np.exp(-0.5 * (sources._r / 1.7) ** 2)
    star /= star.sum()
    y, x = np.mgrid[0:121, 0:121].astype(float)
    nebula = 5 + 0.02 * x - 0.03 * y
    seen = nebula + 40 * np.exp(-0.5 * ((x - 60.3) ** 2 + (y - 59.6) ** 2) / 1.7**2) / (2 * np.pi * 1.7**2)
    close("a source of brightness 40 on a sloping nebula", sources.star_fit(seen, star, 60.3, 59.6, 5), 40, 0.4)
    close("no source, no brightness", sources.star_fit(nebula, star, 60.3, 59.6, 5), 0, 1e-6)
    close("and its width, arcsec", float(np.mean(sources.width(sources.stamp(seen, 60.3, 59.6))[:2])), 1.7 * 2.3548 * C.SCALE, 0.002)
    th = np.radians(110.0)
    u, v = (x - 60) * np.cos(th) + (y - 60) * np.sin(th), (y - 60) * np.cos(th) - (x - 60) * np.sin(th)
    w = sources.width(sources.stamp(nebula + 5 * np.exp(-0.5 * ((u / 2.6) ** 2 + (v / 1.8) ** 2)), 60, 60))
    check("a stretched source: its two widths", bool(np.abs(np.array(w[:2]) - np.array([1.8, 2.6]) * 2.3548 * C.SCALE).max() < 0.002), f"{w[0]} and {w[1]} arcsec")
    from astropy.coordinates import SkyCoord
    a, b = (SkyCoord(*(float(q) for q in grid.grid_to_sky(*p)), unit="deg") for p in ((2000.0, 2000.0), (2000 + 50 * np.cos(th), 2000 + 50 * np.sin(th))))
    close("and the direction of its long axis, against astropy", w[2], a.position_angle(b).deg % 180, 0.5)
    m = L.HEALY2004["nights"]["2002 Mar 14"]
    s = SkyCoord(*m, unit=("hourangle", "deg"))
    close("the maser's place in degrees, against astropy", np.hypot(*np.subtract(sources._degrees(*m), (s.ra.deg, s.dec.deg))), 0, 1e-9)
    rng = np.random.default_rng(8)
    r = sources.NEAR * np.sqrt(rng.uniform(size=(200_000, 7)))                 # seven sources thrown into the circle at random
    close("chance that one of seven lies on a given spot, against 200,000 random skies", sources.by_accident(7), float((r.min(1) < sources.HIT).mean()), 6e-4)


def test_filter_width() -> None:
    if not (C.FILTERS / "UVIS.F673N.dat").exists():
        return
    w = [np.trapezoid(d[:, 1], d[:, 0]) / d[:, 1].max() for d in (np.loadtxt(C.FILTERS / f"{n}.dat") for n in ("WFPC2-PC.F673N", "UVIS.F673N"))]
    close("the [S II] filter of 2014 is wider by", w[1] / w[0], jets.LINE, 0.12)


# --- a finished run ----------------------------------------------------------------------------------------------------------

def test_results() -> None:
    if not C.RESULTS.exists():
        print("no results.json yet: run.py first")
        return
    r = json.loads(C.RESULTS.read_text())
    check("229 exposures in the list", sum(r["exposures"].values()) == 229)
    for n, v in r["against_official"].items():
        check(f"stars on our mosaic sit on Gaia: {n}", np.hypot(*v["ours"]["offset"]) < 4, f"{np.hypot(*v['ours']['offset']):.1f} mas (official: {np.hypot(*v['theirs']['offset']):.0f})")
    m, p = r["cluster"], L.M16_KINEMATICS_2025
    check("the cluster drifts as published", np.hypot(m["pmra"] - p["pmra"], m["pmdec"] - p["pmdec"]) < 0.07, f"{m['pmra']:.3f}, {m['pmdec']:.3f} against {p['pmra']}, {p['pmdec']} mas/yr")
    s = r["simulation"]
    close("made-up night: retreat found (built in: 10 mas)", s["kernels"]["library"]["r"], 10, 3 * s["kernels"]["library"]["r_err"])
    check("made-up night: no retreat found where there is none", abs(s["kernels"]["library, no retreat"]["r"]) < 3 * s["kernels"]["library, no retreat"]["r_err"])
    a, b = r["edges"]["[S II] 1995-2014"]["library"], r["edges"]["H-alpha 1995-2021"]["library"]
    check("two independent pairs agree on the retreat", abs(a["r_kms"] - b["r_kms"]) < 3 * np.hypot(a["r_err_kms"], b["r_err_kms"]), f"{a['r_kms']:+.2f} and {b['r_kms']:+.2f} km/s")
    v = r["simulation"]["knots"]
    check("made-up knots: at least nine of ten come out right", v["right"] >= 0.9 * v["tried"], f"{v['right']} of {v['tried']}")
    for n, v in r["ring"]["lines"].items():
        q = v["any_start"]
        check(f"the ring's motion needs no start: {n}", q["high"][1] < 0 and np.hypot(*np.subtract(q["best"], v["drift"])) < 15, f"up {q['best'][1]:+.0f} mas, 95% between {q['low'][1]:+.0f} and {q['high'][1]:+.0f}")
    for n, v in r["hidden_sources"]["sources"].items():
        check(f"hidden source ({n}): wider than a star of its brightness, in both filters", all(q["wide"] > q["stars_wide_95"] for q in v["width"].values()), ", ".join(f"{f} {q['wide']} against {q['stars_wide_95']}" for f, q in v["width"].items()))
    v = r["hidden_sources"]["middle pillar"]
    check("the source in the middle pillar sits at the water maser of 2000-2002", v["maser_mean_arcsec"] < 0.2 and v["maser_sharpest_arcsec"] < 0.2, f"{v['maser_mean_arcsec']} arcsec from its mean place, {v['maser_sharpest_arcsec']} in the sharpest night")
    q = r["search"]
    check("blind search: far more hits than wrong pairs", q["hits"] > 10 * max(q["control_hits"]), f"{q['hits']} against {q['control_hits']}")
    d = r["dust"]["av_percentiles"]
    check("dust as found from spectra (McLeod et al. 2015)", L.MCLEOD2015["av"][0] < d["50"] < L.MCLEOD2015["av"][1], f"A_V {d['50']}")


def test_readme() -> None:
    """Numbers quoted in README.md, written the way it writes them, computed from results.json."""
    p = C.HERE / "README.md"
    if not (p.exists() and C.RESULTS.exists()):
        return
    text, r = " ".join(p.read_text().split()).replace("−", "-"), json.loads(C.RESULTS.read_text())
    k, e, t, w = r["knots"], r["edges"], r["retreat_limit"], r["webb"]
    skin, src, geo = r["layers"], r["hidden_sources"], r["hidden_sources"]["jet"]
    f1, f2, gaia95 = src["sources"]["jet"]["flux"], src["sources"]["middle pillar"]["flux"], r["gaia_error_in_1995_mas"]
    pm = lambda v, d=1: f"{v['r_kms']:.{d}f} ± {v['r_err_kms']:.{d}f}"  # noqa: E731
    kms = lambda v: f"{v['kms']:.0f} ± {v['kms_err']:.0f}"  # noqa: E731
    off = {n: {q: float(np.hypot(*v[q]["offset"])) for q in ("ours", "theirs")} for n, v in r["against_official"].items()}
    p3, sim, d, tips = r["photometry"]["summary"], r["simulation"], r["dust"]["av_percentiles"], r["dust"]["tips"]
    old, now = (v for v in (r["against_official"]["Heritage 2014 F657N"][n] for n in ("old_pointing_east_north_arcsec", "east_north_arcsec")))
    made, mid, press = sim["knots"], src["middle pillar"], L.jet_from_press()
    wide = {n: v["width"] for n, v in src["sources"].items()}
    turned = lambda n, axis: sorted(round(abs((q["pa"] - axis + 90) % 180 - 90)) for q in wide[n].values())  # noqa: E731
    off_jet, off_flow = turned("jet", geo["axis_pa"]), turned("middle pillar", L.MCLEOD2015_FLOWS["axis_pa"])
    want = {
        "jet": f"{kms(k['jet, tip'])} km/s", "far knot": f"{kms(k['jet, far knot'])} km/s", "jet's base": f"({kms(k['jet, base'])} km/s)",
        "path of the tip": f"by {k['jet, tip']['mas'] / 1e3:.2f}″", "retreat": f"{pm(e['[S II] 1995-2014']['library'])} km/s", "limit": f"{t['kms']:.1f} km/s", "a pillar lasts": f"{t['pillar_lasts_at_least_yr']:,.0f} years",
        "edges": f"{e['[S II] 1995-2014']['library']['edges']} edges", "nitrogen trap": f"{pm(e['H-alpha 1995-2014']['library'])} km/s", "pure hydrogen": f"{pm(e['H-alpha 1995-2021']['library'])} km/s",
        "starlit sides": f"{pm(e['[S II] 1995-2014']['library']['starlit'])} km/s", "flow above the heads": f"{r['flow']['up_kms']:.0f} ± {r['flow']['up_err_kms']:.0f} km/s",
        "ring": f"{r['ring']['speed_kms']:.0f} ± {r['ring']['speed_err_kms']:.0f} km/s", "ring's path": f"moved by {r['ring']['speed']:.0f} mas", "ring elsewhere": f"at most {r['ring']['fastest_elsewhere']:.0f} mas",
        "Webb, tip": f"{kms(w['knots']['jet, tip'])} km/s", "Webb, prediction": f"{w['off_mas']:.0f} mas per axis", "Webb, if at rest": f"it would be {w['off_if_still_mas']:.0f} mas", "Webb, places": f"{w['quiet']['places']} quiet places",
        "blind search": f"{r['search']['patches']:,}", "patches that move": f"in hydrogen. {r['search']['hits']} do.", "wrong pairs": f"0–{max(r['search']['control_hits'])} do", "features": f"form {len(r['search']['features'])} features", "dust": f"{d['50']:.1f} mag", "dust, spread": f"{d['5']:.1f}–{d['95']:.1f}", "Heritage mosaic": f"{off['Heritage 2014 F657N']['theirs'] / 1e3:.2f}″",
        "our mosaics, best and worst": f"our stars sit {min(v['ours'] for v in off.values()):.1f}–{max(v['ours'] for v in off.values()):.0f} thousandths", "official, best and worst": f"off by {off['MAST 1995 F656N']['theirs']:.0f}–{off['MAST 2022 F770W']['theirs']:.0f}",
        "Gaia DR4 in 1995": f"within {gaia95['dr4']:.1f} mas", "Gaia DR3 in 1995": f"managed {gaia95['dr3']:.1f} mas", "photometry [S II]": f"{p3['2014 F673N']['ratio'] * 100:.0f} ± {p3['2014 F673N']['err'] * 100:.0f}%",
        "photometry H-alpha": f"{p3['2014 F657N']['ratio'] * 100:.0f} ± {p3['2014 F657N']['err'] * 100:.0f}%", "photometry [O III]": f"{p3['2014 F502N']['ratio'] * 100:.0f} ± {p3['2014 F502N']['err'] * 100:.0f}%",
        "ES-2": f"{r['gas_or_starlight']['the glow beside ES-2']['ratio']} ± {r['gas_or_starlight']['the glow beside ES-2']['err']}", "clean edges": f"{skin['edges']['edges']} clean edges",
        "hydrogen outside sulfur": f"{skin['edges']['hydrogen_outside']} of them hydrogen peaks", "oxygen grows outward": f"oxygen is brighter at {skin['edges']['further_out']['[O III]']['brighter']}",
        "red sources": f"find {src['red']} in the whole field", "chance": f"is {geo['chance'] * 100:.1f}%", "distance from E23": f"{geo['from_e23_arcsec']:.1f}″ from Webb's source", "off the axis": f"lies {geo['axis_offset_arcsec']:.1f}″ from the line",
        "years, tip and far knot": f"{geo['knots']['jet, tip']['years']:.0f} years ago, the far knot {geo['knots']['jet, far knot']['years']:.0f} years ago", "4.7 against 4.4 µm": f"only {src['sources']['jet']['narrow_over_wide']:.1f} times",
        "hydrogen knots": f"measured {src['hydrogen']['knots']} such knots", "their ratio": f"{src['hydrogen']['lowest']:.1f}–{src['hydrogen']['highest']:.0f} times brighter", "ratio of stars": f"stars reach {src['hydrogen']['stars']:.1f} times",
        "single exposures": f"all {('zero one two three four five six seven eight nine ten').split()[sum(v['exposures'] for v in src['sources']['jet']['single_exposures'].values())]} single exposures",
        "simulated retreat": f"found {sim['kernels']['library']['r']:.1f} ± {sim['kernels']['library']['r_err']:.1f}", "simulated rest": f"found {sim['kernels']['library, no retreat']['r']:.1f} ± {sim['kernels']['library, no retreat']['r_err']:.1f}",
        "cluster": f"({r['cluster']['pmra']:.3f}, {r['cluster']['pmdec']:.3f}) mas per year",
        "old pointing": f"off by {-old[0]:.2f}″ to the west and {old[1]:.2f}″ to the north, the mosaic by {-now[0]:.2f}″ and {now[1]:.2f}″",
        "NASA's length on the sky": f"it is {press['arcsec']:.2f}″ on the sky, against our {k['jet, tip']['mas'] / 1e3:.2f} ± {np.mean(k['jet, tip']['err']) / 1e3:.2f}″",
        "made-up knots": f"Of {made['tried']} made-up knots, {made['right']} came out right, on average {(1 - made['speed']) * 100:.0f}% too slow and with a scatter of {made['speed_scatter'] * 100:.0f}%",
        "every shift tried": f"In hydrogen it stays in place: {r['flow']['up']:.0f} ± {r['flow']['up_err']:.0f} mas", "half the nitrogen": f"With half of it removed, the retreat is {pm(e['H-alpha 1995-2014, half the [N II] removed']['library'], 2)} km/s",
        "all the nitrogen": f"is {pm(e['H-alpha 1995-2014, all the [N II] removed']['library'])}, a growth", "other blur": f"and {pm(e['[S II] 1995-2014']['stars'])} km/s in sulfur", "oxygen's edges": f"{pm(e['[O III] 2014-2021']['plain'], 0)} km/s",
        "dust at the tips": f"We find {tips['left pillar']:.1f} mag at the left, {tips['middle pillar']:.1f} at the middle and {tips['right pillar']:.1f} at the right tip",
        "stars added": f"come out {wide['jet']['F444W']['stars_wide']:.2f}″ wide, the source {wide['jet']['F444W']['wide']:.2f}″", "along the jet": f"{off_jet[0]}–{off_jet[1]}° away from the jet's axis",
        "its length": f"{wide['jet']['F444W']['size_au'][1]:.0f} times as long as the distance from the Earth", "along the outflow": f"{off_flow[0]}–{off_flow[1]}° away from the axis that", "maser": f"source lies {mid['maser_mean_arcsec']:.1f}″ from the maser",
        "chance, maser": f"of it by accident is {mid['chance'] * 100:.1f}%", "ring's direction": f"{mid['ring_direction_off_deg']:.0f} ± {mid['ring_direction_err_deg']:.0f}° to the side",
        "ES-2 and HH 1176": f"({mid['star_es2_from_lobe_line_arcsec']}″) than our source does ({mid['from_lobe_line_arcsec']}″)",
        "the other end of HH 1176": f"lies {mid['far_knot_from_receding_lobe_arcsec']}″ from the receding gas",
        "the nebula's slide": f"slides {-round(e['[S II] 1995-2014']['library']['V'][1], -1):.0f} mas down the picture",
    }
    if (p := C.WORK / "align" / "f187n_stars.npz").exists():
        want["stars of our Webb mosaic"] = f"{len(np.load(p)['X']):,} stars"
    for n in ("jet, counter-shock", "north knot", "bar"):
        want[f"table: {n}"] = f"| {kms(k[n])} | {kms(w['knots'][n])} |"
    check("README: the jet's source is at least 30 times brighter at 4.4 than at 2.0 micron", f1["F444W"]["flux"] > 30 * max(3 * f1["F200W"]["err"], f1["F200W"]["flux"] + 2 * f1["F200W"]["err"]))
    check("README: most of the nebula's brightness is light between the lines", r["colour"]["share_of_brightness"]["star"] > 0.5, f"{r['colour']['share_of_brightness']['star'] * 100:.0f}%")
    check("README: the brightness agrees to 1% with three of the five official mosaics", sum(abs(v["brightness"]["slope"] - 1) < 0.01 and abs(v["brightness"]["offset_percent"]) < 5 for v in r["against_official"].values()) == 3)
    close("README: the other source is almost 20 times brighter at 15 than at 4.4 micron", f2["F1500W"]["flux"] / f2["F444W"]["flux"], 19, 2)
    along = k["ES-2, far knot"]["pa"] - (L.MCLEOD2015_FLOWS["axis_pa"] + 180)
    check("README: the far knot beside ES-2 flies along the axis of HH 1176", abs(along) < np.degrees(np.mean(k["ES-2, far knot"]["err"]) / k["ES-2, far knot"]["mas"]), f"{along:+.0f} degrees off")
    for n, s in want.items():
        check(f"README: {n}", bool(s) and s in text, s)


def test_manifest() -> None:
    if not C.MANIFEST.exists():
        return
    import remote as R
    m = json.loads(C.MANIFEST.read_text())
    bad = [k for k, v in m.items() if not (C.DATA / k).exists() or (C.DATA / k).stat().st_size != v["bytes"]]
    check("every downloaded file is there and complete", not bad, f"{len(m)} files, {sum(v['bytes'] for v in m.values()) / 1e9:.1f} GB{'; bad: ' + ', '.join(bad[:3]) if bad else ''}")
    some = sorted(m)[:: max(1, len(m) // 12)]
    check("checksums of a sample agree", all(R.sha256(C.DATA / k) == m[k]["sha256"] for k in some), f"{len(some)} files")


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
    print(f"\n{len(PASSED)} passed, {len(FAILED)} failed" + (": " + "; ".join(FAILED) if FAILED else ""))
    raise SystemExit(bool(FAILED))
