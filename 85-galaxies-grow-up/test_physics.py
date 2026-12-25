"""Self-checks of Q18's physics and machinery against answers known independently.

    python test_physics.py      # 1-2 minutes; offline once data/ is filled

No test framework (the shared venv has no pytest): each check prints ok/FAIL with the value,
what it is compared with and how far off it is; the exit code is 1 if anything failed. The
references are things this project does not compute itself: closed formulas, a slow brute-force
renderer, artificial stars and galaxies whose properties we chose, van der Wel et al.'s own
published table, and the geometry of discs and cigars. Some checks pin down mistakes made (and
fixed) while building the project, so they cannot come back. The last one compares the README's
numbers with results.json.
"""

from __future__ import annotations

import json
import math
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402  (one BLAS thread per process, before numpy)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

RESULTS: list[tuple[str, bool, str]] = []


def check(label: str, got: float, expected: float, tol: float, unit: str = "", *, absolute: bool = False) -> bool:
    """``got`` within ``tol`` of ``expected`` (fractional unless ``absolute``)."""
    got = float(got)
    err = abs(got - expected) if absolute or expected == 0 else abs(got - expected) / abs(expected)
    ok = bool(err <= tol)
    how = f"|diff| {err:.2g}" if absolute or expected == 0 else f"{err * 100:.3g}% off"
    RESULTS.append((label, ok, how))
    print(f"  [{'ok  ' if ok else 'FAIL'}] {label:<66} {got:>11.5g} vs {expected:>10.5g} {unit:<5} ({how})", flush=True)
    return ok


def check_true(label: str, condition: bool, detail: str = "") -> bool:
    ok = bool(condition)
    RESULTS.append((label, ok, detail))
    print(f"  [{'ok  ' if ok else 'FAIL'}] {label}" + (f"  ({detail})" if detail else ""), flush=True)
    return ok


def toy_psf(kmax: float, over: int = 2, half: int = 60, spikes: float = 0.0):
    """A telescope with a round mirror: Airy pattern times the pixel, cut off at ``kmax``
    (cycles per pixel); ``spikes`` adds a six-fold pattern like JWST's."""
    import sersic as S
    n = 512 if half < 100 else 1024
    k = np.fft.fftfreq(n, d=1 / over)
    kx, ky = np.meshgrid(k, k)
    r = np.hypot(kx, ky) / kmax
    c = np.clip(r, 0, 1)
    otf = np.where(r < 1, 2 / np.pi * (np.arccos(c) - c * np.sqrt(1 - c * c)), 0) * np.sinc(kx) * np.sinc(ky)
    otf = otf * (1 + spikes * np.cos(6 * np.arctan2(ky, kx)) * c * (1 - c) * 4)
    im = np.fft.fftshift(np.fft.ifft2(otf).real)
    m = n // 2
    im = im[m - half:m + half + 1, m - half:m + half + 1]
    return S.PSF(im / im.sum(), over, kmax)


# --- 1. The Sersic model and its renderer ----------------------------------------------------------------

def test_sersic():
    print("Sersic profiles in Fourier space")
    import sersic as S
    from scipy.integrate import quad
    kappa = np.array([0.1, 0.5, 1.0, 3.0, 10.0, 30.0])
    gauss, disc = S._hankel_row(0.5, kappa), S._hankel_row(1.0, kappa)
    check("n = 0.5 is a Gaussian: largest error of its transform", np.abs(gauss - np.exp(-kappa ** 2 / (4 * S.b_n(0.5)))).max(), 0, 1e-6)
    check("n = 1 has the transform (1 + k^2)^-3/2: largest error", np.abs(disc - (1 + (kappa / S.b_n(1.0)) ** 2) ** -1.5).max(), 0, 2e-5)
    for n in (1.0, 4.0):
        light = lambda r, n=n: r * math.exp(-float(S.b_n(n)) * r ** (1 / n))               # noqa: E731
        check(f"n = {n:g}: share of the light inside R_e", quad(light, 0, 1)[0] / quad(light, 0, np.inf, limit=200)[0], 0.5, 1e-6)
    worst = 0.0
    for kmax in (0.63, 0.284):                                # like F200W and F444W in 40-mas pixels
        psf = toy_psf(kmax)
        for re, n, q in ((8, 1, 0.6), (3, 4, 0.8), (12, 2.5, 0.3), (5, 8, 0.5)):
            src = np.array([63.3, 60.8, math.log(1000.0), math.log(re), math.log(n), q, 0.7])
            fast, slow = S.render(src, (128, 128), psf, m=S.fft_even(384)), S.render_real_space(src, (128, 128), psf)
            worst = max(worst, np.abs(fast - slow).max() / slow.max())
    check("eight galaxies against a brute-force renderer: worst error / peak", worst, 0, 1.5e-3)
    psf = toy_psf(0.63)
    src = np.array([31.3, 30.8, math.log(1000.0), math.log(5), math.log(2.2), 0.6, 0.7])
    _, jac = S.render(src, (64, 64), psf, grad=True, m=128)
    worst = 0.0
    for p in range(7):
        a, b = src.copy(), src.copy()
        a[p] += 1e-4
        b[p] -= 1e-4
        num = (S.render(a, (64, 64), psf, m=128) - S.render(b, (64, 64), psf, m=128)) / 2e-4
        worst = max(worst, np.abs(num - jac[p]).max() / np.abs(num).max())
    check("analytic derivatives against finite differences: worst", worst, 0, 1e-5)
    rng = np.random.default_rng(1)
    pulls = []
    for re, n, q, mag in ((8, 1, 0.6, 23), (3, 4, 0.8, 23), (12, 2.5, 0.3, 22), (1.2, 4, 0.9, 24)):
        truth = np.array([100.3, 99.8, 0.4 * (28.9 - mag) * math.log(10), math.log(re), math.log(n), q, 0.7])
        data = S.render(truth, (200, 200), psf) + rng.normal(0, 0.03, (200, 200))
        start = np.array([100, 100, truth[2] - 0.2, math.log(6.0), math.log(1.5), 0.7, 0.2])
        f = S.fit(data, np.full(data.shape, 0.03), np.zeros(data.shape, bool), start, psf)
        pulls += list((f.params[0, 2:6] - truth[2:6]) / np.sqrt(np.diag(f.cov))[2:6])
    check_true("four noisy galaxies: flux, R_e, n, q come back within 3 sigma", max(np.abs(pulls)) < 3, f"largest pull {max(np.abs(pulls)):.1f}")


# --- 2. The point-spread functions -------------------------------------------------------------------------

def test_psf():
    print("\nPoint-spread functions")
    import psf as P
    import sersic as S
    kmax = P.cutoff("F200W", 0.04)
    truth = toy_psf(kmax / 1.12, half=158, spikes=0.15)
    rng = np.random.default_rng(5)
    n, stars = 161, 60
    pos = 80 + rng.uniform(-0.5, 0.5, (stars, 2))
    flux = 10 ** (-0.4 * (rng.uniform(19.5, 23, stars) - 28.9))
    st = np.array([flux[i] * P._star_model(truth, *pos[i], n) for i in range(stars)]) + rng.normal(0, 0.03, (stars, n, n))
    got, info, _ = P.build("F200W", st, np.full(stars, 0.03), np.full((stars, 2), 80.0), verbose=False)
    check("PSF solved from 60 artificial stars: FWHM", P.fwhm(got, 0.04), P.fwhm(truth, 0.04), 0.02, "\"")
    check("  light inside 0.1 arcsec", P.encircled(got, 0.04, 0.1)[0], P.encircled(truth, 0.04, 0.1)[0], 0.02)
    off = np.c_[info["x"], info["y"]] - pos
    check("  star positions, scatter in pixels", off[np.array(info["used"])].std(), 0, 0.03, "px", absolute=True)
    # F115W is the filter that the pixels undersample most: its blur comes out about 2% too
    # narrow (0.984, 0.984, 0.980 of the truth for seeds 1, 2, 3). A known flaw, kept in sight here
    truth, rng = toy_psf(P.cutoff("F115W", 0.04) / 1.12, half=158, spikes=0.15), np.random.default_rng(1)
    pos = 80 + rng.uniform(-0.5, 0.5, (70, 2))
    flux = 10 ** (-0.4 * (rng.uniform(20.5, 23.4, 70) - 28.9))
    st = np.array([f * P._star_model(truth, *xy, n) for f, xy in zip(flux, pos)]) + rng.normal(0, 0.03, (70, n, n))
    got = P.build("F115W", st, np.full(70, 0.03), np.full((70, 2), 80.0), verbose=False)[0]
    check("  F115W, coarsest sampling: solved over true width", P.fwhm(got, 0.04) / P.fwhm(truth, 0.04), 1, 0.04)
    width = {b: P.fwhm(P.load(b), 0.04) for b in ("F115W", "F150W", "F200W", "F277W", "F356W", "F444W")}
    check_true("the six JWST PSFs widen with wavelength", all(np.diff(list(width.values())) > 0),
               ", ".join(f"{b} {v:.3f}" for b, v in width.items()))
    lim = 1.02 * 4.404e-6 / 6.5 * 206265
    check("F444W: width over the diffraction limit of a 6.5-m mirror", width["F444W"] / lim, 1.13, 0.06)
    check_true("every PSF sums to one", all(abs(P.load(b).image.sum() - 1) < 1e-9 for b in width))
    _ = S


# --- 3. Distances and masses ----------------------------------------------------------------------------------

def test_cosmology():
    print("\nDistances, masses, classes")
    import catalogs as K
    import faraway as W
    import sizemass as Z
    from scipy.integrate import quad
    for z in (1.0, 3.0):
        dc = 299792.458 / 70 * quad(lambda x: (0.3 * (1 + x) ** 3 + 0.7) ** -0.5, 0, z)[0]
        check(f"kiloparsecs per arcsecond at z = {z:g}", float(Z.kpc_per_arcsec(z)), dc / (1 + z) * 1000 / 206264.806, 1e-3, "kpc")
    ratio = W.flux_ratio(1.0, 3.0) / W.zoom(1.0, 3.0) ** 2
    check("surface brightness per unit frequency fades as (1 + z)^3", ratio, (2.0 / 4.0) ** 3, 2e-3)
    q = Z.quiescent_uvj(np.array([1.8, 1.2, 1.6]), np.array([1.0, 0.6, 1.6]))
    check_true("UVJ colours: red-and-dead yes, blue no, dusty no", list(q) == [True, False, False])
    ra, dec = np.array([214.8, 214.9, 215.0]), np.array([52.8, 52.9, 53.0])
    i, d = K.match(ra, dec, ra[::-1] + 0.1 / 3600 / np.cos(np.radians(52.9)), dec[::-1], 0.5)
    check_true("position matching pairs the right entries", list(i) == [2, 1, 0], f"separations {d.round(3)}")
    m = np.arange(9, 12, 0.01)
    phi = Z.smf(m, 1.0, "all")
    check_true("the mass function falls towards high mass", bool(np.all(np.diff(phi[m > 10.8]) < 0)))


def test_progenitors():
    print("\nThe Milky Way's ancestors")
    import progenitors as G
    z = np.array([0.5, 1.0, 1.5, 2.0])
    d = G.mass_at(z) - G.van_dokkum(z)
    check("constant number density against van Dokkum et al. (2013): worst", np.abs(d).max(), 0, 0.10, "dex", absolute=True)
    check_true("allowing for mergers makes the ancestors lighter", bool((G.mass_at(z, G.DRIFT) < G.mass_at(z)).all()))


# --- 4. The size-mass relation --------------------------------------------------------------------------------

def test_size_mass():
    print("\nSize-mass relation")
    import sizemass as Z
    truth = {"logA_Q": 0.15, "alpha_Q": 0.75, "sigma_Q": 0.14, "logA_SF": 0.65, "alpha_SF": 0.22, "sigma_SF": 0.18}

    def universe(mass_err, wrong, seed=4, n=3000):
        rng = np.random.default_rng(seed)
        m = 9.3 + rng.exponential(0.45, n)
        m = m[m < 11.5]
        q = rng.random(m.size) < np.clip(0.1 + 0.35 * (m - 9.5), 0, 0.75)
        err = np.full(m.size, 0.03)
        lr = np.where(q, truth["logA_Q"] + truth["alpha_Q"] * (m - Z.LOGM0), truth["logA_SF"] + truth["alpha_SF"] * (m - Z.LOGM0))
        lr = lr + rng.normal(0, 1, m.size) * np.hypot(np.where(q, truth["sigma_Q"], truth["sigma_SF"]), err)
        return Z.fit_relation(m + rng.normal(0, mass_err, m.size), lr, err, q ^ (rng.random(m.size) < wrong), np.full(m.size, 1.25))

    r = universe(0.0, 0.0)
    for k, tol in (("logA_SF", 0.04), ("alpha_SF", 0.06), ("sigma_SF", 0.025), ("logA_Q", 0.05), ("alpha_Q", 0.2)):
        check(f"artificial universe: {k}", r[k], truth[k], tol, absolute=True)
    # Wrong masses and wrong classes make sizes come out 0.03 (SF) and 0.05 dex (Q) too small. The
    # recipe of van der Wel et al. (2014) has the same offset, at every redshift alike.
    r = universe(0.15, 0.08)
    check("  with 0.15-dex mass errors and 8% in the wrong class: logA_SF", r["logA_SF"], truth["logA_SF"], 0.08, absolute=True)
    p = Z.power_law([0.5, 1, 2, 4], 0.9 - 1.1 * np.log10(1 + np.array([0.5, 1, 2, 4])), np.full(4, 0.02))
    check("power law through exact points", p["beta"], -1.1, 1e-9)
    t = Z.vdw_relation()
    d = [t.logA_SF[i] - Z.VDW14[z][1][0] for i, z in enumerate(Z.VDW14)]
    check("van der Wel et al. (2014) refitted from their data: worst size, SF", np.abs(d).max(), 0, 0.05, "dex", absolute=True)
    e = [t.logA_Q[i] - Z.VDW14[z][0][0] for i, z in enumerate(Z.VDW14)]
    check("  the same for quiescent galaxies, mean difference", np.mean(e), 0, 0.05, "dex", absolute=True)
    own = Z.power_law(list(Z.VDW14), [v[1][0] for v in Z.VDW14.values()], np.full(6, 0.01))
    check("  their six sizes give back their published exponent", own["beta"], -0.75, 0.05, absolute=True)


def test_restframe():
    print("\nOne wavelength for all")
    import restframe as F
    rng = np.random.default_rng(6)
    n = 400
    s = pd.DataFrame({"id": np.arange(n), "z": rng.uniform(1.4, 7.5, n), "logm": rng.uniform(9, 11, n), "quiescent": False})
    slope = -0.3
    lam = np.log10(F.LAM[None, :] / (1 + s.z.to_numpy()[:, None]))
    size = rng.normal(-0.5, 0.2, n)
    c = {"lre": size[:, None] + slope * (lam - np.log10(0.5)), "err": np.full(lam.shape, 0.01),
         "good": np.ones(lam.shape, bool), "n": np.ones(lam.shape), "q": np.ones(lam.shape), "mag": np.full(lam.shape, 24.0)}
    r = F.rest_sizes(s, c=c)
    check("sizes at 0.5 micron from six filters: worst error", np.abs(r.lre - size).max(), 0, 1e-9, "dex", absolute=True)
    check("  colour gradient found from the same table", float(np.nanmedian(F.gradients(s, c).slope)), slope, 1e-6)
    for i in range(n):                                          # keep a single good filter
        j = int(np.abs(lam[i] - np.log10(0.5)).argmin())
        c["good"][i, [k for k in range(6) if k != j]] = False
    r1 = F.rest_sizes(s, c=c)
    check_true("with one good filter the size is flagged and gets a larger error",
               bool((r1.how == 1).all() and (r1.err >= 0.01).all()))


# --- 5. Moving galaxies ------------------------------------------------------------------------------------------

def test_move():
    print("\nMoving galaxies farther away")
    import faraway as W
    import psf as P
    import sersic as S
    for b1, b2, s, f in (("F115W", "F277W", 1.27, 0.3), ("F150W", "F444W", 1.3, 0.2), ("F115W", "F200W", 0.6, 0.5)):
        p1, p2 = P.load(b1), P.load(b2)
        src = np.array([150.0, 150.0, math.log(1000.0), math.log(8), 0.0, 0.5, 0.6])
        a = S.render(src, (301, 301), p1, m=S.fft_even(620))
        out = W.move(a, p1, p2, s, f, half=150)
        src[2], src[3] = math.log(1000.0 * f), math.log(8 * s)
        want = S.render(src, (301, 301), p2, m=S.fft_even(620))
        check(f"{b1} -> {b2}, size x {s}: worst error / peak", np.abs(out - want).max() / want.max(), 0, 0.012)


# --- 6. Shapes ------------------------------------------------------------------------------------------------------

def test_shapes():
    print("\nShapes")
    import shape3d as D
    import shapes as H
    i = np.arange(200000) + 0.5
    ct, ph = i / i.size, np.pi * (1 + 5 ** 0.5) * i
    q = D.project(1.0, 0.2, ct, ph)
    check("a round disc of thickness 0.2: q^2 = cos^2 i + 0.04 sin^2 i", np.abs(q - np.sqrt(ct ** 2 + 0.04 * (1 - ct ** 2))).max(), 0, 1e-9)
    check("  share of random views rounder than 0.8", (q > 0.8).mean(), 1 - math.sqrt((0.64 - 0.04) / 0.96), 2e-3)
    c = D.project(0.25, 0.25, ct, ph)
    # a prolate body seen at angle t from its long axis: q = b / sqrt(b^2 cos^2 t + sin^2 t)
    s2 = (1 / 0.64 - 1) * 0.0625 / (1 - 0.0625)
    check("a cigar of thickness 0.25: share rounder than 0.8", (c > 0.8).mean(), 1 - math.sqrt(1 - s2), 0.03)
    rng = np.random.default_rng(1)
    for name, truth, k in (("discs", (0.75, 0.08, 0.1, 0.1), "f_disc"), ("cigars", (0.75, 0.08, 0.9, 0.2), "f_elongated")):
        p = D.model(truth)
        got = D.fit(rng.choice(D.Q_MID, 3000, p=p / p.sum()), steps=900)
        check(f"3,000 random views of {name}: share recognised as such", got[k], D.classes(truth)[0 if name == "cigars" else 1], 0.12, absolute=True)
    t = D.published()
    f = np.array([D.classes((v.mu_E, v.sigma_E, v.mu_T, v.sigma_T)) for v in t.itertuples()])
    off = np.abs(f - t[["f_prolate", "f_oblate", "f_spheroidal"]].to_numpy())
    check("class borders read off a figure: Pandya et al.'s 54 shares come back", off.mean(), 0, 0.025, absolute=True)
    check("  worst of the 54", off.max(), 0, 0.08, absolute=True)
    g = D.control().set_index("population")
    check("faint artificial discs, measured and fitted: share called discs", g.f_disc["round discs"], 1, 0.12)
    check("  faint artificial cigars: share called elongated", g.f_elongated["cigars"], 1, 0.12)
    yy, xx = np.mgrid[:161, :161]
    r = np.hypot(xx - 80, yy - 80)
    disc = 50 * np.exp(-r / 6.0)
    p = {"img": disc + rng.normal(0, 0.01, disc.shape), "bad": np.zeros(disc.shape, bool), "mask": np.zeros(disc.shape, bool),
         "labels": (r < 40).astype(int), "sigma": 0.01}
    m = H.statmorph_of(p, disc, 1e4)
    check("statmorph: concentration of an exponential disc", m["concentration"], 2.7, 0.1, absolute=True)
    check("  asymmetry of a perfectly round galaxy", m["asymmetry"], 0, 0.02, absolute=True)
    two = disc + 50 * np.exp(-np.hypot(xx - 95, yy - 80) / 3.0)
    p["img"] = two + rng.normal(0, 0.01, disc.shape)
    check_true("  a second bright spot makes it lopsided", H.statmorph_of(p, two, 1e4)["asymmetry"] > 0.15)


# --- 7. Bars -----------------------------------------------------------------------------------------------------------

def test_bars():
    print("\nBars")
    import bar_tests as T
    import bars as B
    import measure as Me
    import mosaics as M
    import psf as P
    # a circle in the plane of a tilted disc looks like the disc's outline
    a, e, _ = B.deproject([10.0], [0.4], [30.0], 0.4, 30.0)
    check("the outline of a tilted disc turns into a circle", float(e[0]), 0, 1e-9, absolute=True)
    rng = np.random.default_rng(3)
    worst = 0.0
    for _ in range(300):
        la, ba, phi, ci = rng.uniform(5, 20), rng.uniform(0.2, 0.6), rng.uniform(0, math.pi), rng.uniform(0.45, 1)
        big, q, th = T.project_ellipse(la, la * ba, phi, ci)
        da, de, dp = B.deproject([big], [1 - q], [math.degrees(th)], 1 - ci, 0.0)
        worst = max(worst, abs(da[0] / la - 1), abs(1 - de[0] - ba), float(B.dpa(dp[0], math.degrees(phi))) / 90)
    check("300 bars tilted and turned back: worst error of length, width, angle", worst, 0, 1e-6)
    yy, xx = np.mgrid[:121, :121]
    r, th = np.hypot(xx - 60, yy - 60), np.arctan2(yy - 60, xx - 60)
    img = np.exp(-r / 15) * (1 + 0.4 * np.cos(2 * (th - 0.5)) + 0.1 * np.cos(th))
    h = B.harmonics(img, np.zeros(img.shape, bool), 60, 60, 0.0, 0.0, [15.0, 25.0])
    check("Fourier modes of a known pattern: A2", h[0, 1], 0.4, 0.01)
    check("  A1", h[0, 0], 0.1, 0.02)
    check("  angle of the two-fold term", h[0, 4], math.degrees(0.5), 0.01, "deg")
    # a barred and an unbarred disc through the real chain, on clean sky
    psf, fw = P.load("F200W"), P.fwhm(P.load("F200W"), M.PIXEL) / M.PIXEL
    g = {"h": 3.0, "cos_i": 0.8, "a_bar": 4.0, "ba_bar": 0.3, "phi": 1.0, "dent": 0.6, "f_bulge": 0.1, "r_bulge": 0.5, "pa": 0.4}
    with_bar, without = (T.paint(dict(g), 1.0, 21.5, psf, b) for b in (True, False))
    check("a bar is made of the disc's own stars: the total light stays the same", with_bar.sum(), without.sum(), 5e-3)
    found = []
    for barred in (True, False):
        im = T.paint(dict(g), 1.0, 21.5, psf, barred) + rng.normal(0, 0.02, (353, 353))
        p = Me.prepare(M.mosaic("F200W"), 176.0, 176.0, np.array([176.0]), np.array([176.0]), image=im)
        found.append(B.classify(B.analyse(p, fw), fw))
    check_true("an artificial barred disc is called barred", found[0]["bar"], f"length {found[0].get('a_bar', 0):.1f} px")
    want, _, _ = T.project_ellipse(4.0, 1.2, 1.0, 0.8)
    import sizemass as Z
    check("  its length on the sky", found[0]["a_bar"] * M.PIXEL * float(Z.kpc_per_arcsec(1.0)), want, 0.25, "kpc")
    check_true("the same disc without its bar is not", not found[1]["bar"])
    c = T.completeness()
    c = c[c.band == "F200W"]
    check_true("artificial discs without a bar: hardly any false alarm", c.false_alarms.iloc[0] < 0.02, f"{100 * c.false_alarms.iloc[0]:.1f}%")
    check_true("  strong bars: rarely found below 3 blur widths, mostly above 4", c.found_strong[c.length_hi <= 3].max() < 0.12
               and c.found_strong[(c.length_lo >= 4) & (c.length_hi <= 9)].min() > 0.5)


# --- 8. The measuring chain and the data --------------------------------------------------------------------------------

def _square(job):
    return [{"job": job, "value": job * job}]


def _nothing():
    pass


def test_chain():
    print("\nThe measuring chain on real sky")
    import pooled
    import psf as P
    import sersic as S
    part = C.DATA_DIR / "scratch" / "selftest.partial"
    part.unlink(missing_ok=True)
    first = pooled.run(_square, list(range(12)), "selftest", 2, _nothing)
    lines = part.read_text().splitlines()
    part.write_text("\n".join(lines[:5]) + "\n" + lines[5][:9])                       # as if the power had failed
    again = pooled.run(_square, list(range(12)), "selftest", 2, _nothing)
    pooled.finish("selftest")
    check_true("an interrupted job resumes and gives the same answer, in order", first == again == [{"job": i, "value": i * i} for i in range(12)])
    p = P.load("F200W")
    for m in range(200, 700, 20):
        p.rows(S.fft_even(m))
    held = sum(v[2].nbytes + v[3].nbytes for v in p._cache.values())
    check_true("the renderer's memory stays bounded over 25 stamp sizes", held <= S.CACHE_BYTES, f"{held / 1e6:.0f} MB")
    import simulate as I
    I._init("F200W")
    pull, bad = [], 0
    for i, (mag, re, n, q) in enumerate(((21.5, 0.5, 1.0, 0.5), (22.5, 0.3, 1.0, 0.8), (23.0, 0.2, 2.5, 0.7), (23.5, 0.15, 1.5, 0.5),
                                         (22.0, 0.4, 3.0, 0.8), (24.0, 0.25, 1.0, 0.6))):
        r = I._one(("F200W", [7, i], {"mag": mag, "re": re, "n": n, "q": q, "theta": 0.3 * i}, None))
        if r["status"] != "ok" or int(r["flag"]) & 7:
            bad += 1
            continue
        pull.append(math.log10(r["re"] / re))
    check_true("six galaxies hidden in the real F200W mosaic are all measured", bad == 0)
    check("  their sizes, worst error", np.abs(pull).max(), 0, 0.06, "dex", absolute=True)
    import measure as Me
    check("electrons per 10 nJy in F200W (header, gain, exposure time)", Me.electrons_per_unit("F200W"), 1300, 0.25)


def test_data():
    print("\nThe data files")
    import hubble as H
    import remote as R
    man = R.load_manifest()
    files = man.get("files", man)
    check_true("the download manifest lists sizes and checksums", len(files) >= 10, f"{len(files)} files")
    two = pd.DataFrame({"ra": [214.85, 214.85 + 6 / 3600 / math.cos(math.radians(52.8))], "dec": [52.8, 52.8]})
    x, y = H.positions(two, H.layout("F160W"))[:2]
    check("Hubble mosaic: six arcseconds are a hundred 60-mas pixels", math.hypot(x[1] - x[0], y[1] - y[0]), 100, 2e-3, "px")
    # The 3D-HST catalogue sits 0.2" off JWST's positions, but the Hubble mosaics themselves do not
    import catalogs as K
    s = pd.read_csv(C.DERIVED_DIR / "hst_shift.csv")
    cat = np.hypot(*K.astrometric_offset(K.ceers(), K.hst3d()))
    check("  the 3D-HST catalogue's offset is not in the Hubble images", 0.06 * math.hypot(s.dx.median(), s.dy.median()), cat, 0.05,
          "\"", absolute=True)


# --- 9. The README against results.json ---------------------------------------------------------------------------------

def _num(v: float, n: int = 2) -> str:
    return f"{v:.{n}f}".replace("-", "−")


def _pm(v: float, err: float, n: int = 2) -> str:
    return f"{_num(v, n)} ± {err:.{n}f}"


def _pct(v: float, n: int = 0) -> str:
    return f"{100 * v:.{n}f}%"


def quoted(r: dict) -> dict[str, str]:
    """The README's numbers that come from results.json, written the way the README writes them."""
    import sizemass as Z
    g, b, h, s = r["growth"], r["bars"], r["hubble"], r["sample"]
    v = {x["variant"]: x for x in g["variants"]}
    sf, q, rate, far, near = g["SF"], g["Q"], g["SF_hubble_rate"], b["beyond_z2"], b["beyond_z2_same_size"]
    miss, cal = h["missed"], b["calibration"]
    late = [miss[3]["missed"] + miss[4]["missed"], miss[3]["n"] + miss[4]["n"]]
    out = {
        "galaxies": f"{s['sample']:,} galaxies",
        "area": f"({s['area_arcmin2']:.0f} square arcminutes",
        "with spectra": f"({s['with_spectra']:,} galaxies)",
        "photometric redshifts": f"scatter {r['redshifts']['scatter']:.3f}, {_pct(r['redshifts']['outliers'])} far off",
        "growth, star-forming": f"**{_pm(sf['beta'], sf['dbeta'])}**",
        "growth, quiescent": f"**{_pm(q['beta'], q['dbeta'])}**",
        "growth below z = 3": _pm(g["SF_below_3"]["beta"], g["SF_below_3"]["dbeta"]),
        "growth above z = 2": _pm(g["SF_above_2"]["beta"], g["SF_above_2"]["dbeta"]),
        "growth with H": f"H^(**{_pm(rate['beta'], rate['dbeta'])}**)",
        "size at z = 0.25": f"predicts {sf['B'] * 1.25 ** sf['beta']:.1f} kpc",
        "size at z = 0.25 with H": f"The version with H gives {rate['B'] * (0.3 * 1.25 ** 3 + 0.7) ** (rate['beta'] / 2):.1f}",
        "other masses": f"our {_num(v['the galaxies of those three, usual masses']['beta_SF'])} would become "
                        f"{_num(v['masses from Dense Basis']['beta_SF'])} to {_num(v['masses from LePhare']['beta_SF'])}",
        "other masses, quiescent": f"from {_num(v['masses from LePhare']['beta_Q'], 1)} to "
                                   f"{_num(v['masses from Dense Basis']['beta_Q'], 1)} for quiescent",
        "the CEERS team's sizes": f"sizes in our analysis give {_num(v['CEERS team' + chr(39) + 's GALFIT sizes']['beta_SF'])}",
        "one filter for all": f"{_num(v['everything in F200W']['beta_SF'])} in F200W instead of",
        "no little red dots": f"{_num(v['without little red dots']['beta_SF'])} instead of",
        "little red dots": f"{g['red_dots']['red_dots']} of our {g['red_dots']['galaxies']} galaxies",
        "no trusted size": f"{_pct(g['unmeasured']['without_size'] / g['unmeasured']['galaxies'])} of the star-forming galaxies above 3 billion",
        "Hubble against JWST": f"{h['vs_jwst']['n']} galaxies",
        "missing below z = 2": f"lacks one of {miss[0]['n'] + miss[1]['n']} massive",
        "missing at z = 3-4": f"{miss[3]['missed']} of {miss[3]['n']}",
        "missing beyond z = 4": f"{miss[4]['missed']} of {miss[4]['n']}",
        "missing beyond z = 3": f"({late[0]} of {late[1]})",
        "dusty": f"{_pct(h['dusty']['missed'])} have more",
        "dusty, of all": f"against {_pct(h['dusty']['all_massive_beyond_z3'])} of all",
        "bars found": f"**{100 * cal['F200W']['bar']['cross_validated']:.0f} ± 5%**",
        "false alarms": f"**{100 * cal['F200W']['No']['cross_validated']:.0f} ± 2%**",
        "bars found in F444W": f"finds only {_pct(cal['F444W']['bar']['cross_validated'])} of the volunteers",
        "discs": f"{b['n_sample']} massive discs",
        "bars beyond z = 2": f"{far['bars']} of {far['n']} discs ({_pct(far['observed'], 1)})",
        "bars expected there": f"{_pct(near['expected'], 1)} are expected",
        "bars expected, small": f"{_pct(far['expected'], 1)} are expected",
        "by luck": f"by luck is {near['p_no_drop']:.4f}",
        "by luck, small": f"(probability {far['p_no_drop']:.2f})",
        "Le Conte's bars": f"of {b['leconte24']['judged_by_volunteers']} bars that Le Conte",
        "Le Conte's bars, volunteers": f"only {b['leconte24']['F444W']['volunteers']} barred",
    }
    for x in b["bins"]:
        out[f"bars from z = {x['z_lo']:g}"] = (f"| {x['z_lo']:g}–{x['z_hi']:g} | {x['n']} | {x['bars']} ({_pct(x['raw'])}) | "
                                               f"{_pct(x['expected_same_size'])} | {_pct(x['expected'])} |")
    for x in r["ancestors"]:
        last = x["z"] == 5                                                            # the row with the words in it
        out[f"ancestors at z = {x['z']:g}"] = (f" | {10 ** (x['logm'] - 9):.{1 if x['logm'] < 9 else 0}f}{' billion suns' * last}"
                                               f" | {x['n']} | {'about ' * last}{x['re_kpc']:.1f} kpc")
    for x in g["slices"][:8]:
        quiet = "–" if x["n_Q"] < 12 else f"{10 ** x['logA_Q']:.{2 if x['logA_Q'] < 0 else 1}f}"
        out[f"sizes at z = {x['z']:.2f}"] = (f"| {x['z']:.2f} | {Z.COSMO.age(x['z']).value:.1f} | {10 ** x['logA_SF']:.1f} | {x['n_SF']}"
                                             f" | {quiet} | {x['n_Q']} |")
    for lo, name in ((9.0, "1–3 billion suns"), (9.5, "3–10 billion"), (10.0, "10–30 billion")):
        row = [f"{100 * x['f_elongated']:.0f} ± {100 * x['f_elongated_err']:.0f}" for x in r["shapes3d"]["bins"] if x["logm_lo"] == lo]
        out[f"cigars, {name}"] = f"| {name} | {' | '.join(row)} |"
    for era in ("z3_to_7", "z2_to_3"):
        e = {(x["stat"], x["size"]): (x["ratio"], x["err"]) for x in r["smoothness"][era]}
        for stat, name, n in (("asymmetry", "asymmetry", 2), ("rough", "light missed by a smooth ellipse", 2),
                              ("merger", "share called clumpy or merging", 1)):
            pair = [_pm(*e[stat, size], n) for size in ("shrunk", "same") if (stat, size) in e]
            if era == "z3_to_7":
                out[f"mess, {name}"] = f"| {name} | {' | '.join(pair)} |"
            elif stat == "asymmetry":
                out["mess at z = 2-3"] = " and ".join(pair)
    return out


def test_readme():
    print("\nThe README")
    text = " ".join((C.PROJECT_DIR / "README.md").read_text().split())
    bare = text.replace(" kpc |", " |").replace(" billion years |", " |")             # units only in a table's first row
    want = quoted(json.loads((C.PROJECT_DIR / "results.json").read_text()))
    lost = [f"{k}: {s}" for k, s in want.items() if s not in text and s not in bare]
    check_true(f"{len(want)} numbers and table rows of README.md agree with results.json", not lost, "; ".join(lost))


def main(argv=None) -> int:
    warnings.filterwarnings("ignore")
    t0 = time.time()
    names = argv if argv is not None else sys.argv[1:]
    for f in (test_sersic, test_psf, test_cosmology, test_progenitors, test_size_mass, test_restframe, test_move,
              test_shapes, test_bars, test_chain, test_data, test_readme):
        if not names or f.__name__[5:] in names:
            f()
    n_fail = sum(not ok for _, ok, _ in RESULTS)
    print(f"\n{len(RESULTS) - n_fail}/{len(RESULTS)} checks passed in {time.time() - t0:.0f} s")
    for label, ok, how in RESULTS:
        if not ok:
            print(f"  FAILED: {label} ({how})")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
