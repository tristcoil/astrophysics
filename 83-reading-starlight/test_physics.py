"""Self-checks of B7's physics and machinery against answers known independently.

    python test_physics.py      # about 15 seconds; offline once data/ is filled

No test framework (the shared venv has no pytest): each check prints ok/FAIL with the value,
what it is compared with and how far off it is; the exit code is 1 if anything failed. The
references are things this project does not compute itself: laboratory wavelengths, worked
examples of a textbook, John's (1988) H- cross-section, measured widths of H-beta in plasmas,
the `extinction` package, astropy's cosmology, scipy's solvers, noise that we made ourselves,
and galaxies whose class everybody agrees on. The last group pins down mistakes made (and
mended) while building the project, so that they cannot come back.
"""

from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "2")

import json  # noqa: E402
import re  # noqa: E402
import sys  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import config as C  # noqa: E402
import library as L  # noqa: E402
import redshift as Z  # noqa: E402
import saha  # noqa: E402
import spectra as S  # noqa: E402

RESULTS: list[tuple[str, bool, str]] = []


def check(label: str, got: float, expected: float, tol: float, unit: str = "", *, absolute: bool = False) -> bool:
    """``got`` within ``tol`` of ``expected`` (fractional unless ``absolute``)."""
    got = float(got)
    err = abs(got - expected) if absolute or expected == 0 else abs(got - expected) / abs(expected)
    ok = bool(err <= tol)
    how = f"|diff| {err:.2g}" if absolute or expected == 0 else f"{err * 100:.3g}% off"
    RESULTS.append((label, ok, how))
    print(f"  [{'ok  ' if ok else 'FAIL'}] {label:<66} {got:>11.6g} vs {expected:>10.6g} {unit:<6} ({how})")
    return ok


def check_true(label: str, condition: bool, detail: str = "") -> bool:
    ok = bool(condition)
    RESULTS.append((label, ok, detail))
    print(f"  [{'ok  ' if ok else 'FAIL'}] {label}" + (f"  ({detail})" if detail else ""))
    return ok


# --- 1. Wavelengths ----------------------------------------------------------------------------------

def test_wavelengths():
    print("Wavelengths: laboratory values, and Bohr's formula")
    for name, air, vac in (("Na D2", 5889.95095, 5891.58326), ("Ca II K", 3933.663, 3934.777), ("[O III]", 5006.843, 5008.240)):
        check(f"{name} from air to vacuum", S.air_to_vacuum(air), vac, 0.005, "A", absolute=True)
    r_h, r_he = 109_677.583, 109_722.274                          # Rydberg constants of H and He+, 1/cm
    for name, n in (("Halpha", 3), ("Hbeta", 4), ("Hgamma", 5), ("Hdelta", 6)):
        check(f"{name}: Bohr's formula", S.EMISSION[name], 1e8 / (r_h * (1 / 4 - 1 / n**2)), 0.12, "A", absolute=True)
    check("He II 4542: Bohr's formula for charge 2, levels 4 and 9", saha.LINES["He II 4542"][0][5],
          1e8 / (4 * r_he * (1 / 16 - 1 / 81)), 0.12, "A", absolute=True)


# --- 2. Saha and Boltzmann -----------------------------------------------------------------------------

def test_atoms():
    print("Saha and Boltzmann: worked examples of Carroll & Ostlie, An Introduction to Modern Astrophysics, ch. 8")
    ne = lambda pe, t: pe / (saha.K_ERG * t)                                                       # noqa: E731
    t = 85_400.0
    check("hydrogen: as many atoms in level 2 as in level 1 at 85,400 K", 4 * np.exp(-10.1988 / (saha.K_EV * t)), 1.0, 0.01)
    grid = np.linspace(8000, 12_000, 4001)
    half = grid[np.argmin(np.abs(saha.ion_fractions("H", grid, ne(200.0, grid))[0] - 0.5))]
    check("hydrogen half ionised at 200 dyn/cm2 of electron pressure", half, 9600, 0.01, "K")
    check("most atoms in level 2 at 200 dyn/cm2", saha.level_population_peak(200.0), 9900, 0.01, "K")
    x = saha.ion_fractions("H", 5777.0, ne(15.0, 5777.0))
    check("the Sun: ionised over neutral hydrogen", x[1] / x[0], 7.70e-5, 0.02)
    x = saha.ion_fractions("Ca", 5777.0, ne(15.0, 5777.0))
    check("the Sun: Ca II over Ca I", x[1] / x[0], 918, 0.05)
    check("the Sun: partition function of Ca I", saha.partition("Ca", 0, 5777.0), 1.32, 0.03)
    check("the Sun: partition function of Ca II", saha.partition("Ca", 1, 5777.0), 2.30, 0.03)


# --- 3. The fog -----------------------------------------------------------------------------------------

def test_opacity():
    print("Continuous opacity: H- from John (1988), hydrogen level by level (Kramers), electrons from Thomson")
    T, pe = 5777.0, 15.0
    ne = pe / (saha.K_ERG * T)
    _, p = saha.continuous_opacity(5000.0, T, ne, 1e17, split=True)
    c = (152.519, 49.534, -118.858, 92.536, -34.194, 4.982)
    d = 1 / 0.5 - 1 / 1.6419                                        # 1/micron
    sigma = 1e-18 * 0.5**3 * d**1.5 * sum(a * d ** (k / 2) for k, a in enumerate(c))
    per_atom = ne / 4 * (saha.H_ERG**2 / (2 * np.pi * saha.M_E * saha.K_ERG * T)) ** 1.5 * np.exp(0.754 / (saha.K_EV * T))
    bf = sigma * per_atom * (1 - np.exp(-1.43877688e8 / (5000 * T)))
    ff = np.array([[2483.3460, 285.8270, -2054.2910, 2827.7760, -1341.5370, 208.9520],
                   [-3449.8890, -1158.3820, 8746.5230, -11485.6320, 5303.6090, -812.9390],
                   [2200.0400, 2427.7190, -13651.1050, 16755.5240, -7510.4940, 1132.7380],
                   [-696.2710, -1841.4000, 8624.9700, -10051.5300, 4400.0670, -655.0200],
                   [88.2830, 444.5170, -1863.8640, 2095.2880, -901.7880, 132.9850]])
    ff = 1e-29 * pe * (5040 / T) ** (np.arange(3, 8) / 2) @ ff @ 0.5 ** np.array([2.0, 0, -1, -2, -3, -4])
    check("H- at 5,000 A in the Sun, per hydrogen atom", p["H-"], bf + ff, 0.01, "cm2")
    T, lam = 12_000.0, 4500.0
    ne = 1e14
    _, p = saha.continuous_opacity(lam, T, ne, 1e15, split=True)
    n, kt = np.arange(3, 200), saha.K_EV * T
    levels = np.sum(np.exp(-13.598 * (1 - 1 / n**2) / kt) / n**3) + kt / (2 * 13.598) * np.exp(-13.598 / kt)
    ref = 7.91e-18 * (lam / 911.75) ** 3 * levels * (1 - np.exp(-1.43877688e8 / (lam * T)))
    neutral = saha.ion_fractions("H", T, ne)[0]
    check("hydrogen at 4,500 A and 12,000 K, without Gaunt factors", p["H I"] / neutral, ref, 0.06, "cm2")
    check("electrons: Thomson", p["electrons"], 6.6524587e-25 * 0.1, 1e-6, "cm2")
    j = [saha.continuous_opacity(w, T, ne, 1e15, split=True)[1]["H I"] for w in (3640.0, 3655.0)]
    check_true("the opacity jumps up below the Balmer limit", j[0] > 5 * j[1], f"factor {j[0] / j[1]:.1f} at 12,000 K")


# --- 4. The model star -----------------------------------------------------------------------------------

def test_atmosphere():
    print("The grey atmosphere: energy, the Sun's pressure, and the what-if atmosphere")
    a = saha.atmosphere(*saha.SUN)
    check("the Sun: gas pressure at tau = 1 (VAL-C: 1.17e5)", np.interp(0.0, saha.LOG_TAU, a["p"]), 1.17e5, 0.25, "dyn")
    w = np.geomspace(300, 1e7, 1500)
    f = np.array([saha.emergent_flux(a, np.ones((1, len(a["tau"]))), x)[0] for x in w])
    total = np.trapezoid(np.pi * 2 * saha.H_ERG * saha.C_CM**2 / (w * 1e-8) ** 5 * f, w * 1e-8)
    check("all the light of a grey star is sigma T^4", total, 5.670374e-5 * 5777.0**4, 0.01, "cgs")
    b = saha.atmosphere_with_solar_fog(*saha.SUN)
    mid = (saha.LOG_TAU > -3) & (saha.LOG_TAU < 1)
    check("the Sun with the Sun's fog is the Sun (two integrators)", np.max(np.abs(np.log(b["p"] / a["p"])[mid])), 0.0, 0.03)
    check("a 9,000 K star with the Sun's fog: hydrostatic at tau = 1",
          np.gradient(saha.atmosphere_with_solar_fog(9000.0, 4.2)["p"], np.log(a["tau"]))[50],
          10**4.2 * 1.0 / (a["k5000"][50] / (saha.MU_PER_H * saha.AMU)), 0.02, "dyn")


# --- 5. Line shapes ---------------------------------------------------------------------------------------

def test_profiles():
    print("Line shapes: Holtsmark's distribution, H-beta in laboratory plasmas, Voigt")
    beta, wb = saha._holtsmark()
    tail = 1.496 * beta[-1] ** -1.5 / 1.5
    check("Holtsmark's distribution adds up to one", np.trapezoid(wb, beta) + tail, 1.0, 0.005)
    check("... and peaks at 1.607", beta[np.argmax(wb)], 1.607, 0.05, absolute=True)
    x = np.linspace(-200, 200, 40_001)
    for ne in (1e15, 1e16, 1e17):                                    # Gigosos, Gonzalez & Cardenoso (2003)
        y = saha.stark_profile(x, 2, 4, np.array([ne]))[:, 0]
        wide = x[y > y.max() / 2]
        check(f"full width of H-beta at {ne:.0e} electrons per cm3", wide.max() - wide.min(), 48.0 * (ne / 1e17) ** 0.68116, 0.06, "A")
    y = saha.voigt(np.linspace(-400, 400, 400_001), np.array([0.5]), np.array([0.3]))[:, 0]
    check("a Voigt profile adds up to one", np.trapezoid(y, dx=0.002), 1.0, 1e-3)
    half = np.linspace(-400, 400, 400_001)[y > y.max() / 2]
    fl, fg = 0.6, 0.5 * 2.35482
    check("... with the width of Olivero & Longbothum (1977)", half.max() - half.min(),
          0.5346 * fl + np.sqrt(0.2166 * fl**2 + fg**2), 0.005, "A")


# --- 6. Measuring lines -------------------------------------------------------------------------------------

def test_equivalent_width():
    print("Equivalent widths and the 4,000 A break on spectra made by hand")
    lg = L.LOGLAM
    lam = 10.0**lg
    w0, ew, sig = 4862.68, 3.0, 4.0
    line = 1 - ew / (np.sqrt(2 * np.pi) * sig) * np.exp(-0.5 * ((lam - w0) / sig) ** 2)
    sloping = 1 + 2e-4 * (lam - w0)
    check("a line of 3 A on a sloping continuum", S.equivalent_width(lg, line * sloping, "Hbeta"), ew, 0.005, "A")
    rng = np.random.default_rng(1)
    noisy = line * sloping + rng.normal(0, 0.05, (600, len(lam)))
    got, err = S.equivalent_width(lg, noisy, "Hbeta", np.full_like(noisy, 1 / 0.05**2))
    check("scatter of 600 noisy copies over the quoted error", np.std(got) / np.median(err), 1.0, 0.10)
    check("... and no bias", (np.mean(got) - ew) / (np.std(got) / np.sqrt(600)), 0.0, 3.5, "sigma", absolute=True)
    step = np.where(lam < 3980, 1.0, 2.0) / lam**2
    check("D4000 of a step of two in light per frequency", S.d4000n(lg, step), 2.0, 1e-3)
    gap = line * sloping
    gap[(lam > 4700) & (lam < 4810)] = np.nan
    check_true("a missing side band gives no number instead of a wrong one", not np.isfinite(S.equivalent_width(lg, gap, "Hbeta")))


# --- 7. Dust -----------------------------------------------------------------------------------------------------

def test_dust():
    print("The dust curve against the `extinction` package (Cardelli, Clayton & Mathis 1989)")
    import extinction
    w = np.array([3700.0, 4400.0, 5500.0, 6563.0, 8000.0, 10_000.0])
    ref = extinction.ccm89(w, 1.0, 3.1)
    check("largest difference at six wavelengths, 3,700-10,000 A", np.max(np.abs(L.dust_curve(w) - ref)), 0.0, 0.002, absolute=True)


# --- 8. The redshift machine ------------------------------------------------------------------------------------------

def test_solver():
    print("Non-negative least squares: our compiled solver against scipy's, also where columns repeat")
    from scipy.optimize import nnls
    rng = np.random.default_rng(5)
    worst = 0.0
    for k in range(300):
        J = int(rng.integers(2, 14))
        base = rng.normal(size=(60, 3))
        A = np.abs(base @ rng.normal(size=(3, J)) + 0.3 * rng.normal(size=(60, J)))
        if k % 3 == 0:
            A[:, -1] = A[:, 0]                                        # a template twice: this once looped for ever
        b = A @ np.clip(rng.normal(size=J), 0, None) + rng.normal(size=60)
        gain = Z._nnls(A.T @ A, A.T @ b, np.zeros(J), np.zeros(J, bool))
        ref = b @ b - nnls(A, b)[1] ** 2
        worst = max(worst, abs(gain - ref) / max(ref, 1.0))
    check("300 random problems: largest difference in chi^2 won", worst, 0.0, 1e-6)


def test_fitter():
    print("Delta chi^2 by Fourier transform against a direct fit, one redshift at a time")
    import templates as T
    from scipy.optimize import lsq_linear
    lg = 3.58 + S.DLOG * np.arange(3850)
    rng = np.random.default_rng(2)
    f = 5 + np.cumsum(rng.normal(0, 0.02, len(lg))) + rng.normal(0, 1.0, len(lg))
    w = rng.uniform(0.5, 1.5, len(lg)) * (rng.uniform(size=len(lg)) > 0.03)
    ft = Z.Fitter(T.galaxy(), lg)
    gain, chi_poly, _, npix = ft.run(f, w)
    worst, pick = 0.0, rng.choice(np.flatnonzero(npix > 3000), 6, replace=False)
    P = np.polynomial.legendre.legvander(np.linspace(-1, 1, len(lg)), Z.N_POLY - 1)
    for k in pick:
        s = ft.shift[k] + np.arange(len(lg))
        ok = (s >= 0) & (s < ft.t.T.shape[1])
        ok[ok] &= ft.t.cover[s[ok]] > 0
        r = np.sqrt(w[ok])[:, None]
        t = ft.t.T[:, s[ok]].T
        size = np.sqrt((t**2).mean(axis=0))
        y = f[ok] * r[:, 0]
        poly = np.linalg.lstsq(P[ok] * r, y, rcond=None)[0]
        c0 = np.sum((y - P[ok] * r @ poly) ** 2)
        J = t.shape[1]
        fit = lsq_linear(np.hstack([t / size, P[ok]]) * r, y, (np.r_[np.zeros(J), np.full(Z.N_POLY, -np.inf)], np.inf), tol=1e-13,
                         max_iter=2000)
        worst = max(worst, abs(gain[k] - (c0 - 2 * fit.cost)) / max(c0 - 2 * fit.cost, 5.0), abs(chi_poly[k] / c0 - 1))
    check("six redshifts: largest difference", worst, 0.0, 2e-3)


def test_fakes():
    print("Fake galaxies and quasars of known redshift, buried in noise")
    import templates as T
    lg = 3.58 + S.DLOG * np.arange(3850)
    rng = np.random.default_rng(8)
    g, q, st = T.galaxy(), T.quasar(), T.stars()
    fits = Z.Fitter(g, lg), Z.Fitter(q, lg)
    pulls, right = [], 0
    for k in range(100):                                             # pixels that no template covers count as missing
        z = rng.uniform(0.02, 0.45)
        rest = lg - np.log10(1 + z)
        at = g.loglam0 + S.DLOG * np.arange(g.T.shape[1])
        amp = np.zeros(len(g.T))
        amp[rng.integers(0, 8, 2)] = rng.uniform(0.3, 1.0, 2)
        flux = np.interp(rest, at, amp @ g.T)
        seen = np.interp(rest, at, g.cover, left=0.0, right=0.0) > 0.99
        flux *= 1 / np.median(flux[seen])
        r = Z.classify(flux + rng.normal(0, 0.18, len(lg)), seen / 0.18**2, lg, *fits, st)
        right += r["class"] != "STAR" and abs(np.log((1 + r["z"]) / (1 + z))) * S.C_KMS < 300
        pulls.append((r["z"] - z) / r["z_err"])
    # (a mix of old giants alone may be named "QSO": our quasar recipe holds an old host galaxy)
    check("100 galaxies at 5.6 sigma per pixel: redshift right", right, 100, 0.0)
    check("... scatter over the quoted error", 1.4826 * np.median(np.abs(pulls)), 1.0, 0.25)
    right = 0
    for k in range(12):
        z = rng.uniform(0.4, 3.8)
        flux = np.interp(lg - np.log10(1 + z), q.loglam0 + S.DLOG * np.arange(q.T.shape[1]), q.T[0], left=0.0, right=0.0)
        flux *= 1 / np.median(flux[flux > 0])
        r = Z.classify(flux + rng.normal(0, 0.25, len(lg)), np.full(len(lg), 16.0), lg, *fits, st)
        right += r["class"] == "QSO" and abs(np.log((1 + r["z"]) / (1 + z))) * S.C_KMS < 1000
    check("12 quasars at 4 sigma per pixel: class and redshift right", right, 12, 0.0)
    r = Z.classify(rng.normal(0, 1, len(lg)), np.ones(len(lg)), lg, *fits, st)
    check_true("pure noise is not a confident reading", r["confidence"] < Z.CONFIDENT, f"{r['confidence']:.1f} against {Z.CONFIDENT:.0f}")


# --- 9. Gas ---------------------------------------------------------------------------------------------------------------

def test_gas():
    print("Gas lines made by hand and measured by emission.py")
    import emission as G
    lam, disp = G.LAM, np.full(len(G.LAM), 1.1)
    truth = {"Halpha": 300.0, "Hbeta": 95.0, "[N II] 6584": 110.0, "[O III] 5007": 60.0, "[S II] 6717": 45.0, "[S II] 6731": 32.0}
    parts = {"Halpha": ((6564.614, 1.0),), "Hbeta": ((4862.683, 1.0),), "[N II] 6584": ((6585.268, 1.0), (6549.859, 1 / 3.05)),
             "[O III] 5007": ((5008.240, 1.0), (4960.295, 1 / 2.98)), "[S II] 6717": ((6718.294, 1.0),), "[S II] 6731": ((6732.674, 1.0),)}
    width, v = 120.0, 25.0
    y = np.zeros(len(lam))
    for n, f in truth.items():
        for w0, rel in parts[n]:
            c, s = w0 * (1 + v / S.C_KMS), w0 * np.hypot(width, 1.1 * S.PIX_KMS) / S.C_KMS
            y += f * rel * np.exp(-0.5 * ((lam - c) / s) ** 2) / (np.sqrt(2 * np.pi) * s)
    rng = np.random.default_rng(4)
    got = [G.fit_lines(y + rng.normal(0, 0.6, len(lam)), np.full(len(lam), 1 / 0.36), disp) for _ in range(12)]
    for n, f in truth.items():
        x = np.array([g[n] for g in got])
        check(f"{n}: flux", x.mean(), f, 0.03 if f > 50 else 0.05)
    pull = np.concatenate([[(g[n] - f) / g[f"{n}_err"] for g in got] for n, f in truth.items()])
    check("scatter over the quoted error, 72 measurements", np.std(pull), 1.0, 0.3)
    check("velocity", np.mean([g["v"] for g in got]), v, 4.0, "km/s", absolute=True)
    check("width of the hydrogen lines", np.mean([g["sigma_balmer"] for g in got]), width, 0.04, "km/s")


def test_recombination():
    print("The check of hydrogen lines against atomic physics: 0.35 A of H-beta taken away from 1,500 fakes")
    import emission as G
    rng = np.random.default_rng(3)
    w = np.array([G.E[k] for k in G.RECOMBINATION])
    check("Calzetti's dust curve at 5,500 A", G.calzetti(5500.0), 1.0, 0.005)
    for miss in (0.0, 0.35):
        ratio = np.array(list(G.RECOMBINATION.values())) * 10 ** (-0.4 * rng.uniform(0, 2.5, (1500, 1)) * L.dust_curve(w))
        cont = np.column_stack([np.ones(1500), rng.uniform(0.9, 1.6, 1500), rng.uniform(0.9, 1.9, 1500)])
        flux = ratio / ratio[:, :1] * 10 ** rng.uniform(1.0, 2.2, (1500, 1))
        flux[:, 1] -= miss * cont[:, 1]
        flux += rng.normal(size=flux.shape) * 0.1 * cont
        k = flux[:, 2] > 0.3 * cont[:, 2]
        check(f"put in {miss}", G.recombination_check(flux[k], cont[k], 0.1 * cont[k], n_boot=2)["missing"], miss, 0.04, "A", absolute=True)


def test_classes():
    print("BPT classes of well-known galaxy centres; line ratios of Ho, Filippenko & Sargent (1997)")
    import bpt
    rows = {"IC 10": (0.04, 4.35, 0.06, "star-forming"), "NGC 2903": (0.34, 0.10, 0.19, "star-forming"),
            "NGC 1068": (0.76, 12.82, 0.24, "Seyfert"), "NGC 5194 (M51)": (2.90, 8.96, 0.86, "Seyfert"),
            "NGC 1052": (1.20, 2.01, 1.72, "LINER")}
    d = pd.DataFrame([{"h_alpha_flux": 1.0, "h_beta_flux": 1.0, "nii_6584_flux": a, "oiii_5007_flux": b, "sii_6717_flux": c / 2,
                       "sii_6731_flux": c / 2, "oi_6300_flux": 0.1} for a, b, c, _ in rows.values()])
    for name, got, want in zip(rows, bpt.classify(d, np.ones(len(d), bool)), [r[3] for r in rows.values()]):
        check_true(f"{name} is {want}", got == want, got)


# --- 10. Quasars -------------------------------------------------------------------------------------------------------------

def test_quasar_peak():
    print("The peak of a broad line in noise")
    import quasars as Q
    rng = np.random.default_rng(6)
    z = 1.2
    wave = Q.LINES["Mg II"][0]
    v = S.C_KMS * np.log(Q.LAM / (wave * (1 + z)))
    flux = 5 + 8 * np.exp(-0.5 * (v / 1500) ** 2)
    iv = np.full(len(flux), 1 / 0.8**2)
    got = [Q.peak(flux + rng.normal(0, 0.8, len(flux)), iv, z + rng.normal(0, 0.003), "Mg II", rng, n_mc=16) for _ in range(60)]
    dv = np.array([S.C_KMS * np.log(g[0] / (wave * (1 + z))) for g in got])
    check("60 noisy copies: mean offset", dv.mean(), 0.0, 60.0, "km/s", absolute=True)
    check("... scatter over the quoted error", np.std(dv) / np.median([g[3] for g in got]), 1.0, 0.45)


# --- 11. Distances ---------------------------------------------------------------------------------------------------------------

def test_distances():
    print("Distances, travel times and volumes against astropy")
    import cosmology as K
    from astropy.cosmology import FlatLambdaCDM
    ap = FlatLambdaCDM(H0=70, Om0=0.3, Tcmb0=0)
    check("comoving distance at redshift 0.1", K.comoving_distance(0.1), ap.comoving_distance(0.1).value, 1e-5, "Mpc")
    check("K-correction, the example of Chilingarian's code", K.k_correction("g", 0.2, 1.1), 0.5209713976, 1e-6, "mag")
    rng = np.random.default_rng(7)
    M, gr = np.full(40_000, -20.5), np.full(40_000, 0.7)
    d3 = rng.uniform(K.comoving_distance(0.02) ** 3, K.comoving_distance(0.3) ** 3, len(M))
    zz = np.interp(d3 ** (1 / 3), K._DC, K._Z)
    m = M + K.distance_modulus(zz) + K.k_correction("r", zz, gr)
    seen = (m > 14.5) & (m < 17.77)
    v0 = K.comoving_distance(K.z_at_magnitude(M[:1], gr[:1], 14.5, 0.02, 0.3)) ** 3
    check("an evenly filled universe: mean V / Vmax", np.mean((d3[seen] - v0) / K.vmax(M, gr, (0.02, 0.3), 14.5, 17.77)[seen]), 0.5, 0.02)
    text = (C.PROJECT_DIR / "explorer_template.html").read_text()
    h, om, ol = (float(re.search(p, text).group(1)) for p in (r"const H = ([\d.]+)", r"m = (\.\d+), l", r", l = (\.\d+)"))
    travel = lambda z: 2 * h / (3 * np.sqrt(ol)) * (np.arcsinh(np.sqrt(ol / om)) - np.arcsinh(np.sqrt(ol / om) * (1 + z) ** -1.5))  # noqa: E731
    for z in (0.0618, 1.375, 3.477):
        check(f"the page's travel time at z = {z}", travel(z), ap.lookback_time(z).value, 1e-3, "Gyr")


# --- 12. Colours -------------------------------------------------------------------------------------------------------------------

def test_colour():
    print("The colour of glowing bodies: chromaticity against the Planckian locus of Kim et al. (2002)")
    import plotstyle as P
    w = np.arange(3800.0, 7801.0, 5.0)
    for T in (3000.0, 5772.0, 10_000.0):
        xyz = np.trapezoid(P.cie_xyz(w) * saha.planck(w, T) / w**5, w, axis=1)
        x = xyz[0] / xyz.sum()
        u = 1e3 / T
        c = (-0.2661239, -0.2343589, 0.8776956, 0.179910) if T < 4000 else (-3.0258469, 2.1070379, 0.2226347, 0.240390)
        check(f"x at {T:,.0f} K", x, c[0] * u**3 + c[1] * u**2 + c[2] * u + c[3], 0.006, absolute=True)


# --- 13. The files ---------------------------------------------------------------------------------------------------------------------

def test_files():
    print("The downloaded files")
    import remote as R
    m = R.load_manifest()
    if not m:
        print("  (data/ is empty)")
        return
    here = {k: C.DATA_DIR / k for k in m}
    check_true("every file of the manifest is there, with its size", all(p.exists() and p.stat().st_size == m[k]["bytes"] for k, p in here.items()),
               f"{len(m)} files")
    small = sorted(m, key=lambda k: m[k]["bytes"])[:40]
    check_true("SHA-256 of the 40 smallest", all(R.file_hash(here[k]) == m[k]["sha256"] for k in small))
    for plate, mjd in C.PLATES[:2]:
        p = S.read_plate(plate, mjd)
        check(f"plate {plate}: fibres", len(p["flux"]), 640, 0)
    lam = 10.0 ** p["loglam"]
    sky = np.isin(p["objtype"], ["SKY"])
    med = np.nanmedian(np.where(p["ivar"][sky] > 0, p["flux"][sky], np.nan)[:, (lam > 5000) & (lam < 7000)])
    check("empty-sky fibres show nothing (median, 1e-17 erg/s/cm2/A)", med, 0.0, 0.05, absolute=True)


# --- 14. Mistakes that must not come back ----------------------------------------------------------------------------------------------

def test_regressions():
    print("Mistakes made once")
    # a switch must change the line AND the fog, or it answers another question
    full, ion = (saha.line_strength("Hbeta", 11_000.0, 4.2, p) for p in ("full", "never ionised"))
    check("H-beta without ionisation, in the line and in the fog: the same line", ion / full, 1.0, 0.02)
    check_true("H-beta without hydrogen's own fog: far stronger", saha.line_strength("Hbeta", 11_000.0, 4.2, "no hydrogen fog") > 2.5 * full)
    fall = saha.why_hbeta_falls(20_000.0)
    check_true("H-beta's fall to 20,000 K: ionisation is not the cause ...", fall["never ionised"] > 0.93 * fall["full"],
               f"factor {fall['full']:.2f}, without it {fall['never ionised']:.2f}")
    check_true("... the fog-making levels and the weaker contrast are", fall["both"] < 1.25, f"without them {fall['both']:.2f}")
    cold = [saha.line_strength("Na D", 5777.0, 4.44, p) for p in ("full", "no excitation")]
    check("Na D starts from the lowest level: no excitation, little change", cold[1] / cold[0], 1.0, 0.12)
    # helium cores with thin skins sit among the A stars and weaken the hydrogen lines
    import stars as St
    t = St.line_table()
    k = St.clean(t)
    hb = St.horizontal_branch(t)
    check_true("no horizontal-branch star among the 'main sequence'", not (k & hb).any(), f"{int(hb.sum())} kept out")
    check_true("... but the hot ones still count as lamps behind the interstellar gas", (St.clean(t, dwarfs=False, halo=True) & hb).any())
    # an error page with status 200 is not data
    import fetch_data as FD
    import remote as R
    calls, real = [], R.http_get
    try:
        def fake(url, **_):
            calls.append(url)
            return b"<!doctype html><title>offline</title>" if len(calls) == 1 else b"#RESOURCE\n#Table VII_289_dr16q:\nz\n---\n1.841\n"
        R.http_get = fake
        text, server = FD._vizier("-source=x", "VII_289_dr16q")
    finally:
        R.http_get = real
    check_true("an error page sent as a success is refused and the next mirror asked", len(calls) == 2 and "1.841" in text, server)


def test_page():
    print("The interactive page says what the results say")
    page = C.FIGURE_DIR / "starlight_explorer.html"
    if not page.exists():
        print("  (not built yet)")
        return
    text = page.read_text()
    m = re.search(r"const D = (\{.*?\});\n", text, re.S)
    d = json.loads(m.group(1))
    res = json.loads(C.RESULTS_PATH.read_text())
    check("spectra read right, page against results.json", d["facts"]["right"], res["blind"]["blind"]["right"], 0)
    v = pd.read_csv(C.PROJECT_DIR / "tables" / "disagreements.csv").set_index(["plate", "fiber"])
    for o in d["comb"]["list"]:
        key = (o["plate"], o["fiber"])
        if key not in v.index:
            check_true(f"spectrum {key}: we, SDSS and the answer agree", abs(np.log((1 + o["ours"]) / (1 + o["goal"][0]))) * S.C_KMS < 2000
                       and abs(np.log((1 + o["sdss"]) / (1 + o["goal"][0]))) * S.C_KMS < 2000)
        elif v.who_is_wrong[key] == "both":
            check_true(f"spectrum {key}: neither program's reading passes for the answer",
                       min(abs(np.log((1 + o[k]) / (1 + o["goal"][0]))) for k in ("ours", "sdss")) * S.C_KMS > 2000)
    words = " ".join(w for x in d["why"]["words"].values() for w in x.values()) + " ".join(o["words"] for o in d["comb"]["list"])
    check_true("no hole in a sentence", not re.search(r"\bnan\b|None|\{|\}", words))
    fog = res["saha"]["fog_over_sun"]
    check_true("the fog's thickness is the one in results.json", f"{fog['9000']:.0f} times thicker than the Sun's at 9,000 K" in words)


def test_readme():
    """Every number of the results section, formatted from results.json, must stand in the text."""
    print("README.md quotes the numbers that the program finds")
    r = json.loads(C.RESULTS_PATH.read_text())
    text = " ".join((C.PROJECT_DIR / "README.md").read_text().split()).replace("**", "")
    n = lambda x, d=0: f"{x:,.{d}f}".replace("-", "\u2212")                                     # noqa: E731
    s = lambda x, d=0: f"{x:+,.{d}f}".replace("-", "\u2212")                                    # noqa: E731
    p = lambda x, d=0: f"{100 * x:.{d}f}%"                                                      # noqa: E731
    b, sw, at, bl = r["balmer"], r["saha"]["switches"], r["saha"]["atoms"], r["blind"]["blind"]
    q, g, bp, br = r["quasar_lines"], r["gas"], r["bpt"], r["break"]
    fall, fog, who = r["saha"]["hbeta_fall_to_20000"], r["saha"]["fog_over_sun"], r["blind"]["verdicts"]
    high = r["saha"]["hbeta_maximum"]
    sun, ten = "the Sun's fog", {8: "eight", 9: "nine", 10: "ten", 11: "eleven"}
    rare = {t: float(f"{1 / at[t]['level_2_at_surface_temperature']:.2g}") for t in ("5777", "9000")}
    ew = lambda line, how, t: sw[f"{line} | {how}"][sw["teff"].index(t)]                         # noqa: E731
    sh = lambda k: f"{s(q['shifts'][k]['median'])} \u00b1 {n(q['shifts'][k]['err'])} km/s"       # noqa: E731
    pm = lambda d: f"{s(d['dv_median'], 1)} \u00b1 {n(d['dv_half_width'], 1)} km/s"              # noqa: E731
    in_ = r["interstellar"]
    look, ly, off = b["look_alikes"], q["lya_civ_trend"], r["blind"]["off_the_list"]
    top = b["lines"]["Hbeta"]
    k6 = bp["kewley06_scheme"]
    k6o = bp["kewley06_with_oi"]
    five = ("star-forming", "composite", "Seyfert", "LINER", "ambiguous")
    quotes = {
        "stars": [
            f"{n(r['library']['n_spectra'])} spectra of the MaStar library",
            f"alone explains {p(r['payne']['all']['T'])} of the differences between their lines, the metal content alone {p(r['payne']['all']['[Fe/H] alone'])}",
            f"H\u03b2 removes {n(top['ew'], 1)} \u00c5 at its maximum",
            f"{n(round(top['teff'], -1))} K ({n(round(top['lo'], -1))}\u2013{n(round(top['hi'], -1))})",
            "{}, {}, {} and {} K".format(*(n(round(x, -1)) for x in sorted(m["teff"] for m in b["methods"].values()))),
            f"{look['horizontal_branch']} of {look['n']} stars were not on the main sequence",
            f"({n(look['Hbeta_horizontal_branch'], 1)} instead of {n(look['Hbeta_main_sequence'], 1)} \u00c5)",
            f"typically {n(look['latitude_horizontal_branch'])}\u00b0 from the plane of the Milky Way, against {n(look['latitude_main_sequence'])}\u00b0",
            f"gives them {n(round(r['o_stars']['catalogue_teff'][0], -2))}\u2013{n(round(r['o_stars']['catalogue_teff'][1], -2))} K",
            f"or {n(np.floor(r['o_stars']['type_teff'][0] / 100 + 0.5) * 100)}\u2013{n(r['o_stars']['type_teff'][1])} K",
            f"Among {r['payne']['all']['n']} stars",
            f"together with surface gravity {p(r['payne']['all']['T + log g + [Fe/H]'])}",
            f"({p(r['payne']['FG']['[Fe/H] alone'])}) than what is left of temperature ({p(r['payne']['FG']['T'])})",
            f"from {n(r['recipe']['-0.1..0.15']['Hbeta'], 1)} to {n(r['recipe']['-2.2..-1.8']['Hbeta'], 1)} \u00c5",
            f"from {n(in_['Na D']['ew_low_dust'], 2)} to {n(in_['Na D']['ew_high_dust'], 2)} \u00c5",
            f"from nothing to {n(in_['DIB 4430']['ew_high_dust'], 2)} \u00c5",
            f"(rank correlation {n(in_['Na D']['rho_teff'], 2)})",
            f"slope is {n(in_['slope'], 2)} ({n(in_['slope_fast'], 2)} for the {in_['n_fast']} fastest",
            f"the correlation {n(in_['corr'], 2)}", f"the slope is {n(in_['control']['slope'], 2)}",
            f"| H\u03b4 strength, {r['ew_check']['n']} stars (SEGUE) | {s(r['ew_check']['median_diff'], 2)} \u00b1 {n(r['ew_check']['half_width'], 2)} \u00c5 |",
        ] + [f"| {n(v['Ca II K'], 1)}{' \u00c5' if k == '-0.1..0.15' else ''} | {n(v['Mg b'], 2)} | {n(v['Fe 5270'], 2)} | {n(v['Hdelta'], 1)} |"
             for k, v in r["recipe"].items()],
        "model": [
            f"| {n(ew('Hbeta', 'full', 5777), 1)} \u00c5 | {n(ew('Hbeta', 'no excitation', 5777), 1)} if",
            f"| {n(ew('Hbeta', 'full', 11_000), 1)} \u00c5 | {n(ew('Hbeta', 'no hydrogen fog', 11_000))} without",
            f"| {n(ew('Hbeta', 'full', 20_000), 1)} \u00c5 | {n(ew('Hbeta', 'never ionised', 20_000), 1)} if",
            f"| {n(ew('Ca II K', 'full', 8500), 1)} \u00c5 | {n(ew('Ca II K', sun, 8500), 1)} with",
            f"| {n(ew('Na D', 'full', 5777), 1)} \u00c5 | {n(ew('Na D', 'never ionised', 5777))} if",
            f"| {n(ew('Mg b', 'full', 5777), 1)} \u00c5 | {n(ew('Mg b', 'never ionised', 5777))} if",
            f"| {n(ew('He I 4471', 'full', 20_000), 1)} \u00c5 | {n(ew('He I 4471', 'never ionised', 20_000), 1)} if",
            f"| {n(ew('He II 4542', 'full', 40_000), 1)} \u00c5 | {n(ew('He II 4542', 'never ionised', 40_000), 1)} if",
            f"in {rare['5777'] / 1e6:.0f} million",
            f"one in {n(rare['9000'])}",
            f"by {p(ew('Hbeta', 'never ionised', 20_000) / ew('Hbeta', 'full', 20_000) - 1)} at 20,000 K",
            f"it is {n(fog['9000'])} times thicker", f"at 11,000 K {n(fog['11000'])} times",
            f"growing to {n(round(high[sun]['teff'], -2))} K and get {n(high[sun]['ew'] / high['full']['ew'], 1)} times as strong",
            f"H\u03b2 stays {p(r['saha']['hbeta_too_weak_by'])} weaker than in real stars",
            f"weakens by a factor of {n(fall['full'], 1)}", f"a factor of {n(fall['both'], 1)} remains",
            f"About {p(r['saha']['calcium_fade']['share_of_the_fog'])} of its fading",
        ],
        "redshifts": [
            f"Of {n(bl['good'])} spectra read blind, we got {n(bl['right'])} right ({p(bl['right_fraction'], 1)})",
            f"In {who['we']} of the other {bl['good'] - bl['right']} the mistake is ours",
            f"| Galaxies | {n(bl['GALAXY']['n'])} | {n(bl['GALAXY']['n'] - bl['GALAXY']['wrong'])} | {pm(bl['GALAXY'])}",
            f"| Stars | {bl['STAR']['n']} | {bl['STAR']['n'] - bl['STAR']['wrong']} | {pm(bl['STAR'])}",
            f"| Quasars | {bl['QSO']['n']} | {bl['QSO']['n'] - bl['QSO']['wrong']} | {s(bl['QSO']['dv_median'])} \u00b1 {n(bl['QSO']['dv_half_width'])} km/s",
            f"On {n(r['blind_quasars']['n'])} separate quasars",
            f"gets {p(r['blind_quasars']['right_fraction'], 1)} right",
            f"right for {r['third_opinion']['all']['sdss_right']} of them, we for {r['third_opinion']['all']['ours_right']}",
            f"{r['blind']['galaxies_named_quasar']['n']} galaxies at the right redshift were called quasars",
            f"Of {bl['sky']} fibres that looked at empty sky",
            f"{ten.get(off['better_elsewhere'])} of the {off['n']} disagreements",
        ],
        "quasar lines": [f"\u2212 {b_} | {sh(k)}" for k, b_ in (("Hbeta - [O III]", "[O III]"), ("Mg II - [O III]", "[O III]"), ("C III] - Mg II", "Mg II"),
                                                               ("C IV - Mg II", "Mg II"), ("Lya - Mg II", "Mg II"))] + [
            f"fitted as well, {n(q['ciii_unblended']['median'])} \u00b1 {n(q['ciii_unblended']['err'])}",
            f"{n(q['civ_trend']['slope'])} \u00b1 {n(q['civ_trend']['slope_err'])} km/s for each factor of ten",
            f"from {n(round(ly['below_z_2.3'], -1))} km/s below redshift 2.3 to {n(round(ly['above_z_3.5'], -1))} km/s above 3.5",
            f"adds {n(round(ly['per_dex_L'], -1))} \u00b1 {n(round(ly['per_dex_L_err'], -1))} km/s, one unit of redshift only {n(round(ly['per_unit_z'], -1))} \u00b1 {n(round(ly['per_unit_z_err'], -1))}",
            f"Adding up {n(r['milky_way_gas']['Ca II K']['n'])} quasars at zero redshift, the calcium of the Milky Way absorbs "
            f"{n(r['milky_way_gas']['Ca II K']['ew'], 3)} \u00b1 {n(r['milky_way_gas']['Ca II K']['err'], 3)} \u00c5",
            f"({n(r['milky_way_gas']['Na D2']['ew_low_dust'] + 1e-9, 2)} \u2192 {n(r['milky_way_gas']['Na D2']['ew_high_dust'], 2)} \u00c5 for the D2 line)",
        ],
        "galaxies": [
            f"For {n(g['hidden_hbeta']['n'])} galaxies", f"only {p(g['hidden_hbeta']['median_fraction_seen'])} of the line sticks out",
            f"in {p(g['hidden_hbeta']['looks_like_absorption'])} nothing sticks out",
            f"puts {p(g['bpt_shift']['above_naive'])} of the galaxies above the curve where black holes begin. Done properly it is {p(g['bpt_shift']['above_correct'])}",
            f"goes from {p(g['bpt_shift']['above_correct'])} to {p(g['bpt_shift']['above_hbeta_plus_0.35'])}",
            f"{p(bp['raw_errors']['lines_fraction'], 1)} of {n(bp['n_sample'])}", f"above the dashed curve | {p(bp['raw_errors']['agn_side'], 1)}",
            f"per volume | {p(bp['mass']['agn_of_lines_above_11'])}", f"in {p(bp['raw_errors']['liner_weak'])} of ours the H\u03b1 line is so weak",
            f"only {p(bp['scaled_errors']['lines_fraction'], 1)} have a class",
            "| {} / {} / {} / {}% | |".format(*(n(100 * bp["raw_errors"][k]) for k in five[:4])),
            "| {} / {} / {} / {} / {}% | 75".format(*(n(100 * k6[k]) for k in five)), "we get {} / {} / {} / {} / {}%".format(*(n(100 * k6o[k]) for k in five)),
            f"{g['classes']['star-forming']} star-forming galaxies, {g['classes']['composite']} composites, {g['classes']['Seyfert']} Seyferts, "
            f"{g['classes']['LINER']} LINERs and {g['classes']['no gas']} without gas lines",
            f"It is {n(br['stars']['20000'], 2)} in a 20,000 K star, {n(br['stars']['5800'], 2)} in one like the Sun and {n(br['stars']['4500'], 1)} at 4,500 K",
            f"reaches 1.5 after {n(br['age_at_1.5_Gyr'], 1)} billion years",
            f"shows {n(br['d4000_at_10_Gyr']['0.0'], 2)} with the Sun's metals and only {n(br['d4000_at_10_Gyr']['-1.0'], 2)} with a tenth",
            f"In {n(br['n'])} galaxies the break follows the colour closely (rank correlation {n(br['rho_colour'], 2)})",
            f"break, {n(g['d4000']['n'])} galaxies (MPA-JHU) | {n(g['d4000']['median'], 3)} \u00b1 {n(g['d4000']['half_width'], 3)}",
            f"{n(g['nii_halpha']['n'])} galaxies (MPA-JHU) | {s(g['nii_halpha']['median'], 3)} \u00b1 {n(g['nii_halpha']['half_width'], 3)} dex",
            f"{g['oiii_hbeta']['n']} galaxies (MPA-JHU) | {s(g['oiii_hbeta']['median'], 3)} \u00b1 {n(g['oiii_hbeta']['half_width'], 3)} dex",
            f"{n(g['sigma']['n'])} galaxies (MPA-JHU) | {s(g['sigma']['median'], 1)} \u00b1 {n(g['sigma']['half_width'], 1)} km/s",
        ],
    }
    for name, parts in quotes.items():
        lost = [x for x in parts if x not in text]
        check_true(f"{name}: {len(parts)} passages", not lost, "missing: " + " || ".join(lost) if lost else "")


def main(argv=None) -> int:
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    for f in (test_wavelengths, test_atoms, test_opacity, test_atmosphere, test_profiles, test_equivalent_width, test_dust, test_solver,
              test_fitter, test_fakes, test_gas, test_recombination, test_classes, test_quasar_peak, test_distances, test_colour, test_files,
              test_regressions, test_page, test_readme):
        f()
    n_fail = sum(not ok for _, ok, _ in RESULTS)
    print(f"\n{len(RESULTS) - n_fail}/{len(RESULTS)} checks passed")
    for label, ok, how in RESULTS:
        if not ok:
            print(f"  FAILED: {label} ({how})")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
