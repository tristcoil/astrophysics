"""Self-checks of I13's physics and machinery against answers known independently.

    python test_physics.py      # ~20 s; offline once data/ is filled

No test framework (the shared venv has no pytest): each check prints ok/FAIL with
the value, what it is compared with and how far off it is; the exit code is 1 if
anything failed. The references are things this project does not compute
itself: astropy's constants and units, exact Jeans solutions (the Plummer
sphere; power-law tracers round a point mass, with anisotropy), scipy's
quadrature and distributions, closed-form minimum masses for made-up stars.
The last group pins down traps found while building the project (catalogue
placeholder rows, how H24 quote their errors, the pixel frame), so they
cannot come back.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as cfg  # noqa: E402

RESULTS: list[tuple[str, bool, str]] = []


def check(label: str, got: float, expected: float, tol: float, unit: str = "", *,
          absolute: bool = False) -> bool:
    """``got`` within ``tol`` of ``expected`` (fractional unless ``absolute``)."""
    got = float(got)
    err = abs(got - expected) if absolute or expected == 0 else abs(got - expected) / abs(expected)
    ok = bool(err <= tol)
    how = f"|diff| {err:.2g}" if absolute or expected == 0 else f"{err * 100:.3g}% off"
    RESULTS.append((label, ok, how))
    print(f"  [{'ok  ' if ok else 'FAIL'}] {label:<62} {got:>11.5g} vs {expected:>10.5g} "
          f"{unit:<5} ({how})")
    return ok


def check_true(label: str, condition: bool, detail: str = "") -> bool:
    ok = bool(condition)
    RESULTS.append((label, ok, detail))
    print(f"  [{'ok  ' if ok else 'FAIL'}] {label}" + (f"  ({detail})" if detail else ""))
    return ok


# --- 1. units and constants --------------------------------------------------------------------

def test_units():
    print("Units and constants against astropy")
    import astropy.constants as const
    import astropy.units as u
    check("K: 1 AU/yr in km/s", cfg.KMS_PER_MASYR_KPC, (1 * u.AU / u.yr).to(u.km / u.s).value, 1e-9,
          "km/s")
    check("G in pc (km/s)^2 / Msun", cfg.G_PC,
          (const.G * u.M_sun / u.pc).to(u.km ** 2 / u.s ** 2).value, 1e-6)
    check("1 pc / (km/s) in years", cfg.PC_KM / cfg.YR_S, (1 * u.pc / (u.km / u.s)).to(u.yr).value,
          1e-9, "yr")
    import faststars
    check("fast-star cut: 62 km/s at 5.43 kpc (H24: 2.4 mas/yr)", faststars.mu_cut(), 2.4086, 1e-4,
          "mas/yr")
    check("PM distance constant 1000/K (oMEGACat VI prints 210.51)", 1000 / cfg.KMS_PER_MASYR_KPC,
          210.9495, 1e-5, "pc")


# --- 2. Jeans projections ------------------------------------------------------------------

def test_jeans():
    print("\nJeans equation and projections against exact solutions")
    import jeans as J
    from scipy.special import gamma as Gf

    # isotropic Plummer sphere: sigma_p^2(R) = 3 pi G M / (64 sqrt(R^2 + a^2))
    a = 40.0
    nu = (1 + J.R_GRID ** 2 / a ** 2) ** -2.5
    P = [J.nu_sigma_r2(J.plummer_fraction(a), 0.0, nu)]
    R = np.array([0.5, 5.0, 40.0, 120.0, 400.0])
    sig, S = J.project(R, P, 0.0, nu)
    exact = 3 * np.pi * J.G / (64 * np.hypot(R * J.PC_PER_ARCSEC_REF, a * J.PC_PER_ARCSEC_REF))
    worst = float(np.max(np.abs(S[0, 0] / sig / exact - 1)))
    check("Plummer sphere, LOS dispersion (worst of 5 radii)", 1 + worst, 1.0, 3e-4)
    check("isotropic: PM-radial = PM-tangential = LOS", 1 + float(np.max(np.abs(S[0, 1:] / S[0, 0] - 1))),
          1.0, 1e-12)
    # power-law tracer nu ~ r^-g round a point mass, constant beta (closed form in Gamma functions)
    I = lambda n: np.sqrt(np.pi) / 2 * Gf(n / 2) / Gf((n + 1) / 2)
    g = 2.5
    nu2 = J.R_GRID ** -g * np.exp(-(J.R_GRID / 8000.0) ** 2)
    R = np.array([0.01, 0.1, 1.0])
    for b in (0.3, -0.4):
        P = [J.nu_sigma_r2(np.ones_like(J.R_GRID), b, nu2)]
        sig, S = J.project(R, P, b, nu2)
        C = J.G / (1 + g - 2 * b) / (R * J.PC_PER_ARCSEC_REF)
        ref = (C * (I(g) - b * I(g + 2)) / I(g - 1), C * ((1 - b) * I(g) + b * I(g + 2)) / I(g - 1),
               C * (1 - b) * I(g) / I(g - 1))
        for j, lab in enumerate(("LOS", "PM-radial", "PM-tangential")):
            check(f"point mass, beta = {b:+.1f}: {lab} (worst of 3 radii)",
                  1 + float(np.max(np.abs(S[0, j] / sig / ref[j] - 1))), 1.0, 3e-4)
    # sigma_r^2 = GM / ((1 + g - 2 beta) r) in 3D
    b = 0.3
    p = J.nu_sigma_r2(np.ones_like(J.R_GRID), b, nu2)
    r = 0.1
    check("point mass, beta = +0.3: 3D sigma_r^2 at r = 0.1\"",
          np.interp(r, J.R_GRID, p / nu2), J.G / ((1 + g - 2 * b) * r * J.PC_PER_ARCSEC_REF), 3e-4)
    # a narrow bin is the value at its centre
    nu3 = J.nu(J.R_GRID)
    P = [J.nu_sigma_r2(J.light_fraction(), 0.1, nu3)]
    B = J.binned([30.0], [30.3], P, 0.1, nu3)
    sig, S = J.project([30.15], P, 0.1, nu3)
    check("binned sigma^2 of a 0.3\"-wide bin = sigma^2 at its centre", B[0, 0, 0], S[0, 0, 0] / sig[0],
          2e-4)
    # escape speed of the alpha-beta-gamma cluster against scipy quadrature
    from scipy.integrate import quad
    p = J.BH25_PROFILE
    rs = J.RS_ARCSEC
    nu_f = lambda r: (r / rs) ** -p["gamma"] * (1 + (r / rs) ** p["alpha"]) ** ((p["gamma"] - p["beta"]) / p["alpha"])
    Lr = lambda r: quad(lambda x: 4 * np.pi * x * x * nu_f(x), 0, r, limit=200)[0]
    ltot = Lr(1e6)
    # Phi(0) = -G int_0^inf M(r)/r^2 dr, in log r
    integ = quad(lambda t: Lr(math.exp(t)) / ltot / math.exp(t), math.log(1e-3), math.log(1e6), limit=400)[0]
    d, m = 5.43, 3.5e6
    v_ref = math.sqrt(2 * cfg.G_PC * m * integ / (d * 1e3 / 206264.80624709636))
    check("escape speed from the centre (3.5e6 Msun, 5.43 kpc) vs scipy.quad",
          J.escape_velocity(d, m), v_ref, 1e-3, "km/s")


# --- 3. minimum masses -------------------------------------------------------------------

def test_minmass():
    print("\nMinimum black-hole mass (the cone construction)")
    import alternatives as A
    import minmass
    # two stars with the same proper motion, 1" apart: the minimax point is midway
    mu = 4.0                                            # mas/yr
    stars = {"P": dict(xi=-0.5, eta=0.0, mu=mu), "Q": dict(xi=0.5, eta=0.0, mu=mu)}
    v = cfg.KMS_PER_MASYR_KPC * mu * cfg.DIST_KPC
    half = 0.5 * cfg.DIST_KPC * 1e3 / 206264.80624709636
    res = minmass.minimum(stars)
    check("two equal stars: M_min = (v^2 - v_esc^2) (D/2) / 2G", res["mass"],
          (v * v - 62.0 ** 2) * half / (2 * cfg.G_PC), 1e-5, "Msun")
    check("   ... found midway between them", abs(res["xi"]) + abs(res["eta"]), 0.0, 1e-4, "\"",
          absolute=True)
    # the dark-cluster version reduces to it when the cluster shrinks to a point
    r0 = A.required_mass(stars, 1e-7)
    check("Plummer scale -> 0 gives the point-mass answer", r0["mass"], res["mass"], 1e-5, "Msun")
    big = A.required_mass(stars, 0.1)
    check("Plummer scale 0.1 pc: (v^2 - v_esc^2) sqrt((D/2)^2 + a^2) / 2G", big["mass"],
          (v * v - 62.0 ** 2) * math.hypot(half, 0.1) / (2 * cfg.G_PC), 1e-5, "Msun")
    # a companion: P = 2 pi G M / v^3 -- H24: periods < 10 yr for companions < 100 Msun
    import literature as lit
    comp = A.companion({k: None for k in "ACDEF"})
    p_max = max(c["period_100msun_yr"] for c in comp.values())
    check_true("H24: a 100 Msun companion means periods < 10 yr for all five stars", p_max < 10,
               f"longest {p_max:.1f} yr")
    v = lit.H24_TABLE["F"]["v2d"]
    check("companion of star F with P = 20 yr: v^3 P / 2 pi G", comp["F"]["m_period_20yr"],
          v ** 3 * 20 / (cfg.PC_KM / cfg.YR_S) / (2 * math.pi * cfg.G_PC), 1e-9, "Msun")


# --- 4. statistics and timescales ----------------------------------------------------------

def test_statistics():
    print("\nStatistics and timescales")
    import alternatives as A
    import dispersion
    import faststars
    lam = 0.072
    exact = 1 - sum(math.exp(-lam) * lam ** k / math.factorial(k) for k in range(5))
    check("P(>= 5 | 0.072): Poisson tail vs the series", faststars.poisson_tail(5, lam), exact, 1e-6)
    from scipy import stats
    check("Maxwellian fraction above twice the RMS speed (B&T: 0.0074)", A.maxwell_tail(),
          stats.maxwell.sf(2 * math.sqrt(3)), 1e-10)
    check("   ... so evaporation takes ~136 relaxation times", 1 / A.maxwell_tail(), 136.0, 0.01)
    # Spitzer's half-mass relaxation time, evaluated with astropy units
    import astropy.constants as const
    import astropy.units as u
    n, m, rh = 1e4, 10.0, 0.05
    t_ref = (0.138 * math.sqrt(n) * (rh * u.pc) ** 1.5
             / (np.sqrt(m * u.M_sun * const.G) * math.log(0.11 * n))).to(u.yr).value
    check("Spitzer t_rh (1e5 Msun of 10 Msun black holes, r_h 0.05 pc)",
          A.relaxation_time(n * m, m, rh), t_ref, 1e-5, "yr")
    # the Pryor-Meylan dispersion with heteroscedastic errors
    rng = np.random.default_rng(1)
    e = rng.uniform(0.05, 0.4, 40_000)
    v = rng.normal(0.3, 0.7, e.size) + rng.normal(0, 1, e.size) * e
    s = dispersion._sigma_posterior([v], [e], np.linspace(0.4, 1.0, 1500))
    check("dispersion of 40,000 fake stars (true 0.7, errors 0.05-0.4)", s[0], 0.7, 0.01)
    # the Kepler prior: a cusp rho ~ r^-gamma has dN/dP ~ P^((3 - 2 gamma)/3)
    import kepler
    for gam in (1.0, 1.5, 1.75):
        a = rng.uniform(0, 1, 400_000) ** (1 / (3 - gam))       # dN/da ~ a^(2 - gamma)
        per = a ** 1.5
        h, edges = np.histogram(np.log(per), bins=30, range=(np.log(0.01), np.log(0.9)))
        x = 0.5 * (edges[1:] + edges[:-1])
        slope = np.polyfit(x, np.log(h), 1)[0] - 1                # dN/dlnP = P dN/dP
        check(f"Kepler prior power for gamma = {gam} (Monte Carlo)", slope, kepler.gamma_to_npow(gam),
              0.02, "", absolute=True)
    # the per-star integral: the Gauss-Legendre path of the other priors must give the
    # analytic baseline, also for E and F, whose MUSE likelihood is only a few km/s wide
    q, fine = kepler.quadrature(), kepler.quadrature(n_z=192, n_samp=160, n_gl=48)
    grid = ([3e4, 4.5e4, 7e4], [0.1842], [-0.3, 0.05, 0.4, 0.05], [0.44, 0.44, 0.44, 0.9])
    worst, same, spread = 0.0, True, 0.0
    for k in "ACDEF":
        st = kepler.star_data(k)
        a = kepler.evaluate(*grid, st, kepler.prior_setup(), q, stop_early=False)
        b = kepler.evaluate(*grid, st, kepler.prior_setup(n_pow=1e-9), q, stop_early=False)
        fin = np.isfinite(a)
        same &= bool(np.array_equal(fin, np.isfinite(b)))
        worst = max(worst, float(np.max(np.abs(a[fin] - b[fin]))))
        if k in "EF":                     # radial orbits, quadrature 4x finer
            c = kepler.evaluate(*grid, st, kepler.prior_setup(beta=0.3), q, stop_early=False)
            d = kepler.evaluate(*grid, st, kepler.prior_setup(beta=0.3), fine, stop_early=False)
            spread = max(spread, float(np.max(np.abs(c - d)[np.isfinite(c)])))
    check("Kepler integral: numerical path = analytic one (log I, 5 stars)", worst, 0.0, 1e-6, "",
          absolute=True)
    check_true("   ... and both exclude the same grid points", same)
    check("   ... beta = +0.3, E and F: 4x finer quadrature changes log I by", spread, 0.0, 0.01, "",
          absolute=True)


# --- 5. the catalogue traps ---------------------------------------------------------------

def test_catalogue():
    print("\nCatalogue traps (needs data/)")
    import catalog
    import faststars
    import literature as lit
    cat = catalog.load()
    ids = np.asarray(cat["id"])
    check("row number is the ID (photometry)", int(np.sum(ids != np.arange(ids.size))), 0, 0, "",
          absolute=True)
    empty = ~np.isfinite(np.asarray(cat["pmra"])) & ~np.isfinite(np.asarray(cat["ra"]))
    check("empty astrometry placeholder rows", int(empty.sum()), 7739, 0, "", absolute=True)
    check_true("row 999999 is a real star, not a placeholder",
               bool(np.isfinite(cat["ra"][999999]) and np.isfinite(cat["pmra"][999999])))
    within = np.isfinite(np.asarray(cat["pmra"])) & (np.asarray(cat["r"]) < 90.0)
    check("stars with PMs within 90\" of the centre (H24: 241,133)", int(within.sum()), 241_133, 0, "",
          absolute=True)
    check("   ... after the quality and CMD cuts (H24: 157,320)", int(faststars.sample(cat).sum()),
          157_320, 0.002)
    mu, emu = catalog.pm_total(cat)[:2]
    for k in "AF":
        i = lit.H24_TABLE[k]["id"]
        check(f"star {k}: catalogue PM error x sqrt(chi2) = H24's quoted error", emu[i],
              lit.H24_TABLE[k]["pmtot_err"], 0.06, "mas/yr")
    # pixel frame: x grows to the west, 0.04"/pix, (15000, 15000) at the AvdM10 centre
    worst = 0.0
    for k in "ABCDEFG":
        i = lit.H24_TABLE[k]["id"]
        xi, eta = catalog.tangent_offsets(cat["ra"][i], cat["dec"][i], cfg.RA0, cfg.DEC0)
        worst = max(worst, math.hypot(xi - cat["xi"][i], eta - cat["eta"][i]))
    check_true("pixel-frame and RA/Dec offsets agree for the seven fast stars", worst < 0.01,
               f"worst {worst * 1e3:.2f} mas")


def main(argv=None) -> int:
    test_units()
    test_jeans()
    test_minmass()
    test_statistics()
    if (cfg.DERIVED_DIR / "catalog").exists():
        test_catalogue()
    else:
        print("\n(catalogue checks skipped: run fetch_data.py and catalog.py first)")
    n_fail = sum(not ok for _, ok, _ in RESULTS)
    print(f"\n{len(RESULTS) - n_fail}/{len(RESULTS)} checks passed")
    for label, ok, how in RESULTS:
        if not ok:
            print(f"  FAILED: {label} ({how})")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
