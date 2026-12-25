"""Self-checks of B9's physics and machinery against answers known independently.

    python test_physics.py      # about a minute; offline once data/ is filled

No test framework (the shared venv has no pytest): each check prints ok/FAIL with the value, what
it is compared with and how far off it is; the exit code is 1 if anything failed. The references
are things this project does not compute itself: astropy's constants, scipy's quadrature, the area
of two overlapping circles, Sterne's textbook formula, Mercury's 43 arcseconds, the N-body code
REBOUND, the published masses that follow from published velocities, and made-up stars whose
true values we know. The last group pins down traps found while building the project, so
they cannot come back.
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as cfg  # noqa: E402  before numpy: it sets one BLAS thread per process
import numpy as np  # noqa: E402

RESULTS: list[tuple[str, bool, str]] = []


def check(label: str, got: float, expected: float, tol: float, unit: str = "", *,
          absolute: bool = False) -> bool:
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


# --- 1. constants --------------------------------------------------------------------------------

def test_constants():
    print("Constants against astropy")
    import astropy.constants as const
    import astropy.units as u
    import triple as T
    check("GM of the Sun", cfg.GM_SUN, (const.GM_sun).to(u.m ** 3 / u.s ** 2).value, 1e-6)
    check("radius of the Sun", cfg.R_SUN, const.R_sun.to(u.m).value, 1e-9, "m")
    check("luminosity of the Sun = 4 pi R^2 sigma T^4", 4 * math.pi * cfg.R_SUN ** 2 * const.sigma_sb.value
          * cfg.TEFF_SUN ** 4, cfg.L_SUN, 1e-3, "W")
    check("log g of the Sun", cfg.LOGG_SUN, math.log10(cfg.GM_SUN / cfg.R_SUN ** 2 * 100), 1e-5)
    check("Gauss's constant squared (AU^3/day^2 per solar mass)", T.GM, 0.01720209895 ** 2, 1e-6)
    check("1 AU/day in km/s", T.KMS, (1 * u.AU / u.day).to(u.km / u.s).value, 1e-9, "km/s")


# --- 2. the light that disappears --------------------------------------------------------------------

def lens(z, p):
    """Area shared by a circle of radius 1 and one of radius p at distance z, over pi."""
    a = math.acos((z * z + 1 - p * p) / (2 * z))
    b = math.acos((z * z + p * p - 1) / (2 * z * p))
    return (a - math.sin(2 * a) / 2 + p * p * (b - math.sin(2 * b) / 2)) / math.pi


def hidden_by_brute_force(z, p, light):
    """Light of a limb-darkened disc behind a dark one, integrated over x and y on the sky."""
    from scipy.integrate import quad

    I = lambda x, y: light(math.sqrt(max(0.0, 1 - x * x - y * y)))
    top = lambda x: math.sqrt(max(0.0, min(1 - x * x, p * p - (x - z) ** 2)))
    column = lambda x: 2 * quad(lambda t: I(x, top(x) * math.sin(t)) * top(x) * math.cos(t), 0, math.pi / 2,
                                epsabs=1e-11)[0]
    # x runs over the overlap; the substitution removes the square roots at both ends
    lo, hi = max(-1.0, z - p), min(1.0, z + p)
    x = lambda t: 0.5 * (hi + lo) - 0.5 * (hi - lo) * math.cos(t)
    kink = [math.acos(max(-1, min(1, (0.5 * (hi + lo) - (z * z + 1 - p * p) / (2 * z)) / (0.5 * (hi - lo)))))]
    part = quad(lambda t: column(x(t)) * 0.5 * (hi - lo) * math.sin(t), 0, math.pi, points=kink, epsabs=1e-10,
                limit=200)[0]
    whole = quad(lambda r: 2 * math.pi * r * light(math.sqrt(1 - r * r)), 0, 1)[0]
    return part / whole


def test_eclipse_light():
    print("\nEclipse light: rings against exact areas and brute force")
    import eclipse as ec
    worst = 0.0
    for z, p in ((0.3, 0.8), (0.9, 1.63), (1.2, 0.61), (0.02, 0.999), (1.9, 1.0)):
        worst = max(worst, abs(ec.lost_fraction(z, p, ec.QUADRATIC, 0.0, 0.0) - lens(z, p)))
    check("uniform discs against the area of overlapping circles (worst)", worst, 0.0, 1e-9, absolute=True)
    quadratic = lambda m: 1 - 0.3 * (1 - m) - 0.25 * (1 - m) ** 2
    power2 = lambda m: 1 - 0.62 * (1 - m ** 0.71)
    for name, law, a, b, f in (("quadratic law", ec.QUADRATIC, 0.3, 0.25, quadratic), ("power-2 law", ec.POWER2, 0.62, 0.71, power2)):
        worst = max(abs(ec.lost_fraction(z, p, law, a, b) - hidden_by_brute_force(z, p, f))
                    for z, p in ((0.7, 1.63), (1.1, 0.61), (0.4, 0.75)))
        check(f"{name}: against a sum over the sky plane (worst of 3)", worst, 0.0, 2e-7, absolute=True)
    check("star completely behind a larger one: all its light is gone", ec.lost_fraction(0.5, 1.6, ec.POWER2, .62, .71), 1.0, 0)
    check("discs that just touch: none is", ec.lost_fraction(2.6, 1.6, ec.POWER2, .62, .71), 0.0, 0)
    c, al = ec.h1h2_to_power2(0.8, 0.4)
    check("Maxted's h1 = brightness at mu = 1/2", ec.intensity(0.5, ec.POWER2, c, al), 0.8, 1e-12)
    check("Maxted's h2 = h1 - brightness of the edge", 0.8 - ec.intensity(0.0, ec.POWER2, c, al), 0.4, 1e-12)


# --- 3. orbits ------------------------------------------------------------------------------------------

def test_orbits():
    print("\nOrbits, clocks and masses")
    import astropy.constants as const
    import astropy.units as u
    import eclipse as ec
    import literature as lit
    import triple as T
    worst = max(abs((E := ec.kepler(M, e)) - e * math.sin(E) - math.remainder(M, 2 * math.pi))
                for e in (0.0, 0.187, 0.79, 0.97) for M in np.linspace(-3.1, 3.1, 41))
    check("Kepler's equation solved (worst residual)", worst, 0.0, 1e-13, "rad", absolute=True)
    # a 3-D orbit from an independent routine: velocities, middles of the eclipses
    P, e, w, inc = 24.5924, 0.187, math.radians(110.4), math.radians(88.36)
    M1, M2 = 1.1942, 1.2445
    a = (T.GM * (M1 + M2) * (P / (2 * math.pi)) ** 2) ** (1 / 3)
    t = np.linspace(0, P, 200001)
    M = 2 * math.pi * t / P
    st = np.array([T._kepler_state(a, e, inc, 0.0, w, m, T.GM * (M1 + M2)) for m in M[::1000]])
    K = 2 * math.pi * a * math.sin(inc) / P / math.sqrt(1 - e * e) * T.KMS
    v1, v2 = ec.radial_velocity(t[::1000], 0.0, P, e, w, K * M2 / (M1 + M2), K * M1 / (M1 + M2), 0.0, 0.0)
    check("velocities = motion of the 3-D orbit along the line of sight (worst)",
          np.max(np.abs(v1 - st[:, 1, 2] * T.KMS * M2 / (M1 + M2))), 0.0, 1e-9, "km/s", absolute=True)
    m = ec.masses_radii(P, K * M2 / (M1 + M2), K * M1 / (M1 + M2), e, inc)
    check("masses -> velocities -> masses: star 1", m["M1"], M1, 1e-12, "Msun")
    check("   ... star 2", m["M2"], M2, 1e-12, "Msun")
    n = np.array([T._kepler_state(a, e, inc, 0.0, w, m, T.GM * (M1 + M2))[0] for m in M[::20]])
    sep, tt, mids = np.hypot(n[:, 0], n[:, 1]), t[::20], []
    for i in range(1, sep.size - 1):                       # both minima of the distance on the sky
        if sep[i] < sep[i - 1] and sep[i] <= sep[i + 1] and sep[i] < 0.06 * a:
            p = np.polyfit(tt[i - 3:i + 4] - tt[i], sep[i - 3:i + 4] ** 2, 4)
            r = np.roots(np.polyder(p))
            r = r[np.abs(r.imag) < 1e-9].real
            mids.append((tt[i] + r[np.argmin(np.abs(r))], n[i, 2] > 0))
    prim = next(x for x, behind in mids if behind)
    seco = next(x for x, behind in mids if not behind)
    check("primary to secondary: search along the 3-D orbit", ec.eclipse_interval(P, e, w, inc), (seco - prim) % P, 2e-8, "days")
    check("   ... edge-on: Sterne's textbook formula", ec.eclipse_interval(P, e, w, math.pi / 2), ec.sterne_interval(P, e, w), 1e-10, "days")
    # light travel: a planet 0.031 AU from its star is seen 2a/c late when it is behind it
    a_au, Pp = 0.0313, 2.2186
    Kp = 2 * math.pi * a_au * T.KMS / Pp
    ltt = ec.light_time_angle(0.0, Kp, 0.0, math.pi / 2)
    late = (ec.eclipse_interval(Pp, 0.0, 0.0, math.pi / 2, ltt) - Pp / 2) * 86400
    check("a planet hidden by its star is seen late by 2a/c", late, (2 * a_au * u.AU / const.c).to(u.s).value, 1e-5, "s")
    # Einstein: Mercury (the Sun as star 1, at rest)
    Pm, am, em = 87.9691, 0.38709893, 0.20563
    Km = 2 * math.pi * am * T.KMS / Pm / math.sqrt(1 - em * em)
    per_century = math.degrees(ec.relativistic_precession(Pm, 0.0, Km, em, math.pi / 2)) * 3600 * 36525 / Pm
    check("Mercury's perihelion", per_century, 42.98, 1e-3, "arcsec")
    # the literature's own inputs must give the literature's masses and radii
    q = lit.MAXTED20
    m = ec.masses_radii(lit.MAXTED26["period"][0], q["K1"][0], q["K2"][0], math.hypot(q["ecosw"][0], q["esinw"][0]),
                        math.radians(q["inc"][0]), q["r1"][0], q["r2"][0])
    for k in ("M1", "M2", "R1", "R2"):
        check(f"Maxted 2020's measurements give Maxted's {k}", m[k], q[k][0], 1.5e-4)
    q = lit.MORALES09
    m = ec.masses_radii(q["period"][0], q["K1"][0], q["K2"][0], q["e"][0], math.radians(q["inc"][0]), q["r1"][0], q["r2"][0])
    for k in ("M1", "M2", "R1", "R2"):
        check(f"Morales 2009's measurements give Morales' {k}", m[k], q[k][0], 1.5e-3)


# --- 4. the fits: made-up stars must come back ---------------------------------------------------------

def test_fits():
    print("\nFits of made-up data: the true values must come back")
    import eclipse as ec
    import fit_aiphe
    import fitting as F
    import tess
    rng = np.random.default_rng(7)
    true = dict(rsum=0.0989, k=1.61, cosi=0.0290, ecosw=-0.06517, esinw=0.17555, light2=0.569)
    pri, ld, _ = fit_aiphe.ld_setup(ec.POWER2)
    p = {**true, **ld}
    g = F.unpack(p)
    law = F.ld_coeffs(p, ec.POWER2)
    win, late = [], []
    for j, (which, hw, hc) in enumerate(((1, 16, 7.6), (2, 19, 10.5), (1, 16, 7.6), (2, 19, 10.5))):
        tc = 1000.0 + 13 * j
        dt = np.arange(-hw * 30, hw * 30 + 1) / 720.0
        shift = rng.normal(0, 20) / 86400
        fine = np.mean([ec.eclipse_flux(dt - shift + o / 86400, fit_aiphe.P, g["r1"], g["r2"], g["inc"], g["e"], g["omega"],
                                        p["light2"], ec.POWER2, *law, which, fit_aiphe.LTT)
                        for o in np.arange(-55, 56, 10.0)], axis=0)                 # averaged over the exposure
        trend = 1 + 2e-3 * dt + 1e-3 * dt ** 2
        f = (trend * fine + 0.008) / 1.008 + rng.normal(0, 4e-4, dt.size)
        inside = np.abs(dt) < hc / 24
        win.append(tess.Window("made up", j // 2, which, j // 2, tc, tc + dt, f, np.zeros(dt.size), 1.0, int(inside.sum()),
                               int(2 * hc * 30), np.ones(dt.size, bool)))
        late.append(shift * 86400)
    su = F.Setup(period=fit_aiphe.P, ltt=fit_aiphe.LTT, c_prior=(0.0073, 0.003),
                 priors=dict(ecosw=fit_aiphe.ECOSW, esinw=fit_aiphe.ESINW, **pri))
    fit = F.EclipseFit(win, su)
    start = {**fit_aiphe.THETA0, **ld}
    th, cov = fit.optimise([start[n] for n in fit.names], [{**fit_aiphe.SCALE, "ld1a": .01, "ld1b": .02, "ld2a": .01,
                                                            "ld2b": .02}[n] for n in fit.names])
    out = fit_aiphe.pack(fit, th, cov)
    for k in ("r1", "r2"):
        check(f"made-up eclipses: {k} (in units of its error, {out[k + '_err'] / g[k] * 100:.2f}%)",
              (out[k] - g[k]) / out[k + "_err"], 0.0, 3.5, "sigma", absolute=True)
    check("   ... tilt of the orbit", out["inc"], math.degrees(g["inc"]), 4 * out["inc_err"], "deg", absolute=True)
    off = [86400 * (e["t"] - w.tc) - s for e, w, s in zip(out["eclipses"], win, late)]
    check("   ... times of the four eclipses (worst error)", np.max(np.abs(off)), 0.0, 12.0, "s", absolute=True)
    # velocities with errors that are correlated between the two stars
    t = np.sort(rng.uniform(0, 900, 60)) + 2455000
    tp = ec.time_of_periastron(2455010.0, 24.6, 0.187, 1.93, 1.54)
    v1, v2 = ec.radial_velocity(t, tp, 24.6, 0.187, 1.93, 51.17, 49.10, -2.0, -1.8)
    n = rng.multivariate_normal([0, 0], [[1, .6], [.6, 1]], t.size) * 0.02
    r = F.VelocityData(t, v1 + n[:, 0], np.full(60, .02), v2 + n[:, 1], np.full(60, .02), 2455010.0 + 100 / 86400,
                       rho=np.full(60, .6)).solve(24.6, 0.187, 1.93, 1.54, want=True)
    err = np.sqrt(np.diag(r["cov"]))
    check("made-up velocities: K1", r["K1"], 51.17, 4 * err[1], "km/s", absolute=True)
    check("   ... K2", r["K2"], 49.10, 4 * err[3], "km/s", absolute=True)
    check("   ... and a clock that is 100 s wrong", r["delay_s"], -100.0, 60 * 4 * err[4], "s", absolute=True)


def test_spectra():
    print("\nSeparating two spectra: made-up stars with known velocities")
    import spectra as S
    sp = S.SpectrumSet(index=[2, 6, 10, 14])
    sun = S.solar_transform(sp)
    rng = np.random.default_rng(3)
    # star A: the Sun. Star B: the Sun's spectrum with wavelengths reversed (other lines), rotating
    # faster, i.e. smoothed to 6 km/s.
    B = [0.8 * np.conj(q) * np.exp(-2j * np.pi * f * 7.0) * np.exp(-0.5 * (2 * np.pi * f * 2.5) ** 2) for q, f in zip(sun, sp.freq)]
    phase = np.sort(rng.uniform(0, 2 * np.pi, sp.n))
    va, vb = 48 * np.sin(phase) + 3, -46 * np.sin(phase) + 2.5
    sp.W = []
    for s, f in enumerate(sp.freq):
        w = -2j * np.pi * f
        clean = 0.45 * sun[s] * np.exp(np.outer(va, w)) + 0.55 * B[s] * np.exp(np.outer(vb, w))
        sig = np.sqrt(np.mean(np.abs(clean) ** 2)) * 0.05
        sp.F[s] = clean + sig / math.sqrt(2) * (rng.normal(size=clean.shape) + 1j * rng.normal(size=clean.shape))
        sp.W.append(np.full(sp.n, 1 / sig ** 2))
    use = np.abs(va - vb) > 12
    a, b, cov, chi = S.Disentangler(sp).refine(va + rng.normal(0, .5, sp.n), vb + rng.normal(0, .5, sp.n), use, False, 12)
    a, b, cov, chi = S.Disentangler(sp).refine(a, b, use, True, 8)
    for name, got, true, k in (("A", a, va, 0), ("B", b, vb, 1)):
        d = (got - true)[use]
        d = 1e3 * (d - d.mean())
        e = 1e3 * float(np.sqrt(np.median(cov[use, k, k])))
        check(f"star {name}: scatter of the recovered velocities, m/s", d.std(), e, 0.45, "m/s")
        slope = np.polyfit(true[use], got[use], 1)[0]
        check("   ... their amplitude", slope, 1.0, 4 * e / 1e3 / (true[use].std() * math.sqrt(use.sum())), absolute=True)
    # sodium D2 in air and in vacuum (NIST)
    check("sodium D2: 5891.583 A in vacuum is 5889.951 A in air", S.air_from_vacuum(5891.583264), 5889.950954, 2e-7, "A")


# --- 5. three bodies ---------------------------------------------------------------------------------

def best_orbit() -> dict:
    import fit_triple as ft
    if ft.CHAIN.exists():
        return ft.posterior()[2]
    return dict(ft.START)


def test_three_bodies():
    print("\nThree stars under gravity")
    import eclipse as ec
    import rebound
    import triple as T
    p = best_orbit()
    # an all but massless third star: a plain clock, with the interval of eclipse.py
    q = {**p, "m3": 1e-9, "prec": 0.0, "P": 0.0, "T0": 0.0}
    c = np.arange(-600, 100, 7.0)
    first = T.T_REF + c * T.P_REF
    e1 = T.simulate(q, first, np.ones(c.size, int), [])[0]
    e2 = T.simulate(q, first + 11.26, np.full(c.size, 2), [])[0]
    e, w = math.hypot(q["ecosw"], q["esinw"]), math.atan2(q["esinw"], q["ecosw"])
    M = q["M1"] + q["M2"]
    a1 = (T.GM * M * (T.P_REF / (2 * math.pi)) ** 2) ** (1 / 3)
    inc = math.acos(q["cosi"])
    K = 2 * math.pi * a1 / T.P_REF / math.sqrt(1 - e * e) * math.sin(inc) * T.KMS
    ltt = ec.light_time_angle(K * q["M2"] / M, K * q["M1"] / M, e, inc)
    gap = ec.eclipse_interval(T.P_REF, e, w, inc, ltt)
    check("two stars alone: 47 years of eclipses keep time (worst)", 86400 * np.ptp(e1 - first), 0.0, 0.002, "s", absolute=True)
    check("   ... and the secondaries' lag is the one of eclipse.py", 86400 * np.mean(e2 - e1 - gap), 0.0, 0.01, "s", absolute=True)
    # the extra pull turns the ellipse at the rate asked for
    y = T.T_REF + np.array([-800.5, 0.5]) * T.P_REF
    el = T.elements(T.simulate({**q, "prec": 8.0}, [], [], [], y)[2], q)
    turned = np.diff(np.arctan2(el[:, 2], el[:, 1]))[0] / 801
    check("the extra pull turns the ellipse at the rate asked for", 1e6 * turned, 8.0, 0.002, "1e-6")
    # the full problem against REBOUND's IAS15 (positions 49 years back, when the first eclipse was timed)
    q = {**p, "prec": 0.0}
    s0, g1, g2, g3, _ = T.initial_state(q)
    M, Mt = g1 + g2, g1 + g2 + g3
    d, D, dv, Dv = s0[:3], s0[3:6], s0[6:9], s0[9:]
    sim = rebound.Simulation()
    sim.G = 1.0
    X, V = g3 / Mt * D, g3 / Mt * Dv                       # the pair's centre of mass about that of all three
    for g, x, v in ((g1, X + g2 / M * d, V + g2 / M * dv), (g2, X - g1 / M * d, V - g1 / M * dv), (g3, X - D, V - Dv)):
        sim.add(m=g, x=x[0], y=x[1], z=x[2], vx=v[0], vy=v[1], vz=v[2])
    t_end = T.T_REF - 49 * 365.25
    sim.integrate(t_end - T.T_REF)
    r = np.array([[b.x, b.y, b.z] for b in sim.particles])
    pair = r[0] - r[1]
    outer = (g1 * r[0] + g2 * r[1]) / M - r[2]
    v = 2 * math.pi * np.linalg.norm(d) / T.P_REF
    for name, step, tol in (("adopted steps", T.P_REF / 3, 0.5), ("half steps", T.P_REF / 6, 0.005)):
        st = T.simulate(q, [], [], [], [t_end], step)[2][0]
        check(f"49 years back, against REBOUND: delay in the pair's orbit, {name}", 86400 * np.linalg.norm(st[:3] - pair) / v,
              0.0, tol, "s", absolute=True)
    check("   ... place of the third star (km)", np.linalg.norm(st[3:6] - outer) * cfg.AU / 1e3, 0.0, 100.0, "km", absolute=True)
    # light travel: far from any tide, eclipses are late by the pair's distance over c
    far = {**p, "prec": 0.0, "lnP3": math.log(2500.0), "P": 0.0, "T0": 0.0}
    c = np.arange(-700, 1, 100.0)
    seen = T.simulate(far, T.T_REF + c * T.P_REF, np.ones(c.size, int), [])[0]
    st = T.simulate(far, [], [], [], T.T_REF + c * T.P_REF)[2]
    z = st[:, 5] * far["m3"] / (far["M1"] + far["M2"] + far["m3"]) / T.C_AUD * 86400
    late = (seen - T.T_REF - c * T.P_REF) * 86400
    line = np.polyfit(c, late - z, 1)
    check("a distant third star: eclipse delays follow the light travel time (rms)", np.std(late - z - np.polyval(line, c)),
          0.0, 0.03 * np.std(z - np.polyval(np.polyfit(c, z, 1), c)), "s", absolute=True)
    # the tipping of the orbit against the textbook rate for the average pull of a distant star
    q = {**p, "prec": 0.0}
    P3 = math.exp(q["lnP3"])
    t3 = T.T_REF + (q["T3"] - 2020.68) * 365.25
    y = t3 + np.array([-0.5, 0.5]) * P3 * 365.25
    s = T.simulate(q, [], [], [], y)[2]
    L = np.cross(s[:, :3], s[:, 6:9])
    L /= np.linalg.norm(L, axis=1)[:, None]
    G = np.cross(s[0, 3:6], s[0, 9:])
    G /= np.linalg.norm(G)
    e3 = q["se3c"] ** 2 + q["se3s"] ** 2
    a3 = ((q["M1"] + q["M2"] + q["m3"]) * P3 ** 2) ** (1 / 3)
    cos_i = float(L.mean(0) @ G)
    w = math.atan2(q["esinw"], q["ecosw"])
    # position of the pair's periastron relative to the line where the two orbits cross
    x = s[0, :3], s[0, 6:9]
    evec = np.cross(x[1], np.cross(*x)) / (T.GM * M / (g1 + g2) * (q["M1"] + q["M2"])) - x[0] / np.linalg.norm(x[0])
    node = np.cross(G, L[0])
    node /= np.linalg.norm(node)
    s2w = (evec / np.linalg.norm(evec) @ np.cross(L[0], node)) ** 2
    e = np.linalg.norm(evec)
    k = 0.75 * 2 * math.pi / T.P_REF * q["m3"] / (q["M1"] + q["M2"]) * (a1 / a3) ** 3 * (1 - e3 ** 2) ** -1.5
    rate = k * cos_i * (1 + e * e * (5 * s2w - 1)) / math.sqrt(1 - e * e)            # radians per day about G
    predicted = rate * P3 * 365.25 * math.sqrt(1 - cos_i ** 2)
    got = math.acos(min(1.0, float(L[0] @ L[1])))
    check("one turn of the third star tips the pair's axis: average-pull formula", math.degrees(got), abs(math.degrees(predicted)), 0.1, "deg")


# --- 6. positions on the sky -----------------------------------------------------------------------------

def test_sky():
    print("\nPositions on the sky")
    import astrometry as ast
    import csv
    import fit_triple as ft
    import triple as T
    g = ast.gaia_epochs()
    line = ast.polynomial_path(g, 1)
    with open(cfg.RAW_DIR / "gaia" / "targets_source_dr3.csv") as f:
        cat = next(r for r in csv.DictReader(f) if r["source_id"] == str(cfg.SYSTEMS["AI Phe"]["gaia"]))
    check("straight path through Gaia's single measurements: parallax", line["x"][0], float(cat["parallax"]), 0.03, "mas")
    check("   ... proper motion to the east (Gaia DR3's catalogue)", line["x"][3], float(cat["pmra"]), 0.02, "mas/yr")
    p = best_orbit()
    v = ast.vlti()
    st = T.simulate(p, [], [], [], v[:, 0])[2]
    e, n = ft.to_sky(st[:, 0], st[:, 1], p["node1"])
    k = (e @ v[:, 1] + n @ v[:, 2]) / (e @ e + n @ n)
    check("the VLTI's twelve positions of one star beside the other (rms)", math.sqrt(np.mean((k * e - v[:, 1]) ** 2 + (k * n - v[:, 2]) ** 2)),
          0.0, 0.05, "mas", absolute=True)
    check("   ... the scale of that orbit is the parallax", k, 5.8, 0.03, "mas")
    # north through east: a star due east has position angle 90 degrees, in fit and images alike
    import sphere
    check("direction 90 degrees is east", sphere.on_sky(60.0, 90.0)[0], 60.0, 1e-12, "mas")
    check("direction of a star at 3 east, -60 north", sphere.to_polar(3.0, -60.0)[1], 180 - math.degrees(math.atan2(3, 60)), 1e-12, "deg")


def test_images():
    print("\nThe search in the VLT's images")
    import sphere as S
    n = S.north_check()
    for i, (sep, angle) in enumerate(n["image"]):
        check(f"faint field star, detector half {i + 1}: distance (Gaia)", sep, n["gaia"][0], 0.01, "mas")
        check("   ... and direction", angle, n["gaia"][1], 0.5, "deg", absolute=True)
    # plant a star in the exposures of another single star, before any processing of the glare
    fr = {k: v.copy() for k, v in S.frames().items()}
    cube = int(fr["cube"][(fr["name"] == "A024236") & (fr["date"] == "2018-10-08")][0])
    before = S.Glare(fr).night(cube)
    light, sep, pa = 0.02, 60.0, 50.0
    for k in np.flatnonzero(fr["cube"] == cube):
        t = math.radians(pa - fr["parang"][k] - S.NORTH)       # angle on the detector from up toward left
        dx, dy = -sep / S.PIXEL * math.sin(t), sep / S.PIXEL * math.cos(t)
        fr["im"][k] = (fr["im"][k] + light * S.shifted(fr["im"][k], dx, dy)) / (1 + light)
    after = S.Glare(fr).night(cube)
    r = after.ring(sep) - before.ring(sep)
    check("planted star of 2%: light found at its place", after.contrast(*S.on_sky(sep, pa)) - before.contrast(*S.on_sky(sep, pa)), light, 0.15)
    check("   ... brightest direction", S.ANGLES[np.argmax(r)], pa, 5.0, "deg", absolute=True)
    check("   ... mirrored direction (the wrong handedness) stays dark", r[np.argmin(np.abs(S.ANGLES - (360 - pa)))] / light, 0.0, 0.35, absolute=True)
    check("a red dwarf's magnitude and back to its mass", S.red_dwarf_h(magnitude=S.red_dwarf_h(mass=0.41)), 0.41, 1e-6, "Msun")


# --- 7. stars in bulk ---------------------------------------------------------------------------------------

def test_catalogue():
    print("\nCatalogue, stellar models, Gaia's maps")
    import healpy as hp
    import literature as lit
    import models
    import population as pop
    import relations as rel
    from velocities import _tsv
    s = rel.debcat()
    check("DEBCat: 388 systems", s.n // 2, 388, 0, absolute=True)
    L = rel.luminosity(s)[0]
    check("its luminosities = ours from radius and temperature (median difference)", np.nanmedian(s.logL - L), 0.0, 0.003, "dex", absolute=True)
    i = np.flatnonzero(s.system == "AI Phe")
    # DEBCat's star 1 is the K star, ours the F star
    check("DEBCat's AI Phe: mass of the F star", 10 ** s.logM[i].min(), lit.MAXTED20["M1"][0], 1e-3, "Msun")
    i = np.flatnonzero(s.system == "CM Dra")
    check("DEBCat's CM Dra: mass of star A", 10 ** s.logM[i].max(), lit.MARTIN24["M1"][0], 1e-3, "Msun")
    # Eker's own stars through our fit must give Eker's own slopes
    rows = _tsv(cfg.RAW_DIR / "vizier" / "eker2018_table1.tsv")
    q = np.array([[float(r[k]) for k in ("Mass", "Rad", "Teff")] for r in rows if "*" in r["Remark"]])
    check("Eker 2018: the 509 stars they used are the ones with an asterisk", len(q), 509, 0, absolute=True)
    for e in lit.EKER18_MLR:
        m = (q[:, 0] > e[0]) & (q[:, 0] <= e[1])
        f = rel.line_fit(np.log10(q[m, 0]), 2 * np.log10(q[m, 1]) + 4 * np.log10(q[m, 2] / cfg.TEFF_SUN))
        check(f"Eker's stars of {e[0]:g}-{e[1]:g} Msun through our fit: slope", f["a"], e[2], 0.03, absolute=True)
    rng = np.random.default_rng(1)
    x = rng.uniform(0, 1, 400)
    y = 4 * x + 1 + rng.normal(0, .1, 400)
    y[:8] += 5
    f = rel.line_fit(x, y)
    check("made-up power law with 8 wild points: slope", f["a"], 4.0, 4 * f["a_err"], absolute=True)
    check("   ... all wild points thrown out", f["clipped"], 8, 3, absolute=True)
    t = models.mist("solar").track(1.0)
    now = np.argmin(np.abs(t["star_age"] - 4.57e9))
    check("the models' Sun at 4.57 Gyr: luminosity", 10 ** t["log_L"][now], 1.0, 0.08, "Lsun")
    check("   ... radius", 10 ** t["log_R"][now], 1.0, 0.02, "Rsun")
    check("a red dwarf of 0.3 Msun: BHAC15 against MIST", 10 ** rel.model_radius(0.3, which="bhac")[0], 10 ** rel.model_radius(0.3)[0], 0.03, "Rsun")
    life = rel.lifetimes()
    # energy bookkeeping: the Sun burns 4.27e9 kg of itself per second -> 1.02e11 Msun of hydrogen per Gyr/Lsun
    check("hydrogen burnt by the Sun in 1 Gyr at today's power (Msun)", cfg.L_SUN * 1e9 * cfg.YEAR / rel.Q_H, 0.0097, 0.02, "Msun")
    check("the Sun's life on the main sequence", life["life"][np.argmin(np.abs(life["mass"] - 1))] / 1e9, 10.0, 0.06, "Gyr")
    for r in pop.RELEASES:
        check_true(f"Gaia {r.upper()}: the map holds every candidate", pop.sky(r).sum() == pop.total(r), f"{pop.total(r):,}")
    m = pop.sky("dr4")
    lmc = m[hp.ang2pix(pop.NSIDE, 80.9, -69.75, nest=True, lonlat=True)]
    south = np.median(m[hp.query_disc(pop.NSIDE, hp.ang2vec(80.9, -45.0, lonlat=True), math.radians(8), nest=True)])
    check_true("the Large Magellanic Cloud stands where it should on the map", lmc > 50 * south, f"{lmc:.0f} against {south:.0f} per pixel")


# --- 8. traps -------------------------------------------------------------------------------------------------

def test_traps():
    print("\nTraps found while building")
    import astrometry as ast
    import fit_triple as ft
    import population as pop
    import spectra
    import tess
    import triple as T
    import velocities as vel
    if Path("/proc/self/task").exists():
        code = "import sys, os; sys.path.insert(0, sys.argv[1]); import config, numpy; print(len(os.listdir('/proc/self/task')))"
        env = {k: v for k, v in os.environ.items() if not k.endswith("_NUM_THREADS")}
        r = subprocess.run([sys.executable, "-c", code, str(cfg.PROJECT_DIR)], capture_output=True, text=True, env=env)
        check("config before numpy: one thread, not one per core", float(r.stdout or 0), 1, 0, absolute=True)
    late = [f.name for f in cfg.PROJECT_DIR.glob("*.py") if "import numpy" in (s := f.read_text())
            and not s.index("import config") < s.index("import numpy")]
    check_true("   ... in every module", not late, ", ".join(late))
    # TESS's "cleaned" light curve is the bent one for AI Phe
    sec = next(s for s in tess.load("AI Phe") if s.sector == 2)
    phase = ((sec.t + cfg.BTJD0 - T.T_REF) / T.P_REF + 0.5) % 1 - 0.5
    quiet = (np.abs(phase) > 0.03) & (np.abs(phase - 0.458) > 0.03) & (np.abs(phase + 0.542) > 0.03)
    wave = lambda y: float(np.ptp([np.median(b) for b in np.array_split(y[quiet] / np.median(y[quiet]), 40)]))
    check_true("the 'cleaned' light curve waves more than the raw one (sector 2)", wave(sec.pdc) > 2 * wave(sec.sap),
               f"{100 * wave(sec.pdc):.2f}% against {100 * wave(sec.sap):.2f}%")
    # the orbit tips in steps: coarse steps in time would miss the date of the last total eclipse
    p = best_orbit()
    tilt = lambda y: np.degrees(T.elements(T.simulate(p, [], [], [], ast.jd_of(y))[2], p)[:, 0])
    a = tilt(np.array([2005.0, 2020.0, 2030.0, 2085.0]))
    check("tilt lost in the 15 years round the close pass of 2012", a[0] - a[1], 0.058, 0.004, "deg", absolute=True)
    check("   ... in 55 quiet years", a[2] - a[3], 0.0, 0.006, "deg", absolute=True)
    a = tilt(np.array([-4000.0, -330.0, 2026.0]))
    check_true("before about 330 BC the tilt exceeds 90 degrees: the F star passed on the other side", a[0] > 92 and a[2] < 89
               and abs(a[1] - 90) < 0.2, f"{a[0]:.2f}, {a[1]:.2f}, {a[2]:.2f}")
    # SciPy's relative steps vanish for parameters that start at zero; ours must not
    f = ft.Fit(ft.load_data())
    J = f.jacobian([ft.START[n] for n in f.names])
    check_true("every parameter of the three-star fit moves the residuals", bool(np.all(np.sqrt((J ** 2).sum(0)) > 0)), f"{J.shape[1]} parameters")
    # the filter for cosmic rays must leave starlight alone
    c, r = spectra.SpectrumSet(index=[0, 9, 18]), spectra.SpectrumSet(index=[0, 9, 18], raw=True)
    changed = np.mean([np.mean(x != y) for x, y in zip(c.seg, r.seg)])
    check_true("the cosmic-ray filter touches very few points", changed < 0.004, f"{100 * changed:.2f}%")
    # time scales
    check("UTC to TDB in 2015 (35 leap seconds + 32.184 s)", 86400 * vel.utc_to_tdb_days(2457100.0)[0], 67.184, 1e-6, "s")
    from astropy.time import Time
    t = Time(2457500.0, format="jd", scale="tcb")
    check("TCB to TDB against astropy", 86400 * (vel.tcb_to_tdb(np.array([2457500.0]))[0] - t.tdb.jd), 0.0, 1e-3, "s", absolute=True)
    check("Gaia DR4 lists CM Dra at half its period", pop.own_targets()["CM Dra dr4"], 1.26839 / 2, 1e-4, "days")
    first, last = ast.year(spectra.load().t[[0, -1]])
    check("first HARPS spectrum: June 2011", first, 2011.44, 0.01, "", absolute=True)
    check("last HARPS spectrum: December 2017", last, 2017.94, 0.01, "", absolute=True)
    # "life on the main sequence" ends differently for MIST's small stars
    import relations as rel
    life = rel.lifetimes()
    small = life["mass"] < 0.62
    check_true("MIST follows stars up to 0.6 Suns only until 1% hydrogen is left, heavier ones to the end",
               not life["exhausted"][small].any() and life["exhausted"][~small].all())
    # the page computes for itself: its JavaScript must agree with the Python above
    import explorer
    page = cfg.FIGURE_DIR / "eclipsing_binaries_explorer.html"
    if page.exists():
        text = page.read_text()
        data = json.loads(text.split("const DATA = ", 1)[1].split(";</script>", 1)[0])
        check_true("the interactive page: same arithmetic, and its fitter always arrives",
                   explorer.CORE.read_text() in text and explorer.verify(data, verbose=False))


def test_calendar():
    print("\nThe calendar of coming eclipses (next_eclipses.py)")
    if not cfg.RESULTS_PATH.exists():
        print("  (skipped: run run.py first)")
        return
    from astropy.io import fits
    from astropy.time import Time
    from astropy.utils import iers
    import next_eclipses as ne

    iers.conf.auto_download, iers.conf.auto_max_age = False, None
    res = json.loads(cfg.RESULTS_PATH.read_text())
    # TESS stores its times moved to the Solar System's centre and, beside them, the shift it applied
    worst = 0.0
    for name, folder in (("AI Phe", "ai_phe"), ("CM Dra", "cm_dra")):
        for path in sorted((cfg.RAW_DIR / "tess" / folder).glob("*.fits"))[::4]:
            d = fits.getdata(path, 1)
            i = np.flatnonzero(np.isfinite(d["TIME"]))[2000]
            bjd = float(d["TIME"][i]) + cfg.BTJD0
            worst = max(worst, abs(ne.at_earth(bjd, name).tdb.jd - (bjd - float(d["TIMECORR"][i]))) * 86400)
    check("light reaches the Earth when TESS says, up to TESS's own 1.3 s", worst, 0.0, 1.3, "s", absolute=True)
    lc = json.loads((cfg.DERIVED_DIR / "aiphe_lightcurves.json").read_text())["subset"]["all"]["eclipses"]
    good = [(e["t"] + cfg.BTJD0, e["which"]) for e in lc if e["err"] * 86400 < 10]
    table = ne.ai_phe(res, 2458300.0, 2461300.0)
    off = [min(abs(t - x) for x, w in table if w == which) * 86400 for t, which in good]
    check(f"AI Phe: listed against observed, {len(good)} well-timed TESS eclipses (worst)", max(off), 0.0, 20.0, "s", absolute=True)
    # height of a star at its highest: 90 degrees minus the distance between latitude and declination
    day = [Time(2461400.5 + k / 144, format="jd", scale="utc") for k in range(144)]
    top = max(ne.altitudes(t, "CM Dra", 28.3, -16.51)[0] for t in day)
    check("CM Dra's greatest height seen from latitude 28.3 degrees", top, 90 - (57.12 - 28.3), 0.1, "deg", absolute=True)
    noon = ne.altitudes(Time("2027-03-20T12:07:30", scale="utc"), "CM Dra", 0.0, 0.0)[1]
    check("the Sun overhead at the equator at noon of the equinox", noon, 90.0, 0.4, "deg", absolute=True)


def test_answers():
    print("\nAnswers against the literature")
    import literature as lit
    path = cfg.DERIVED_DIR / "aiphe_final.json"
    if not path.exists():
        print("  (skipped: run run.py first)")
        return
    a, c = json.loads(path.read_text()), json.loads((cfg.DERIVED_DIR / "cmdra_final.json").read_text())
    for k in ("M1", "M2", "R1", "R2"):
        (v, e), (w, d) = a[k], lit.MAXTED20[k]
        check(f"AI Phe {k} against Maxted 2020 (combined errors)", (v - w) / math.hypot(e, d), 0.0, 3.0, "sigma", absolute=True)
    for k in ("M1", "M2", "R1", "R2"):
        (v, e), (w, d) = c[k], lit.MORALES09[k]
        check(f"CM Dra {k} against Morales 2009 (combined errors)", (v - w) / math.hypot(e, d), 0.0, 3.0, "sigma", absolute=True)
    r = json.loads((cfg.DERIVED_DIR / "relations.json").read_text())
    for q, e in zip(r["mass_luminosity"], lit.EKER18_MLR):
        check(f"mass-luminosity slope {e[0]:g}-{e[1]:g} Msun against Eker 2018", (q["a"] - e[2]) / math.hypot(q["a_err"], e[3]), 0.0, 3.0,
              "sigma", absolute=True)


def main(argv=None) -> int:
    import warnings
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    for f in (test_constants, test_eclipse_light, test_orbits, test_fits, test_spectra, test_three_bodies, test_sky,
              test_images, test_catalogue, test_traps, test_calendar, test_answers):
        f()
    n_fail = sum(not ok for _, ok, _ in RESULTS)
    print(f"\n{len(RESULTS) - n_fail}/{len(RESULTS)} checks passed")
    for label, ok, how in RESULTS:
        if not ok:
            print(f"  FAILED: {label} ({how})")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
