"""Self-checks: every piece of physics against an independent answer.

    python test_physics.py          # all checks (~1-2 min)
    python test_physics.py halo     # only checks whose name contains 'halo'

No network. Each check prints PASS/FAIL with the numbers compared.
"""

from __future__ import annotations

import math
import sys
import time
import traceback
import warnings

import numpy as np

warnings.filterwarnings("ignore")

CHECKS = []


def check(fn):
    CHECKS.append(fn)
    return fn


def close(a, b, rtol=0.0, atol=0.0):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return bool(np.all(np.abs(a - b) <= atol + rtol * np.abs(b)))


# --------------------------------------------------------------------------
# Haloes
# --------------------------------------------------------------------------

@check
def halo_profiles_mass_density_potential():
    """Enclosed mass = integral of density; potential = analytic vs quadrature;
    M(<R200) = M200 by construction; mean density inside R200 = 200 rho_crit."""
    import potential as P
    from scipy import integrate

    msg = []
    for prof, shape in [("nfw", np.nan), ("einasto", 0.17), ("einasto", 0.5), ("burkert", np.nan),
                        ("gnfw", 0.5), ("gnfw", 1.4)]:
        h = P.Halo(prof, 1.1e12, 9.0, shape)
        for r in (0.7, 8.0, 60.0):
            m_num = integrate.quad(lambda x: 4 * math.pi * x * x * h.density(x), 0, r,
                                   limit=400, epsrel=1e-11)[0]
            assert close(h.mass(r), m_num, rtol=2e-7), (prof, shape, r, h.mass(r), m_num)
        assert close(h.mass(h.r200), 1.1e12, rtol=1e-10)
        mean = h.mass(h.r200) / (4 / 3 * math.pi * h.r200**3)
        assert close(mean, 200 * P.rho_crit(), rtol=1e-10)
        if prof in ("nfw", "einasto"):
            for r in (0.5, 8.0, 100.0, 900.0):
                assert close(h.potential(r), P._numeric_potential(h, r), rtol=1e-7), (prof, r)
        msg.append(prof + ("" if np.isnan(shape) else f"({shape})"))
    return "mass, density and potential consistent for " + ", ".join(msg)


@check
def halo_mcmillan17_reproduces_galpy():
    """Our tabulated McMillan (2017) baryons + its NFW halo against galpy's
    McMillan17: circular speeds at 4 radii and the potential at the Sun."""
    import potential as P
    from galpy.potential import evaluatePotentials, vcirc
    from galpy.potential.mwpotentials import McMillan17
    from scipy import optimize

    rhos, rs = 0.00854e9, 19.6
    f = lambda R: rhos * rs**3 * 3 * P._nfw_mu(R / rs) / R**3 - 200 * P.rho_crit()
    R200 = optimize.brentq(f, 10, 1000)
    h = P.Halo("nfw", 4 * math.pi * rhos * rs**3 * P._nfw_mu(R200 / rs), R200 / rs)
    m = P.MassModel(h)
    worst = 0.0
    for R in (3.0, 8.21, 20.0, 50.0):
        vg = vcirc(McMillan17, R / 8.21, use_physical=False) * 233.1
        worst = max(worst, abs(m.vc(R) - vg))
    phig = evaluatePotentials(McMillan17, 1.0, 0.0, use_physical=False) * 233.1**2
    assert worst < 0.02, worst
    assert abs(m.potential_midplane(8.21) - phig) < 5.0, (m.potential_midplane(8.21), phig)
    return (f"vc within {worst:.4f} km/s at 3-50 kpc; Phi(R0) {m.potential_midplane(8.21):.1f} "
            f"vs galpy {phig:.1f} (km/s)^2")


@check
def halo_baryon_masses_analytic():
    """Total disc masses 2 pi Sigma0 Rd^2 (stars) and the bulge integral."""
    import potential as P

    t = P.baryon_tables()
    for name in ("thin", "thick"):
        p = P.MCMILLAN17[name]
        expect = 2 * math.pi * p["Sigma0"] * 1e6 * p["Rd"] ** 2
        assert close(t[f"{name}_msph"][-1], expect, rtol=2e-4), (name, t[f"{name}_msph"][-1], expect)
    return f"thin {t['thin_msph'][-1]:.4e}, thick {t['thick_msph'][-1]:.4e} Msun (analytic to 2e-4)"


# --------------------------------------------------------------------------
# Coordinates
# --------------------------------------------------------------------------

@check
def coords_match_astropy():
    import astropy.coordinates as coord
    import astropy.units as u

    import coords as C

    rng = np.random.default_rng(1)
    N = 3000
    ra, dec = rng.uniform(0, 360, N), np.degrees(np.arcsin(rng.uniform(-1, 1, N)))
    d = rng.uniform(0.05, 30, N)
    pmra, pmdec, rv = rng.normal(0, 10, N), rng.normal(0, 10, N), rng.normal(0, 150, N)
    mine = C.to_galactocentric(ra, dec, d, pmra, pmdec, rv)
    c = coord.SkyCoord(ra=ra * u.deg, dec=dec * u.deg, distance=d * u.kpc,
                       pm_ra_cosdec=pmra * u.mas / u.yr, pm_dec=pmdec * u.mas / u.yr,
                       radial_velocity=rv * u.km / u.s)
    g = c.transform_to(C.frame())
    dpos = max(np.abs(mine[k] - getattr(g, k).to_value(u.kpc)).max() for k in "xyz")
    dvel = max(np.abs(mine["v" + k] - getattr(g, "v_" + k).to_value(u.km / u.s)).max() for k in "xyz")
    assert dpos < 1e-9 and dvel < 1e-8, (dpos, dvel)
    return f"3,000 random stars: positions within {dpos:.1e} kpc, velocities within {dvel:.1e} km/s"


@check
def coords_adql_expressions_match():
    """The ADQL strings used for server-side cuts, evaluated with numpy,
    against coords.py (astropy). Differences come only from the 0.15 deg
    tilt that the Sun's height adds (ignored on the server)."""
    import adql as A
    import coords as C

    rng = np.random.default_rng(2)
    N = 4000
    ra, dec = rng.uniform(0, 360, N), np.degrees(np.arcsin(rng.uniform(-1, 1, N)))
    # stars within ~6 kpc moving at realistic speeds (tangential <~ 600 km/s):
    # the tilt the server ignores moves a velocity by ~|v| x 0.0026 rad
    plx = rng.uniform(0.17, 5, N)
    pmra, pmdec = rng.normal(0, 150, N) * plx / 4.74, rng.normal(0, 150, N) * plx / 4.74
    rv = rng.normal(0, 200, N)
    import astropy.coordinates as coord
    import astropy.units as u

    gal = coord.SkyCoord(ra=ra * u.deg, dec=dec * u.deg).galactic
    ns = {"ra": ra, "dec": dec, "parallax": plx, "pmra": pmra, "pmdec": pmdec,
          "radial_velocity": rv, "l": gal.l.deg, "b": gal.b.deg, "phot_g_mean_mag": np.full(N, 12.0)}
    fns = {"RADIANS": np.radians, "COS": np.cos, "SIN": np.sin, "SQRT": np.sqrt,
           "POWER": np.power, "ABS": np.abs, "LOG10": np.log10}

    def ev(expr):
        return eval(expr, {**fns}, ns)

    ref = C.to_galactocentric(ra, dec, 1 / plx, pmra, pmdec, rv)
    sp = np.sqrt(ev(A.speed_squared()))
    vphi = ev(A.v_phi())
    z = ev(A.height())
    assert np.abs(sp - ref["speed"]).max() < 2.0, np.abs(sp - ref["speed"]).max()
    assert np.abs(vphi - ref["vphi"]).max() < 2.0, np.abs(vphi - ref["vphi"]).max()
    assert np.abs(z - ref["z"]).max() < 0.02
    return (f"speed within {np.abs(sp - ref['speed']).max():.2f} km/s, v_phi within "
            f"{np.abs(vphi - ref['vphi']).max():.2f} km/s, z within {np.abs(z - ref['z']).max()*1e3:.1f} pc")


# --------------------------------------------------------------------------
# Escape speed
# --------------------------------------------------------------------------

@check
def escape_tail_recovers_injected_vesc():
    """Mock tails with known v_esc = 530 km/s, k = 2.3, measurement errors of
    5-35 km/s and selection on the observed speed: four realisations."""
    import escape_fit as E

    rng = np.random.default_rng(42)
    vg, kg = np.arange(450, 700, 2.0), np.arange(0.2, 6.01, 0.1)
    pulls = []
    for _ in range(4):
        vtrue = E.sample_tail(4000, 530, 2.3, 200, rng)
        sig = rng.uniform(5, 35, vtrue.size)
        vobs = vtrue + sig * rng.standard_normal(vtrue.size)
        sel = vobs > 300
        s = E.posterior_summary(vg, E.log_likelihood_grid(vobs[sel], sig[sel], 300.0, vg, kg), 1)
        err = s["minus"] if s["median"] > 530 else s["plus"]
        pulls.append((s["median"] - 530) / err)
    assert max(abs(p) for p in pulls) < 3, pulls
    return "pulls " + ", ".join(f"{p:+.2f}" for p in pulls)


@check
def escape_tail_with_radial_gradient():
    """Stars spread over r = 5-11 kpc with v_esc(r) = 530 (r/8.1)^(-0.2):
    the per-star scaling recovers v_esc(r0); a constant-v_esc fit is biased."""
    import escape_fit as E

    rng = np.random.default_rng(7)
    vg, kg = np.arange(450, 700, 2.0), np.arange(1.0, 4.01, 0.1)
    r = rng.uniform(5.0, 11.0, 30000)
    scale = (r / 8.1) ** -0.2
    vtrue = scale * E.sample_tail(r.size, 530, 2.3, 200, rng)
    sig = rng.uniform(5, 25, r.size)
    vobs = vtrue + sig * rng.standard_normal(r.size)
    m = np.flatnonzero(vobs > 300)[:1500]  # keep 1500 stars
    good = E.posterior_summary(vg, E.log_likelihood_grid(vobs[m], sig[m], 300.0, vg, kg, scale=scale[m]), 1)
    flat = E.posterior_summary(vg, E.log_likelihood_grid(vobs[m], sig[m], 300.0, vg, kg), 1)
    err = good["minus"] if good["median"] > 530 else good["plus"]
    pull = (good["median"] - 530) / err
    assert abs(pull) < 3, (good["median"], err)
    return (f"with scaling {good['median']:.0f} (+{good['plus']:.0f}/-{good['minus']:.0f}), pull {pull:+.2f}; "
            f"constant v_esc {flat['median']:.0f}")


@check
def escape_mass_model_matches_deason2019():
    """Deason et al. (2019): v_esc = 528 km/s, escape to 2 r200, Pouliasis+17
    Model I baryons, Dutton & Maccio (2014) concentrations -> M200 = 1.29e12."""
    import d19model as D

    m, c = D.mass_for_vesc(528.0, c_rule="dm14")
    assert close(m, 1.29e12, rtol=0.03), m
    return f"M200 = {m / 1e12:.3f}e12 (c = {c:.2f}); published 1.29 +- 0.22"


@check
def escape_d19_halo_prior_distances():
    """The halo-prior distances of the Deason et al. rebuild (escape_d19.py)
    against direct integration of s^2 r^-2.5 N(parallax | 1/s, error), with
    McMillan's +0.029 mas and 0.043 mas in quadrature; a precise parallax must
    give 1/(parallax + 0.029)."""
    from astropy.table import Table
    from scipy import integrate

    import escape_d19 as D

    t = Table({"parallax": [0.5, 1.2, 2.0], "parallax_error": [0.05, 0.06, 1e-4],
               "l": [30.0, 200.0, 0.0], "b": [40.0, -15.0, 0.0]})
    mean, sd = D.halo_prior_distance(t, parallax_sys=np.array([0.043, 0.043, 0.0]))
    worst = 0.0
    for i in range(2):
        plx = t["parallax"][i] + 0.029
        err = np.hypot(t["parallax_error"][i], 0.043)
        cl = np.cos(np.radians(t["l"][i])) * np.cos(np.radians(t["b"][i]))

        def w(s, n=0):
            r = np.sqrt(D.R0**2 - 2 * D.R0 * s * cl + s * s)
            return s**n * s * s * r**D.HALO_SLOPE * np.exp(-0.5 * ((plx - 1 / s) / err) ** 2)

        lo, hi = 1 / (plx + 5 * err), 1 / max(plx - 5 * err, 0.01)
        z0, z1, z2 = (integrate.quad(w, lo, hi, args=(n,), epsabs=0, epsrel=1e-10, limit=200)[0]
                      for n in (0, 1, 2))
        m_ref, sd_ref = z1 / z0, np.sqrt(z2 / z0 - (z1 / z0) ** 2)
        worst = max(worst, abs(mean[i] / m_ref - 1), abs(sd[i] / sd_ref - 1))
    assert worst < 2e-4, worst
    assert close(mean[2], 1 / 2.029, rtol=1e-4), mean[2]
    return f"mean and sd within {worst:.1e} of direct integration; precise parallax exact"


# --------------------------------------------------------------------------
# Local slab
# --------------------------------------------------------------------------

@check
def slab_isothermal_sheet():
    """One isothermal layer alone is Spitzer's (1942) sheet:
    rho = rho0 sech^2(z / z0), z0 = sigma / sqrt(2 pi G rho0)."""
    import slab
    from config import G_KPC

    rho0, sig = 0.1, 20.0
    out = slab.solve([slab.Component("sheet", rho0, sig)])
    z0 = sig / math.sqrt(2 * math.pi * G_KPC * rho0 * 1e9)
    expect = rho0 / np.cosh(out["z"] / z0) ** 2
    worst = np.abs(out["rho_baryon"] - expect).max() / rho0
    sig_inf = 2 * rho0 * 1e9 * z0 / 1e6
    assert worst < 1e-8 and close(out["Sigma_baryon"][-1], sig_inf, rtol=1e-4)
    # Gauss's law: K_z at the top = -2 pi G Sigma
    assert close(out["Sigma_dynamical"][-1], out["Sigma_baryon"][-1], rtol=1e-8)
    return f"sech^2 profile to {worst:.1e}; Sigma = {out['Sigma_baryon'][-1]:.3f} Msun/pc^2 (2 rho0 z0)"


@check
def vertical_jeans_recovers_mock_disc():
    """A mock disc: 12 isothermal baryon layers (McKee-like midplane
    densities) + rho_DM = 0.012 Msun/pc^3; a tracer made of two isothermal
    populations (sigma 20 and 38 km/s); 600,000 stars. The integrated Jeans
    fit must recover Sigma(<1.1 kpc) in both hemispheres."""
    import slab
    import vertical as V

    layers = [(0.0052, 3.7), (0.0277, 7.1), (0.0073, 22.1), (0.0005, 39.0), (0.0006, 15.5),
              (0.0018, 7.5), (0.0018, 12.0), (0.0029, 18.0), (0.0072, 18.5), (0.0216, 18.5),
              (0.0056, 20.0), (0.0015, 20.0)]
    out = slab.solve([slab.Component(str(i), r, s) for i, (r, s) in enumerate(layers)], 0.012, z_max=3.0)
    z, phi = out["z"], out["phi"]
    pops = ((0.85, 20.0), (0.15, 38.0))
    nus = np.array([f * np.exp(-phi / s**2) for f, s in pops])
    rng = np.random.default_rng(5)
    n = 600_000
    cdf = np.cumsum(nus.sum(0))
    zs = np.interp(rng.uniform(size=n), cdf / cdf[-1], z)
    thick = rng.uniform(size=n) > np.interp(zs, z, nus[0] / nus.sum(0))
    vz = np.where(thick, 38.0, 20.0) * rng.standard_normal(n) + rng.standard_normal(n)
    zz = np.where(rng.uniform(size=n) < 0.5, 1, -1) * zs
    edges = np.arange(0.0, 2.21, 0.05)
    truth = float(np.interp(1.1, z, out["Sigma_dynamical"]))
    got = []
    for hem in (+1, -1):
        mo = V.moments(zz, 35 * rng.standard_normal(n), vz, np.ones(n), np.ones(n), np.ones(n, bool),
                       edges, np.diff(edges), n_boot=20, sign=hem)
        got.append(float(V.fit_integrated(mo, zlo=0.2, zhi=1.6, tilt=0.0).sigma(1.1)))
    assert all(abs(g - truth) < 3.0 for g in got), (got, truth)
    # McKee et al. (2015) baryons: 43.8 within 1.1 kpc, 47.1 in total (their Table 4)
    sb = V.mckee15_sigma_b([1.1, 20.0])
    assert abs(sb[0] - 43.8) < 0.3 and abs(sb[1] - 47.1) < 0.3, sb
    return (f"Sigma(1.1 kpc) N {got[0]:.1f}, S {got[1]:.1f}, truth {truth:.1f} Msun/pc^2; "
            f"McKee baryons {sb[0]:.1f} / {sb[1]:.1f}")


@check
def rotation_jeans_recovers_mock_disc():
    """Mock red giants in a disc with a known, gently falling v_c(R): tracer
    density ~ exp(-R/3 kpc), <v_R^2> ~ exp(-R/h_s), v_phi set by the radial
    Jeans equation. The ring moments + Jeans step must return v_c; Eilers et
    al.'s slope arithmetic (fit sqrt<v_R^2>, use its scale for <v_R^2>) must
    come out low by the predicted amount."""
    import rotation as RT

    rng = np.random.default_rng(5)
    n = 400_000
    h_nu, h_s, s0 = 3.0, 10.0, 35.0
    R = 5.0 - h_nu * np.log(1 - rng.uniform(size=n) * (1 - np.exp(-(20.0 - 5.0) / h_nu)))
    vc_true = lambda r: 230.0 - 1.7 * (r - 8.122)  # noqa: E731
    vR2 = s0**2 * np.exp(-(R - 8.122) / h_s)
    vphi2_mean = vc_true(R) ** 2 + vR2 * (1.0 - R / h_nu - R / h_s)
    sphi2 = 0.5 * vR2
    vR = np.sqrt(vR2) * rng.standard_normal(n)
    vphi = np.sqrt(vphi2_mean - sphi2) + np.sqrt(sphi2) * rng.standard_normal(n)
    vz = 0.6 * np.sqrt(vR2) * rng.standard_normal(n)
    z = 0.3 * rng.standard_normal(n)
    k = {"R": R, "vR": vR, "vphi": vphi, "vz": vz, "z": z,
         "var_vR": np.zeros(n), "var_vphi": np.zeros(n), "var_vz": np.zeros(n)}
    rg = RT.rings(k, np.ones(n, bool), edges=np.arange(5.0, 18.01, 1.0), n_boot=20)
    vc = RT.jeans_vc(rg, RT.JeansChoice(h_nu=h_nu))
    ok = rg.n > 3000
    d = vc[ok] - vc_true(rg.R[ok])
    assert np.max(np.abs(d)) < 1.0, d
    ve = RT.jeans_vc(rg, RT.JeansChoice(h_nu=h_nu, eilers_convention=True))
    # predicted: v_c^2 drops by <v_R^2> R / (2 h_s) (half the true log slope)
    pred = np.sqrt(vc_true(rg.R) ** 2 - s0**2 * np.exp(-(rg.R - 8.122) / h_s) * rg.R / (2 * h_s))
    de = ve[ok] - pred[ok]
    assert np.max(np.abs(de)) < 1.2, de
    i0 = np.argmin(np.abs(rg.R - 8.1))
    return (f"max |v_c - truth| {np.max(np.abs(d)):.2f} km/s in {ok.sum()} rings; Eilers arithmetic "
            f"{ve[i0] - vc[i0]:+.2f} km/s at R0 (predicted {pred[i0] - vc_true(rg.R[i0]):+.2f})")


@check
def local_dust_layer_fraction():
    """Fraction of the SFD column in front of a star, exponential dust layer
    (h = 125 pc) with the Sun 20.8 pc above the midplane."""
    import local_sample as LS

    f = LS.dust_fraction(np.array([-2.0, -0.5, 0.0, LS.Z_SUN_KPC, 0.5, 2.0]))
    a = 1 - math.exp(-LS.Z_SUN_KPC / 0.125)
    assert abs(f[2] - a / (a + 1)) < 1e-12, f
    assert abs(f[3]) < 1e-12 and abs(f[4] - (1 - math.exp(-(0.5 - LS.Z_SUN_KPC) / 0.125))) < 1e-12, f
    assert np.all(np.diff(f[:3]) < 0) and np.all(np.diff(f[3:]) > 0) and f[0] > 0.999 and f[-1] > 0.999, f
    return f"f(z) at -2, -0.5, 0, z_sun, 0.5, 2 kpc: {np.round(f, 3).tolist()}"


@check
def halo_fit_correlated_likelihood():
    """The rotation-curve likelihood with correlated systematics and a free
    scatter equals a multivariate normal log-density (up to its constant)."""
    from scipy.stats import multivariate_normal

    import halo_fit as H
    import potential as P

    rng = np.random.default_rng(3)
    R = np.linspace(5, 20, 12)
    model = P.MassModel(P.Halo("nfw", 1e12, 10.0))
    v = model.vc(R) + rng.normal(0, 3, R.size)
    err = rng.uniform(0.5, 3.0, R.size)
    A = rng.normal(0, 2.0, (3, R.size))
    sys_cov = A.T @ A
    rc = H.RotationCurve(R, v, err, sys_cov=sys_cov, jitter="free")
    out = []
    for jit in (0.3, 4.0):
        C = np.diag(err**2 + jit**2) + sys_cov
        ref = multivariate_normal(model.vc(R), C).logpdf(v) + 0.5 * R.size * math.log(2 * math.pi)
        got = rc.loglike(model, {"ln_rc_jitter": math.log(jit)})
        assert abs(got - ref) < 1e-8, (got, ref)
        out.append(got)
    return f"log L matches scipy at jitter 0.3 and 4 km/s ({out[0]:.2f}, {out[1]:.2f})"


@check
def halo_einasto_matches_ou2024():
    """Ou et al. (2024)'s Einasto halo (Table 3: M200 = 1.81e11 Msun, c200 =
    13.02, alpha = 0.91) in this project's parametrisation reproduces their
    r200 = 119.35 kpc, r_s = 3.86 kpc, M0 = 0.62e11 Msun and local density
    0.447 GeV/cm^3 (at R0 = 8.178 kpc)."""
    import potential as P

    h = P.Halo("einasto", 1.81e11, 13.02, 0.91)
    r_s = h.rs / (2 / 0.91) ** (1 / 0.91)
    m0 = 4 * math.pi * float(h.density(1e-6 * r_s)) * r_s**3
    rho = float(h.density(8.178)) / 1e9 * P.msun_pc3_to_gev_cm3()
    assert abs(h.r200 - 119.35) < 0.5 and abs(r_s - 3.86) < 0.02, (h.r200, r_s)
    assert abs(m0 / 1e11 - 0.62) < 0.02 and abs(rho - 0.447) < 0.004, (m0, rho)
    return f"r200 {h.r200:.2f} kpc, r_s {r_s:.3f} kpc, M0 {m0 / 1e11:.3f}e11, rho_DM {rho:.4f} GeV/cm^3"


@check
def tracers_jeans_recovers_mock_halo():
    """The distant-tracer likelihood on a mock drawn from an exact, non-Gaussian
    distribution function: tracers nu ~ r^-3.5 between 15 and 300 kpc with
    beta = 0.5 in a flat rotation curve (v_c = 200 km/s), f(E, L) ~
    L^-1 exp(-E / sigma^2). Their tangential speeds are half-Gaussian in
    magnitude, not Gaussian per component as the likelihood assumes; with
    10 km/s errors the fit must still recover v_c and beta."""
    from scipy.optimize import minimize

    import jeans_sph as J
    from config import G_KPC

    rng = np.random.default_rng(5)
    n, vc_true, alpha, beta = 3000, 200.0, 3.5, 0.5
    a1 = 3.0 - alpha  # number per shell ~ r^(2 - alpha)
    r = (15.0**a1 + rng.random(n) * (300.0**a1 - 15.0**a1)) ** (1 / a1)
    s = vc_true / math.sqrt(alpha - 2 * beta)  # sigma_r, from the Jeans equation
    vt, psi = np.abs(rng.normal(0, s, n)), rng.uniform(0, 2 * math.pi, n)
    v = np.column_stack([rng.normal(0, s, n), vt * np.cos(psi), vt * np.sin(psi)])
    v += rng.normal(0, 10.0, v.shape)
    cov = np.broadcast_to(np.eye(3) * 100.0, (n, 3, 3)).copy()

    def nll(q):
        vc, b = q
        if not (50 < vc < 400 and -1 < b < 0.95):
            return 1e12
        s_r2 = J.sigma_r2(r, lambda rr: vc**2 * rr / G_KPC, alpha, b)
        return -J.log_likelihood(v, cov, s_r2, (1 - b) * s_r2)

    vc, b = minimize(nll, [170.0, 0.2], method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-4}).x
    assert abs(vc / vc_true - 1) < 0.03 and abs(b - beta) < 0.06, (vc, b)
    return f"{n} mock tracers: v_c {vc:.1f} (true 200), beta {b:.3f} (true 0.5)"


@check
def earth_numbers_speed_distribution():
    """The Standard Halo Model speed distribution seen from Earth integrates
    to 1, and without the Earth's motion and the escape cut it becomes a
    Maxwellian with mean speed 2 v0 / sqrt(pi)."""
    import earth_numbers as E

    v = np.linspace(0, 544 + 250.5, 40001)
    norm = float(np.trapezoid(E.shm_speed_pdf(v), v))
    assert abs(norm - 1) < 1e-4, norm
    vbar = E.mean_speed(v0=220.0, vesc=5000.0, vE=1e-3)
    assert abs(vbar / (2 * 220 / math.sqrt(math.pi)) - 1) < 1e-4, vbar
    return f"norm {norm:.6f}; Maxwellian limit {vbar:.2f} vs {2 * 220 / math.sqrt(math.pi):.2f} km/s"


@check
def units_gev():
    import potential as P

    v = P.msun_pc3_to_gev_cm3()
    assert 37.9 < v < 38.0
    return f"1 Msun/pc^3 = {v:.4f} GeV/cm^3"


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    sel = [c for c in CHECKS if not argv or any(a in c.__name__ for a in argv)]
    n_fail = 0
    t_all = time.time()
    for fn in sel:
        t0 = time.time()
        try:
            msg = fn()
            print(f"PASS  {fn.__name__:45s} {time.time() - t0:5.1f}s  {msg}")
        except Exception as exc:  # noqa: BLE001
            n_fail += 1
            print(f"FAIL  {fn.__name__:45s} {time.time() - t0:5.1f}s  {exc!r}")
            traceback.print_exc(limit=2)
    print(f"\n{len(sel) - n_fail}/{len(sel)} checks passed in {time.time() - t_all:.0f} s")
    return 1 if n_fail else 0


if __name__ == "__main__":
    raise SystemExit(main())
