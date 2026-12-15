"""Self-checks against exact solutions, other codes and published numbers.

    python test_physics.py          # all checks (~1 min once the numba code is compiled)
    python test_physics.py --quick  # skip the answer-key replay of Sawala et al.'s samples

No pytest needed (the shared venv has none). Each check prints PASS/FAIL.
"""

from __future__ import annotations

import json
import math
import sys
import warnings
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np  # noqa: E402

import config as cfg  # noqa: E402
import coords  # noqa: E402
import halos  # noqa: E402
import inputs  # noqa: E402
import literature  # noqa: E402
import montecarlo as mc  # noqa: E402
import orbits  # noqa: E402
import timing  # noqa: E402

RESULTS: list[tuple[str, bool, str]] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    RESULTS.append((name, bool(ok), detail))
    print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""))


# --- inputs ------------------------------------------------------------------------------------

def test_literature():
    print("Every input quoted from its paper")
    problems = literature.check_all()
    n = sum(len(v.quotes) for v in list(inputs.M.values()) + list(inputs.FACTS.values()))
    check(f"all {n} quoted passages found in the papers' own text", not problems,
          "; ".join(problems[:2]))
    q = inputs.M["M31.dmod.li2021"].quotes[0]
    t = literature.source_text("li2021")
    bad = q.replace("24.407", "24.408")
    check("the check can fail: the same passage with 24.408 for 24.407 is not found",
          literature._norm(q) in t and bad != q and literature._norm(bad) not in t)


# --- coordinates and haloes --------------------------------------------------------------------

def test_coordinates():
    print("Galactocentric coordinates against astropy")
    from astropy import units as u
    from astropy.coordinates import Distance, Galactocentric, SkyCoord, galactocentric_frame_defaults
    galactocentric_frame_defaults.set("v4.0")
    rng = np.random.default_rng(3)
    n = 300
    ra, dec = rng.uniform(0, 360, n), rng.uniform(-89, 89, n)
    dm, pa, pd, vr = rng.uniform(17, 26, n), rng.normal(0, 500, n), rng.normal(0, 500, n), rng.normal(0, 300, n)
    x, v = coords.to_galactocentric(ra, dec, dm, pa, pd, vr)
    g = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, distance=Distance(distmod=dm * u.mag),
                 pm_ra_cosdec=pa * u.uas / u.yr, pm_dec=pd * u.uas / u.yr,
                 radial_velocity=vr * u.km / u.s).transform_to(Galactocentric())
    xa = np.stack([g.x.to_value(u.kpc), g.y.to_value(u.kpc), g.z.to_value(u.kpc)], -1)
    va = np.stack([g.v_x.to_value(u.km / u.s), g.v_y.to_value(u.km / u.s), g.v_z.to_value(u.km / u.s)], -1)
    dx, dv = np.abs(x - xa).max(), np.abs(v - va).max()
    check("positions and velocities equal astropy's 'v4.0' Galactocentric frame", dx < 1e-9 and dv < 1e-8,
          f"max {dx:.1e} kpc, {dv:.1e} km/s")
    # a galaxy at rest in the Galactocentric frame shows only the Sun's reflex motion
    ra31, de31 = coords.sky_position("M31")
    pr, pd_ = coords.solar_reflex_pm(ra31, de31, 24.407)
    d = Distance(distmod=24.407 * u.mag)
    gc = SkyCoord(ra=ra31 * u.deg, dec=de31 * u.deg, distance=d).transform_to(Galactocentric())
    rest = SkyCoord(x=gc.x, y=gc.y, z=gc.z, v_x=0 * u.km / u.s, v_y=0 * u.km / u.s,
                    v_z=0 * u.km / u.s, frame=Galactocentric()).icrs
    ar, ad = rest.pm_ra_cosdec.to_value(u.uas / u.yr), rest.pm_dec.to_value(u.uas / u.yr)
    check("the solar reflex proper motion at M31 equals astropy's", abs(pr - ar) < 1e-6 and abs(pd_ - ad) < 1e-6,
          f"({pr:.3f}, {pd_:.3f}) uas/yr")


def test_halos():
    print("NFW haloes against colossus")
    from colossus.cosmology import cosmology
    from colossus.halo import profile_nfw
    cosmo = cosmology.setCosmology("planck18")
    rng = np.random.default_rng(5)
    worst = 0.0
    for m, c in zip(rng.uniform(1, 200, 40), rng.uniform(4, 20, 40)):
        rs, r200, vmax = halos.nfw_parameters(m, c)
        p = profile_nfw.NFWProfile(M=m * 1e10 * cosmo.h, c=c, z=0.0, mdef="200c")
        worst = max(worst, abs(p.par["rs"] / cosmo.h / rs - 1), abs(p.Vmax()[0] / vmax - 1))
        # mean density inside r200 is 200 rho_crit
        rho_mean = m * 1e10 / (4 / 3 * np.pi * r200**3)
        worst = max(worst, abs(rho_mean / (200 * halos.RHO_CRIT0_H2 * halos.H_PLANCK18**2) - 1))
    check("r_s, V_max and r200 equal colossus' (Planck 2018, 200c)", worst < 1e-12, f"max rel. diff {worst:.1e}")
    x = 2.16258
    check("V_max sits where ln(1+x) = (2x^2 + x)/(1+x)^2", abs(math.log1p(x) - (2 * x * x + x) / (1 + x) ** 2) < 1e-5)


# --- the orbit engine --------------------------------------------------------------------------

def _two_body(m1, m2, sep, vt, physics, vr=0.0):
    pos = np.array([[[0.0, 0, 0], [sep, 0, 0]]])
    vel = np.array([[[0.0, 0, 0], [vr, vt, 0]]])
    mass = np.array([[m1, m2]])
    conc = np.full((1, 2), 10.0)
    rs, r200, vmax = halos.nfw_parameters(mass, conc)
    return orbits.run(pos, vel, mass, conc, rs, r200, vmax, physics, traj_every=1, n_traj=1, threads=1)


def test_kepler():
    print("The orbit engine on problems with known answers")
    G = cfg.G_SAWALA
    m1, m2, a = 100.0, 130.0, 600.0
    vc = math.sqrt(G * (m1 + m2) / a)
    period = 2 * math.pi * math.sqrt(a**3 / (G * (m1 + m2)))
    ph = orbits.Physics(name="kepler", softening=1e-6, df="none", merge_r=0.0,
                        t_end=period * (1 - 1e-9), dt=period / 20000)     # exactly 20,000 steps
    out = _two_body(m1, m2, a, vc, ph)
    tr = out["traj"][0]
    d = np.linalg.norm(tr[:, 1] - tr[:, 0], axis=-1)
    rel = tr[-1, 1] - tr[-1, 0]
    check("a circular Kepler orbit keeps its radius and closes after one period",
          np.ptp(d) / a < 1e-6 and np.linalg.norm(rel - np.array([a, 0, 0])) / a < 1e-5,
          f"radius varies by {np.ptp(d) / a:.1e}, closes to {np.linalg.norm(rel - [a, 0, 0]) / a:.1e}")
    # energy of a softened eccentric orbit over 10 code units, no friction
    ph = orbits.Physics(name="energy", df="none", merge_r=0.0)
    out = _two_body(m1, m2, 700.0, 30.0, ph, vr=-110.0)
    tr = out["traj"][0]
    v_end = out["vel_end"][0]
    # energy from the endpoints: kinetic from vel_end, the start from the input (COM frame)
    mt = m1 + m2

    def energy(p, v):
        vc_ = (m1 * v[0] + m2 * v[1]) / mt
        ke = 0.5 * m1 * np.sum((v[0] - vc_) ** 2) + 0.5 * m2 * np.sum((v[1] - vc_) ** 2)
        r = np.linalg.norm(p[1] - p[0])
        return ke - G * m1 * m2 / math.sqrt(r * r + 20.0**2)

    e0 = energy(np.array([[0, 0, 0], [700.0, 0, 0]]), np.array([[0, 0, 0], [-110.0, 30.0, 0]]))
    e1 = energy(out["pos_end"][0], v_end)
    check("leapfrog conserves the energy of a softened orbit over 10 code units", abs(e1 / e0 - 1) < 1e-4,
          f"relative change {e1 / e0 - 1:.1e}")
    # momentum: gravity and the shared friction cancel in pairs; mergers add masses and momenta
    sc = inputs.SAWALA
    smp = mc.draw(sc, 50)
    ic = mc.initial_conditions(smp, ("MW", "M31", "M33", "LMC"))

    def momentum_error(physics):
        out = orbits.run(ic["pos"], ic["vel"], ic["mass"], ic["conc"], ic["rs"], ic["r200"], ic["vmax"],
                         physics, threads=2)
        worst = 0.0
        for s_ in range(len(ic["mass"])):
            msurv = np.zeros(4)             # absorbed mass travels with the galaxy that absorbed it
            for b in range(4):
                k = b
                while out["rm_step"][s_, k] >= 0:
                    k = out["rm_into"][s_, k]
                msurv[k] += ic["mass"][s_, b]
            alive = out["rm_step"][s_] < 0
            p = (msurv[alive][:, None] * out["vel_end"][s_][alive]).sum(0)
            worst = max(worst, np.abs(p).max() / (ic["mass"][s_].sum() * 100.0))
        return worst, int((out["rm_step"] >= 0).sum())

    e_none, n0 = momentum_error(replace(orbits.SAWALA_PHYSICS, name="nomerge", merge_r=0.0))
    check("gravity plus friction shared between host and satellite conserve momentum",
          e_none < 1e-12 and n0 == 0, f"max |sum m v| / (M x 100 km/s) = {e_none:.1e} over 10 code units")
    e_ref, n1 = momentum_error(replace(orbits.SAWALA_PHYSICS, name="refresh", refresh=True))
    e_saw, n2 = momentum_error(orbits.SAWALA_PHYSICS)
    check("with forces recomputed after each merger, mergers conserve momentum too",
          e_ref < 1e-12 and n1 > 0 and e_saw > 1e-4,
          f"{e_ref:.1e} after {n1} mergers; Sawala et al.'s stale half-kick after a merger: {e_saw:.1e}")
    # extended gravity equals point masses outside r200
    pos = np.array([[[0.0, 0, 0], [500.0, 0, 0]]])
    vel = np.zeros_like(pos)
    mass = np.array([[100.0, 30.0]])
    conc = np.full((1, 2), 10.0)
    rs, r200, vmax = halos.nfw_parameters(mass, conc)
    a1 = orbits.run(pos, vel, mass, conc, rs, r200, vmax, orbits.Physics(name="a", softening=1e-9, df="none", merge_r=0,
                    t_end=1e-6, dt=1e-6), threads=1)["vel_end"]
    a2 = orbits.run(pos, vel, mass, conc, rs, r200, vmax, orbits.Physics(name="b", gravity="nfw", df="none", merge_r=0,
                    t_end=1e-6, dt=1e-6), threads=1)["vel_end"]
    check("extended (NFW) gravity equals point masses beyond r200", np.abs(a1 - a2).max() / np.abs(a1).max() < 1e-9)
    # the cosmological-constant push, with gravity switched off: one kick-drift-kick step by hand
    lam, dt = orbits.LAMBDA_COEFF, 1e-3
    out = orbits.run(pos, vel, mass, conc, rs, r200, vmax,
                     orbits.Physics(name="lam", G=1e-30, df="none", merge_r=0, lam=lam, t_end=dt, dt=dt),
                     threads=1)
    com = 30 * 500.0 / 130
    x0 = 500.0 - com
    v_half = lam * x0 * dt / 2
    expect = v_half + lam * (x0 + v_half * dt) * dt / 2
    check("the Lambda term accelerates away from the centre of mass at Omega_L H0^2 r",
          abs(out["vel_end"][0, 1, 0] / expect - 1) < 1e-12,
          f"{out['vel_end'][0, 1, 0]:.9e} vs {expect:.9e} km/s; Omega_L H0^2 = {lam:.4e} (km/s/kpc)^2")


def test_antifriction():
    """Sawala et al.'s Coulomb logarithm ln(r / eps_sat) turns negative inside eps_sat, so
    Chandrasekhar's 'friction' then pushes. One close passage of a bound pair shows it."""
    print("Friction that pushes: ln(Lambda) < 0 inside eps_sat")
    G = orbits.TRUE_TIME.G                              # the G the runs below integrate with
    m1, m2, c1, c2 = 110.0, 140.0, 7.0, 10.0           # a low-concentration Milky Way: eps_sat = 54.5 kpc
    pos = np.array([[[0.0, 0, 0], [770.0, 0, 0]]])
    vel = np.array([[[0.0, 0, 0], [-110.0, 25.0, 0]]])
    mass, conc = np.array([[m1, m2]]), np.array([[c1, c2]])
    rs, r200, vmax = halos.nfw_parameters(mass, conc)
    eps_sat = 2.2 * rs[0, 0] - 14.0
    mu = m1 * m2 / (m1 + m2)

    def pair_energy(p, v):          # per unit reduced mass, softened point masses as in the model
        vc = (m1 * v[0] + m2 * v[1]) / (m1 + m2)
        ke = 0.5 * m1 * np.sum((v[0] - vc) ** 2) + 0.5 * m2 * np.sum((v[1] - vc) ** 2)
        return (ke - G * m1 * m2 / math.sqrt(np.sum((p[1] - p[0]) ** 2) + 20.0**2)) / mu

    e0 = pair_energy(pos[0], vel[0])
    res = {}
    for key, ph in (("model", replace(orbits.TRUE_TIME, name="af_model", t_end=9.0)),
                    ("floor", replace(orbits.TRUE_TIME, name="af_floor", t_end=9.0, lnl_floor=True)),
                    ("none", replace(orbits.TRUE_TIME, name="af_none", t_end=9.0, df="none"))):
        out = orbits.run(pos, vel, mass, conc, rs, r200, vmax, ph, traj_every=1, n_traj=1, threads=1)
        d = np.linalg.norm(out["traj"][0][:, 1] - out["traj"][0][:, 0], axis=-1)
        merged = bool(out["rm_step"][0].max() >= 0)
        res[key] = (np.nanmin(d), merged, np.nan if merged else pair_energy(out["pos_end"][0], out["vel_end"][0]),
                    d[-1])
    dmin, merged, e1, dend = res["model"]
    check("with the model's ln(Lambda) a bound pair passing just outside 20 kpc ends unbound",
          20.0 < dmin < eps_sat and not merged and e0 < 0 < e1,
          f"closest {dmin:.1f} kpc (eps_sat {eps_sat:.1f}); E/mu {e0:.0f} -> {e1:.0f} (km/s)^2; "
          f"{dend:.0f} kpc apart after {replace(orbits.TRUE_TIME, t_end=9.0).t_end_gyr:.1f} Gyr")
    dmin_f, merged_f, e1_f, _ = res["floor"]
    check("with ln(Lambda) >= 0 friction only takes energy: the same pair stays bound or merges",
          merged_f or e1_f < e0, f"closest {dmin_f:.1f} kpc; " + ("merged" if merged_f else f"E/mu {e0:.0f} -> {e1_f:.0f}"))
    _, merged_n, e1_n, _ = res["none"]
    check("without friction the pair's energy is conserved through the passage",
          not merged_n and abs(e1_n / e0 - 1) < 1e-6, f"relative change {e1_n / e0 - 1:.1e}")


def test_merger_order():
    print("Mergers: the edited-while-walked list, reproduced")
    # three haloes within 20 kpc of each other at the first step; compare with Python's own lists
    rng = np.random.default_rng(11)
    agree = 0
    for trial in range(200):
        n = 4
        p = rng.uniform(-15, 15, (1, n, 3))
        m = rng.uniform(1, 100, (1, n))
        conc = np.full((1, n), 10.0)
        rs, r200, vmax = halos.nfw_parameters(m, conc)
        ph = orbits.Physics(name="m", df="none", G=1e-30, t_end=1e-9, dt=1e-9)   # one step, nothing moves
        out = orbits.run(p, np.zeros_like(p), m, conc, rs, r200, vmax, ph, threads=1)
        # reference: Sawala et al.'s merger loop (galaxies.ipynb), transcribed line by line
        positions, masses, velocities = p[0].copy(), m[0].copy(), np.zeros((n, 3))
        exists = list(range(n))
        into = [-1] * n
        exists_const = exists       # an alias, not a copy: the list shrinks while it is walked
        for l in exists_const:
            for mm in exists_const:
                if l > mm:
                    if np.linalg.norm(positions[l, :] - positions[mm, :], axis=0) < 20.0:
                        if masses[l] > masses[mm]:
                            remove, keep = mm, l
                        else:
                            remove, keep = l, mm
                        if remove in exists:
                            exists.remove(remove)
                            positions[keep] = (masses[keep] * positions[keep] + masses[remove] * positions[remove]) \
                                / (masses[keep] + masses[remove])
                            masses[keep] = masses[keep] + masses[remove]
                            masses[remove] = 0
                            into[remove] = keep
        agree += int(list(out["rm_into"][0]) == into)
    check("who absorbs whom matches Sawala et al.'s list loop in 200 random four-halo pile-ups", agree == 200,
          f"{agree}/200")


def test_sawala_answer_key(quick: bool):
    print("Sawala et al. (2025): sampler, central orbits and stored outcomes")
    expect = {("MW", "M31"): (7306, 7704), ("MW", "M31", "M33"): (6485, 6580),
              ("MW", "M31", "LMC"): (8709, -1), ("MW", "M31", "M33", "LMC"): (8236, 8451)}
    ok = True
    got = []
    for gal, exp in expect.items():
        for sc, e in zip((inputs.SAWALA, inputs.SAWALA_VDM2019), exp):
            smp = mc.draw(sc, 1, clip=1e-6)
            ic = mc.initial_conditions(smp, gal)
            out = orbits.run(ic["pos"], ic["vel"], ic["mass"], ic["conc"], ic["rs"], ic["r200"], ic["vmax"], threads=1)
            out["bodies"] = ic["bodies"]
            idx = int(mc.sawala_summary(out)["idx_merger_M31_MW"][0])
            got.append(idx)
            ok &= idx == e
    check("central-value orbits merge at the notebook's step indices (8 cases)", ok, f"{got}")
    import answer_key as ak
    run = [r for r in ak.runs() if r["n"] == 2500 and r["galaxies"] == ("MW", "M31", "M33", "LMC")
           and r["variant"] == "fiducial" and r["df"] == "proportional" and r["clip"] == 2.0
           and r["softening"] == 20 and r["merge_r"] == 20][0]
    obs, theirs = ak.load(run["stem"])
    samp = ak.check_sampler(run, obs)
    check("our sampler reproduces their 2,500 stored samples of all 26 inputs", samp < 1e-11, f"max rel. diff {samp:.1e}")
    if not quick:
        ours = ak.replicate(run, obs)
        row = ak.compare(run, ours, theirs)["M31_MW"]
        check("their stored MW-M31 outcomes reproduced sample by sample", row["flag_agree"] == 1.0,
              f"{row['ours']:.4f} vs {row['theirs']:.4f}, step equal in {row['index_equal']:.4f}")
    p = cfg.DERIVED_DIR / "answer_key.json"
    if p.exists():
        rows = json.loads(p.read_text())
        worst = min(r["M31_MW"]["flag_agree"] for r in rows)
        check(f"all {len(rows)} stored runs: MW-M31 outcomes agree sample by sample", worst == 1.0,
              f"worst agreement {worst:.5f}")


def test_timing():
    print("Timing argument against published numbers")
    lw = timing.radial_timing(784.0, -130.0, 13.73)
    check("Li & White 2008: 5.32e12 Msun and apocentre 1103 kpc", abs(lw["mass"] / 5.32e12 - 1) < 2e-3
          and abs(lw["r_apo"] - 1103) < 1, f"{lw['mass']:.4e}, {lw['r_apo']:.1f} kpc")
    v = timing.radial_timing(774.0, -109.3, 13.75)
    vt = timing.kepler_timing(774.0, -109.3, 17.0, 13.75)
    check("van der Marel et al. 2012a: 4.23e12 (radial) and 4.27e12 (17 km/s sideways)",
          abs(v["mass"] / 4.23e12 - 1) < 2e-3 and abs(vt["mass"] / 4.27e12 - 1) < 2e-3,
          f"{v['mass']:.4e}, {vt['mass']:.4e}")
    kw = timing.kahn_woltjer_1959()
    check("Kahn & Woltjer 1959: M* > 1.8e12 Msun", abs(kw["mass"] / 1.8e12 - 1) < 0.02, f"{kw['mass']:.3e}")
    lz = timing.lambda_timing(774.0, -109.3, 13.75, lam_gyr2=0.0)
    check("with Lambda = 0 the quadrature equals Kepler", abs(lz["mass"] / v["mass"] - 1) < 1e-8)
    check("with v_t -> 0 the eccentric orbit equals the radial one",
          abs(timing.kepler_timing(774.0, -109.3, 1e-4, 13.75)["mass"] / v["mass"] - 1) < 1e-6)
    # Partridge, Lahav & Hoffman (2013): Omega_L = 0.69, H0 = 67.4, t = 13.81 Gyr
    h0 = 67.4 / 1000.0 * timing.KMS
    lam = 0.69 * h0 * h0
    got = []
    ok = True
    for r, vr, m_ta, m_tal in ((784.0, -130.0, 5.30, 5.95), (770.0, -109.3, 4.17, 4.73)):
        a = timing.radial_timing(r, vr, 13.81)["mass"] / 1e12
        b = timing.lambda_timing(r, vr, 13.81, lam_gyr2=lam)["mass"] / 1e12
        ok &= round(a, 2) == m_ta and round(b, 2) == m_tal
        got.append(f"{a:.3f} -> {b:.3f}")
    check("Partridge et al. 2013: 5.30 -> 5.95 and 4.17 -> 4.73e12 Msun with the cosmological constant", ok,
          "; ".join(got))
    curve_t, curve_r = timing.radial_orbit_curve(v["mass"], v["a"], 20001)
    r_now = np.interp(13.75, curve_t, curve_r)
    check("the radial orbit curve passes through today's separation", abs(r_now - 774.0) < 0.05, f"{r_now:.2f} kpc")


def main(argv=None) -> int:
    quick = "--quick" in (argv or sys.argv[1:])
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    test_literature()
    test_coordinates()
    test_halos()
    test_kepler()
    test_antifriction()
    test_merger_order()
    test_timing()
    test_sawala_answer_key(quick)
    n_fail = sum(not ok for _, ok, _ in RESULTS)
    print(f"\n{len(RESULTS) - n_fail}/{len(RESULTS)} checks passed")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
