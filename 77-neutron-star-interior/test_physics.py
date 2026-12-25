"""Self-checks against exact solutions and published numbers.

    python test_physics.py          # all checks (~2 min)
    python test_physics.py --quick  # skip the slower data checks (NICER KDEs, glitches)

No pytest needed (the shared venv has none). Each check prints PASS/FAIL.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.optimize import minimize_scalar  # noqa: E402

import config as cfg  # noqa: E402
import eos as E  # noqa: E402
import tov  # noqa: E402

RESULTS: list[tuple[str, bool, str]] = []
HBAR = 1.054571817e-27


def check(name: str, ok: bool, detail: str = "") -> None:
    RESULTS.append((name, bool(ok), detail))
    print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""))


# --- the stellar-structure solver --------------------------------------------------------------

def test_exact_solutions():
    print("TOV solver against exact solutions")
    # 1. uniform density: Schwarzschild's interior solution (1916)
    e0 = 7.4e-4  # km^-2, about 1.0e15 g/cm^3
    for y in (0.05, 0.3, 1.0):  # central p / epsilon
        hc = np.log1p(y)
        s = tov.one_star(E.make_incompressible(e0), hc)
        q = (1 + y) / (1 + 3 * y)  # sqrt(1 - 2C)
        c = (1 - q * q) / 2
        r = np.sqrt(3 * c / (4 * np.pi * e0))
        check(f"uniform density, p_c/eps = {y}: M and R exact", abs(s[0] / (c * r) - 1) < 1e-6
              and abs(s[1] / r - 1) < 1e-6,
              f"M {s[0]:.7f} vs {c * r:.7f} km, R {s[1]:.6f} vs {r:.6f} km")
        check(f"uniform density, p_c/eps = {y}: moment of inertia two ways agree",
              abs(s[4] / s[5] - 1) < 1e-6, f"{s[4]:.6f} vs {s[5]:.6f} km^3")
    # 2. Newtonian limit: a light free-neutron star is a Lane-Emden n = 3/2 polytrope
    m_n = cfg.M_NEUTRON_G
    k = (3 * np.pi**2) ** (2 / 3) * HBAR**2 / (5 * m_n ** (8 / 3))  # P = K rho^(5/3), cgs
    xi1, omega = 3.65375374, 2.71405512
    for xc in (0.01, 0.02):
        rho_c = m_n * (xc * m_n * cfg.C_CGS / HBAR) ** 3 / (3 * np.pi**2)
        a = np.sqrt(2.5 * k * rho_c ** (-1 / 3) / (4 * np.pi * cfg.G_CGS))
        r_le = xi1 * a / 1e5
        m_le = 4 * np.pi * a**3 * rho_c * omega * cfg.G_CGS / cfg.C_CGS**2 / 1e5  # km
        s = tov.one_star(E.make_fermi_gas(), 0.5 * np.log1p(xc**2))
        check(f"free neutrons at p_F = {xc} m c: Lane-Emden n = 3/2 radius and mass",
              abs(s[1] / r_le - 1) < 5 * xc**2 and abs(s[0] / m_le - 1) < 5 * xc**2,
              f"R {s[1]:.1f} vs {r_le:.1f} km, M {s[0] / E.MSUN_KM:.5f} vs "
              f"{m_le / E.MSUN_KM:.5f} Msun")


def _ov_independent():
    """Oppenheimer-Volkoff's maximum mass by a separate integration in radius."""
    m_n = cfg.M_NEUTRON_G
    scale = m_n**4 * cfg.C_CGS**5 / (8 * np.pi**2 * HBAR**3) * E.P_CGS_TO_KM  # km^-2

    def eps_p(x):
        sq = np.sqrt(1 + x * x)
        e = scale * (x * (2 * x * x + 1) * sq - np.arcsinh(x))
        p = scale / 3 * (x * (2 * x * x - 3) * sq + 3 * np.arcsinh(x))
        return e, p

    def mass_radius(xc):
        def rhs(r, s):
            x, m = s
            e, p = eps_p(max(x, 1e-12))
            dpdx = 8 / 3 * scale * x**4 / np.sqrt(1 + x * x)
            dpdr = -(e + p) * (m + 4 * np.pi * r**3 * p) / (r * (r - 2 * m))
            return [dpdr / dpdx, 4 * np.pi * r * r * e]
        ev = lambda r, s: s[0] - 1e-5  # noqa: E731  (p ~ x^5: 1e-25 of the centre)
        ev.terminal = True
        r0 = 1e-6
        e0, _ = eps_p(xc)
        sol = solve_ivp(rhs, (r0, 100.0), [xc, 4 / 3 * np.pi * r0**3 * e0], events=ev,
                        rtol=1e-10, atol=1e-13, method="DOP853")
        return sol.y_events[0][0][1], sol.t_events[0][0]

    res = minimize_scalar(lambda lx: -mass_radius(np.exp(lx))[0], bounds=(-1, 2.5),
                          method="bounded", options=dict(xatol=1e-6))
    m, r = mass_radius(np.exp(res.x))
    return m / E.MSUN_KM, r


def test_ov1939():
    print("Oppenheimer & Volkoff 1939")
    fam = tov.family(E.make_fermi_gas(), n=80)
    m_ind, r_ind = _ov_independent()
    check("free neutron gas: M_max matches an independent integration in r",
          abs(fam.m_max / m_ind - 1) < 2e-4, f"{fam.m_max:.5f} vs {m_ind:.5f} Msun")
    check("free neutron gas: radius at M_max matches", abs(fam.r_at_mmax - r_ind) < 0.02,
          f"{fam.r_at_mmax:.3f} vs {r_ind:.3f} km")
    check("OV's 0.71 Msun", round(fam.m_max, 2) == 0.71, f"{fam.m_max:.4f}")


def test_causal_limit():
    print("Causality limit on compactness")
    # p = eps - eps0 (c_s = c): the most compact star any causal EOS allows (G = c = eps0 = 1)
    def star(pc):
        def rhs(r, y):
            p, m = y
            return [-(2 * p + 1) * (m + 4 * np.pi * r**3 * p) / (r * (r - 2 * m)),
                    4 * np.pi * r * r * (p + 1)]
        ev = lambda r, y: y[0]  # noqa: E731
        ev.terminal = True
        r0 = 1e-6
        s = solve_ivp(rhs, (r0, 10), [pc, 4 / 3 * np.pi * r0**3 * (pc + 1)], events=ev,
                      rtol=1e-11, atol=1e-14)
        return s.y_events[0][0][1], s.t_events[0][0]
    res = minimize_scalar(lambda lp: -star(10**lp)[0], bounds=(-1, 2), method="bounded",
                          options=dict(xatol=1e-7))
    m, r = star(10**res.x)
    import figures
    check("maximally compact causal star: R = 2.8245 GM/c^2 (Koranda et al. 1997)",
          abs(r / m - figures.RCAUSAL_GM) < 5e-4, f"R/M = {r / m:.4f}, 2M/R = {2 * m / r:.4f}")


def test_i_love():
    print("I-Love universal relation (Yagi & Yunes 2013)")
    a, b, c, d, e = 1.47, 0.0817, 0.0149, 2.87e-4, -3.64e-5
    worst = 0.0
    for name in ("SLY", "AP4", "MPA1", "H4", "MS1"):
        eos = E.make_lalsuite(name)
        for hc in np.linspace(0.12, 0.35, 6):
            s = tov.one_star(eos, hc)
            if s[0] / E.MSUN_KM < 1.0:
                continue
            ibar = s[4] / s[0] ** 3
            ll = np.log(s[2])
            fit = np.exp(a + b * ll + c * ll**2 + d * ll**3 + e * ll**4)
            worst = max(worst, abs(ibar / fit - 1))
    check("dimensionless I vs Lambda within 1% of the fit for 5 EOS, 1-2.8 Msun",
          worst < 0.01, f"worst {100 * worst:.2f}%")


def test_read2009():
    print("Read et al. 2009, Table III (piecewise-polytrope fits)")
    table = E.read2009_table()
    worst_m, worst_r = 0.0, 0.0
    for name in ("SLy", "AP4", "MPA1", "ENG", "H4", "MS1", "WFF1"):
        ref = table[name]
        eos = E.make_pp(ref["logp1"], ref["g1"], ref["g2"], ref["g3"])
        fam = tov.family(eos, n=60)
        d = tov.dense(fam, n=400)
        m_fit = ref["mmax"] * (1 + ref["mmax_pct"] / 100)
        r_fit = ref["r14"] * (1 + ref["r14_pct"] / 100)
        worst_m = max(worst_m, abs(fam.m_max / m_fit - 1))
        worst_r = max(worst_r, abs(d.at_mass(1.4, "r") / r_fit - 1))
    check("M_max of 7 fits within 0.1% of Read's", worst_m < 1e-3, f"worst {100 * worst_m:.3f}%")
    check("R1.4 of 7 fits within 0.15% of Read's", worst_r < 1.5e-3,
          f"worst {100 * worst_r:.3f}%")


# --- data and likelihoods -----------------------------------------------------------------------

def test_gw170817():
    print("GW170817")
    import gw170817 as gw
    df = gw.load_pe("low")
    s = gw.lambda_tilde_summary(df)
    lo, hi = s["flat_marginal_lvk"]["hpd90"]
    check("Lambda-tilde 90% HPD with LIGO/Virgo's flat prior: 70-720 (Abbott+2019)",
          abs(lo - 70) < 15 and abs(hi - 720) < 20, f"{lo:.0f}-{hi:.0f}")
    check("source-frame chirp mass 1.186 Msun", abs(df["mc"].median() - 1.186) < 1e-3,
          f"{df['mc'].median():.4f}")
    chk = gw.lvk_eos_check(n=40)
    dr = np.abs(chk[["dr1_km", "dr2_km"]].to_numpy()).max()
    dl = np.abs(chk[["dlam1_pct", "dlam2_pct"]].to_numpy()).max()
    dm = np.abs(chk[["dm1_pct", "dm2_pct"]].to_numpy()).max()
    check("LIGO/Virgo spectral EOS rebuilt (40 samples): R within 10 m, Lambda within 1%, "
          "M within 0.05%", dr < 0.01 and dl < 1.0 and dm < 0.05,
          f"worst dR {1e3 * dr:.1f} m, dLambda {dl:.2f}%, dM {dm:.3f}%")


def test_lvk_prior():
    print("Our GW likelihood under LIGO/Virgo's own prior")
    import json
    path = cfg.DERIVED_DIR / "lvk_prior_reweight.json"
    if not path.exists():
        check("spectral-prior reweighting present", False, "run lvk_prior_check.py first")
        return
    s = json.loads(path.read_text())["summary"]
    lo, med, hi = s["r14"]["posterior"]
    check("their spectral prior x our likelihood gives their R = 11.9 +/- 1.4 km",
          abs(med - 11.9) < 0.4 and abs((hi - lo) / 2 - 1.4) < 0.4,
          f"R1.4 {med:.2f} ({lo:.2f}-{hi:.2f}), n_eff {s['n_eff']:.0f}")


def test_masses():
    print("Radio masses")
    import masses
    f = masses.fonseca_j0740()
    cdf = np.cumsum(f["pdf"]) * np.gradient(f["m"])
    cdf /= cdf[-1]
    q = [np.interp(p, cdf, f["m"]) for p in (0.16, 0.5, 0.84)]
    check("J0740+6620 grid PDF: 2.08 +/- 0.07 Msun (Fonseca+2021)",
          abs(q[1] - 2.08) < 0.005 and abs(q[2] - q[1] - 0.07) < 0.005
          and abs(q[1] - q[0] - 0.07) < 0.005, f"{q[1]:.3f} +{q[2] - q[1]:.3f}/-{q[1] - q[0]:.3f}")


def test_nicer():
    print("NICER posteriors")
    import nicer
    for key in ("J0030_kini26", "J0740_salmi24", "J0437_choudhury24", "J0030_miller19"):
        post = nicer.posterior(key)
        s = post.summary()
        pub = post.src["published"]
        dr, dm = abs(s["r"][0] - pub["r"][0]), abs(s["m"][0] - pub["m"][0])
        check(f"{key}: medians as published", dr < 0.02 and dm < 0.006,
              f"R {s['r'][0]:.2f} vs {pub['r'][0]}, M {s['m'][0]:.3f} vs {pub['m'][0]}")
    post = nicer.posterior("J0030_kini26")
    c = nicer.load_contour("J0030_kini26")
    inside = post.kde.mass_inside(c[:, 0], c[:, 1])
    check("KDE holds 66-69% inside the published 68% contour (J0030, Kini+2026)",
          0.66 < inside < 0.69, f"{inside:.3f}")


def test_glitches():
    print("Glitches")
    import glitches as G
    df = G.catalogue()
    sd = G.size_distribution(df)
    check("glitch sizes: the information criterion picks two groups", sd["frac"]["best"] == 2,
          f"peaks at {', '.join(f'{10**m:.1e}' for m in sd['frac']['fits'][2]['means'])}")
    v = G.vela(df)
    check("Vela: glitches return 1.5-1.75% of the spin-down (Link+1999: 1.4%, Chamel 2013: 1.6%)",
          0.015 < v["g_all"] < 0.0175, f"G = {100 * v['g_all']:.2f}%")
    a = v["lel_window"]["a_per_yr"]
    check("Vela 1969-1996 activity within 12% of Link+1999's 6.44e-7/yr (known +9% offset)",
          abs(a / 6.44e-7 - 1) < 0.12, f"{a:.3e}/yr")
    j = G.j0537(df)["all"]
    check("J0537-6910: wait vs size slope as Antonopoulou+2018 (5.17 d/uHz)",
          abs(j["slope_d_per_uhz"] - 5.17) < 3 * j["slope_err"],
          f"{j['slope_d_per_uhz']:.2f} +/- {j['slope_err']:.2f}")
    pr = G.pooled_ratio(G.population_activity(df))
    check("population: glitches return ~1% of spin-down (Fuentes+2017: 1.2 +/- 0.1%)",
          abs(pr["ratio"] - 0.012) < 2 * np.hypot(pr["err"], 0.001),
          f"{100 * pr['ratio']:.2f} +/- {100 * pr['err']:.2f}%")


def test_posteriors():
    print("Posteriors")
    import posterior as P
    for sc, cs_max in (("xpsi_now", 1.0), ("im_now", 1.0), ("gw_lvk", 1.21)):
        path = cfg.DERIVED_DIR / f"posterior_{sc}.npz"
        if not path.exists():
            check(f"{sc}: posterior file present", False, "run analysis.py first")
            continue
        post = P.load(sc)
        check(f"{sc}: every draw causal (c_s^2 <= {cs_max})",
              np.nanmax(post["cs2_max"]) <= cs_max + 1e-6, f"max {np.nanmax(post['cs2_max']):.4f}")
        check(f"{sc}: every draw supports 1 Msun", np.nanmin(post["m_max"]) >= 1.0,
              f"min M_TOV {np.nanmin(post['m_max']):.3f}")
    import glitches as G
    need = G.required_crust_fraction(0.0163)
    check("glitch requirement: G/(1+G), times 5.1 with entrainment",
          abs(need["no_entrainment"] - 0.0163 / 1.0163) < 1e-12
          and abs(need["entrainment"] - 5.1 * 0.0163 / 1.0163) < 1e-12)


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    quick = "--quick" in argv
    test_exact_solutions()
    test_ov1939()
    test_causal_limit()
    test_i_love()
    test_read2009()
    test_gw170817()
    test_lvk_prior()
    test_masses()
    if not quick:
        test_nicer()
        test_glitches()
    test_posteriors()
    n_fail = sum(not ok for _, ok, _ in RESULTS)
    print(f"\n{len(RESULTS) - n_fail}/{len(RESULTS)} checks passed")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
