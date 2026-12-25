"""Self-tests of the physics and statistics (plain Python: ``python test_physics.py``).

Each test checks a piece of the analysis against an independent route:
astropy for the cosmology, brute-force numerical integration for the
population model's normalisations, direct Monte Carlo for the prior
transform, and hand-built cases for the likelihood's estimators and for the
reweighting of events.
"""

from __future__ import annotations

import math
import sys
import time

import numpy as np

import population as pop
from cosmology import PLANCK15, FlatLCDM

RNG = np.random.default_rng(12345)
FAILURES: list[str] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    print(f"  [{'ok' if ok else 'FAIL'}] {name}" + (f"  ({detail})" if detail else ""))
    if not ok:
        FAILURES.append(name)


# ---------------------------------------------------------------------------
# Independent (slow, vectorised numpy) implementation of the population model
# ---------------------------------------------------------------------------


def ref_taper(m, mlow, delta):
    m = np.asarray(m, float)
    out = np.where(m > mlow, 1.0, 0.0)
    if delta > 0:
        inside = (m > mlow) & (m < mlow + delta)
        mp = m[inside] - mlow
        with np.errstate(over="ignore"):
            out[inside] = 1.0 / (1.0 + np.exp(delta / mp + delta / (mp - delta)))
    return out


def ref_m1_unnorm(m, th):
    from scipy.stats import truncnorm
    a1, a2, mb, mu1, s1, mu2, s2, mlow, dm1, l0, l1 = th[:11]
    grid = np.geomspace(mlow, 300.0, 400001)
    bp_grid = np.where(grid < mb, (grid / mb) ** (-a1), (grid / mb) ** (-a2))
    nbp = np.trapezoid(bp_grid, grid)
    bp = np.where((m >= mlow) & (m < 300.0), np.where(m < mb, (m / mb) ** (-a1),
                                                       (m / mb) ** (-a2)) / nbp, 0.0)
    g1 = truncnorm.pdf(m, (mlow - mu1) / s1, np.inf, loc=mu1, scale=s1)
    g2 = truncnorm.pdf(m, (mlow - mu2) / s2, np.inf, loc=mu2, scale=s2)
    return (l0 * bp + l1 * g1 + (1 - l0 - l1) * g2) * ref_taper(m, mlow, dm1)


def ref_log_p(m1, q, a1, a2, ct1, ct2, z, th):
    """ln p(m1, q, a1, a2, ct1, ct2, z | Lambda), all normalisations done numerically."""
    from scipy.stats import truncnorm
    mlow = th[7]
    # p(m1): normalise by brute force on a fine grid (dense through the taper)
    g = np.unique(np.concatenate([np.linspace(mlow, mlow + th[8] + 1e-9, 20001),
                                  np.geomspace(mlow + 1e-9, 1000.0, 200001)]))
    z_m1 = np.trapezoid(ref_m1_unnorm(g, th), g)
    lp = np.log(ref_m1_unnorm(m1, th)) - np.log(z_m1)
    # p(q | m1): q^beta S(m1 q), normalised per m1 on a fine q grid
    beta, m2low, dm2 = th[11], th[12], th[13]
    out_q = np.empty(m1.size)
    for k in range(m1.size):
        qg = np.unique(np.concatenate([np.linspace(m2low / m1[k], min(1.0, (m2low + dm2) / m1[k]),
                                                   20001), np.linspace(1e-6, 1.0, 20001)]))
        qg = qg[(qg > 0) & (qg <= 1)]
        f = qg ** beta * ref_taper(qg * m1[k], m2low, dm2)
        nq = np.trapezoid(f, qg)
        with np.errstate(divide="ignore"):
            out_q[k] = beta * np.log(q[k]) + np.log(ref_taper(np.array([q[k] * m1[k]]), m2low,
                                                             dm2)[0]) - np.log(nq)
    lp += out_q
    muc, sc, mut, st, zeta, kappa = th[14:20]
    lp += np.log(truncnorm.pdf(a1, -muc / sc, (1 - muc) / sc, loc=muc, scale=sc))
    lp += np.log(truncnorm.pdf(a2, -muc / sc, (1 - muc) / sc, loc=muc, scale=sc))
    t = truncnorm.pdf(ct1, (-1 - mut) / st, (1 - mut) / st, loc=mut, scale=st) * \
        truncnorm.pdf(ct2, (-1 - mut) / st, (1 - mut) / st, loc=mut, scale=st)
    lp += np.log(zeta * t + (1 - zeta) / 4)
    zg = np.linspace(0, 3.0, 30001)
    pz = PLANCK15.dvc_dz(zg) * (1 + zg) ** (kappa - 1)
    lp += np.log(PLANCK15.dvc_dz(z) * (1 + z) ** (kappa - 1)) - np.log(np.trapezoid(pz, zg))
    return lp


def kernel_log_p(m1, q, a1, a2, ct1, ct2, z, th):
    """The numba kernel plus the hyperparameter-free redshift factors."""
    zg = pop.ZGrid(3.0, n=30001)
    c = pop.setup(np.asarray(th, float), zg.l1z, zg.dvdz_w)
    base = np.log(PLANCK15.dvc_dz(z) * 1e-9) - np.log1p(z)
    return pop.log_p_pop_many(m1, np.log(m1), q, np.log(q), a1, a2, ct1, ct2, np.log1p(z),
                              base, c)


def test_population_model() -> None:
    print("population model vs brute-force normalisation")
    worst, worst_out = 0.0, 0.0
    for trial in range(12):
        th = pop.prior_transform(RNG.random(pop.NDIM))
        th[pop.IDX["sigma_1"]] = max(th[pop.IDX["sigma_1"]], 0.05)
        th[pop.IDX["sigma_2"]] = max(th[pop.IDX["sigma_2"]], 0.05)
        n = 60
        m1 = np.exp(RNG.uniform(np.log(th[7] + 0.01), np.log(150), n))
        m1[:10] = th[7] + RNG.uniform(0.001, th[8] + 0.5, 10)     # through the m1 taper
        q = RNG.uniform(np.minimum(1.0, (th[12] + 1e-3) / m1), 1.0)
        q[10:20] = np.minimum(1.0, (th[12] + RNG.uniform(1e-3, th[13] + 0.5, 10)) / m1[10:20])
        a1, a2 = RNG.uniform(0, 0.99, n), RNG.uniform(0, 0.99, n)
        ct1, ct2 = RNG.uniform(-1, 1, n), RNG.uniform(-1, 1, n)
        z = RNG.uniform(0.01, 2.5, n)
        ref = ref_log_p(m1, q, a1, a2, ct1, ct2, z, th)
        ker = kernel_log_p(m1, q, a1, a2, ct1, ct2, z, th)
        ok = np.isfinite(ref)
        if not np.array_equal(ok, np.isfinite(ker)):
            check(f"support agrees (trial {trial})", False)
            continue
        diff = np.where(ok, np.abs(np.where(ok, ref, 0.0) - np.where(ok, ker, 0.0)), 0.0)
        worst = max(worst, float(np.max(diff[ok], initial=0.0)))
        # away from both tapers the only approximation left is Simpson's rule
        out = ok & (m1 > th[7] + th[8]) & (q * m1 > th[12] + th[13])
        worst_out = max(worst_out, float(np.max(diff[out], initial=0.0)))
    check("ln p agrees with brute force (outside the tapers) to < 1e-5", worst_out < 1e-5,
          f"worst |difference| {worst_out:.1e}")
    check("... and everywhere to < 3e-3 (deep in the m2 taper's tail)", worst < 3e-3,
          f"worst |difference| {worst:.1e}")
    # p(m1) integrates to one and has the right taper shape
    th = np.array([1.7, 4.5, 35, 9.8, 0.7, 32, 4, 5, 4, 0.85, 0.1, 1.2, 3.5, 4, 0.15, 0.15,
                   0.6, 1.0, 0.6, 3.0])
    zg = pop.ZGrid(3.0)
    c = pop.setup(th, zg.l1z, zg.dvdz_w)
    g = np.unique(np.concatenate([np.linspace(5, 9.01, 40001), np.geomspace(9, 1000, 200001)]))
    tot = np.trapezoid(pop.p_m1_grid(g, c), g)
    check("p(m1) integrates to 1", abs(tot - 1) < 1e-5, f"{tot:.7f}")
    qg = np.linspace(1e-4, 1, 200001)
    for m1 in (6.0, 7.5, 12.0, 60.0):
        tq = np.trapezoid(np.exp(pop.log_p_q_given_m1(qg, m1, c)), qg)
        check(f"p(q | m1 = {m1}) integrates to 1", abs(tq - 1) < 1e-4, f"{tq:.6f}")


def test_prior_transform() -> None:
    print("prior transform")
    u = RNG.random((200000, pop.NDIM))
    x = np.array([pop.prior_transform(row) for row in u[:20000]])
    m1l, m2l = x[:, pop.IDX["m1_low"]], x[:, pop.IDX["m2_low"]]
    check("3 <= m2_low <= m1_low <= 10", bool(np.all((3 <= m2l) & (m2l <= m1l) & (m1l <= 10))))
    # uniform over the triangle: m1_low has mean 3 + 7 * 2/3, m2_low mean 3 + 7/3
    check("m1_low ~ triangular (mean 7.667)", abs(m1l.mean() - (3 + 14 / 3)) < 0.03,
          f"{m1l.mean():.3f}")
    check("m2_low marginal mean 5.333", abs(m2l.mean() - (3 + 7 / 3)) < 0.03, f"{m2l.mean():.3f}")
    lam = np.column_stack([x[:, pop.IDX["lambda_0"]], x[:, pop.IDX["lambda_1"]]])
    lam = np.column_stack([lam, 1 - lam.sum(1)])
    check("Dirichlet(1,1,1): each weight has mean 1/3",
          bool(np.all(np.abs(lam.mean(0) - 1 / 3) < 0.01)), str(np.round(lam.mean(0), 3)))
    check("Dirichlet(1,1,1): Var = 1/18", bool(np.all(np.abs(lam.var(0) - 1 / 18) < 0.003)),
          str(np.round(lam.var(0), 4)))
    back = np.array([pop.inverse_prior_transform(r) for r in x[:2000]])
    check("inverse transform round-trips", np.allclose(back, u[:2000], atol=1e-9))


def test_cosmology() -> None:
    print("cosmology vs astropy")
    from astropy.cosmology import FlatLambdaCDM
    import astropy.units as u
    ap = FlatLambdaCDM(H0=67.74, Om0=0.3075)        # no radiation, like ours
    z = np.array([0.01, 0.1, 0.5, 1.0, 2.0, 3.0])
    dl = ap.luminosity_distance(z).to(u.Mpc).value
    dv = (ap.differential_comoving_volume(z) * 4 * np.pi * u.sr).to(u.Mpc ** 3).value
    check("luminosity distance to 1e-6", np.allclose(PLANCK15.luminosity_distance(z), dl,
                                                      rtol=1e-6))
    check("dVc/dz to 1e-6", np.allclose(PLANCK15.dvc_dz(z), dv, rtol=1e-6))
    check("z(d_L) inverts d_L(z)", np.allclose(PLANCK15.z_at_dl(dl), z, rtol=1e-6))
    from astropy.cosmology import Planck15 as AP15
    dv15 = (AP15.differential_comoving_volume(z) * 4 * np.pi * u.sr).to(u.Mpc ** 3).value
    rel = np.max(np.abs(PLANCK15.dvc_dz(z) / dv15 - 1))
    check("astropy's Planck15 (photons + 0.06 eV neutrino) differs by < 0.6% below z = 3",
          rel < 6e-3, f"max {rel:.1e}")
    lal = FlatLCDM(67.90, 0.3065)
    r = lal.dvc_dz(z) / PLANCK15.dvc_dz(z)
    check("LAL vs astropy Planck15 dVc/dz differ by < 1%", bool(np.all(np.abs(r - 1) < 0.01)),
          str(np.round(r, 4)))


def test_estimators() -> None:
    print("likelihood estimators")
    # One event whose 'posterior samples' are draws from N(0, 1) with flat PE
    # prior, a population N(mu, 1): the exact evidence ratio is known.
    # Here we only check the variance formula against repeated experiments.
    n = 400
    reps = 4000
    mu = 0.7
    lnl = np.empty(reps)
    var_pred = np.empty(reps)
    for k in range(reps):
        x = RNG.normal(size=n)
        w = np.exp(-0.5 * (x - mu) ** 2) / math.sqrt(2 * math.pi)
        lnl[k] = np.log(w.mean())
        var_pred[k] = (np.mean(w ** 2) / w.mean() ** 2 - 1) / n
    check("per-event ln L variance estimator matches the scatter",
          abs(var_pred.mean() / lnl.var() - 1) < 0.1,
          f"predicted {var_pred.mean():.2e}, observed {lnl.var():.2e}")
    exact = -0.25 * mu ** 2 - 0.5 * math.log(4 * math.pi)     # ln of int N(x|0,1) N(x|mu,1) dx
    check("Monte Carlo evidence is unbiased (to its own error)",
          abs(np.mean(np.exp(lnl)) / math.exp(exact) - 1) < 0.01)


def test_detector_networks() -> None:
    import config as cfg
    import sensitivity as S

    print("detector networks")
    day = 86400.0
    # hand-built: H on [0, 2) and [3, 5) days, L on [1, 4) days, V on [4.5, 6) days
    segs = {"H1": [[0, 2 * day], [3 * day, 5 * day]], "L1": [[1 * day, 4 * day]],
            "V1": [[4.5 * day, 6 * day]]}
    got = S.combination_days(segs, 0.0, 7 * day)
    want = {"H": 1.5, "HL": 2.0, "L": 1.0, "HV": 0.5, "V": 1.0, "none": 1.0}
    check("combination days of hand-built segments",
          set(got) == set(want) and all(abs(got[k] - v) < 1e-9 for k, v in want.items()),
          str({k: round(v, 3) for k, v in got.items()}))
    t = np.array([0.5, 1.5, 3.5, 4.75, 6.5]) * day
    bits = np.zeros(t.size, int)
    for ifo, sg in segs.items():
        bits |= np.where(S._inside(np.array(sg), t), S.BITS[ifo], 0)
    check("network of single times", [S.network_label(b) for b in bits] ==
          ["H", "HL", "HL", "HV", "none"], str([S.network_label(b) for b in bits]))
    # the GWOSC segments against the GWTC-5.0 introduction paper's own numbers
    # (arXiv:2605.27223, quantities_macros.tex; days)
    paper = {"O3a": {"H1": 129.8, "L1": 138.4, "V1": 139.3, "both": 25.9 + 80.8},
             "O4a": {"H1": 159.8, "L1": 163.5, "both": 126.5},
             "O4b": {"H1": 142.5, "L1": 199.7, "V1": 207.6, "both": 21.6 + 91.1}}
    if not (cfg.SEGMENT_DIR / "O4b_H1_DATA.json").exists():
        print("  (segment lists not downloaded: skipping the comparison with the paper)")
        return
    worst = 0.0
    for run, ref in paper.items():
        d = S.network_durations(run)
        ours = {**d["detector_days"], "both": d["both_ligo_days"]}
        worst = max(worst, max(abs(ours[k] / v - 1) for k, v in ref.items()))
    check("GWOSC data segments reproduce the paper's observing days to 2%", worst < 0.02,
          f"worst difference {100 * worst:.1f}%")


def test_draws() -> None:
    """ppd.draw_binaries (typical masses, chi_eff) against direct integration."""
    import ppd

    print("binaries drawn from a population")
    th = np.array([1.7, 4.5, 35, 9.8, 0.7, 32, 4, 5, 4, 0.85, 0.1, 1.2, 3.5, 4, 0.15, 0.15,
                   0.6, 1.0, 0.6, 3.0])
    b = ppd.draw_binaries(th, pop.ZGrid(3.0), 400000, np.random.default_rng(5))
    g = np.unique(np.concatenate([np.linspace(5, 12, 20001), np.geomspace(12, 300, 20001)]))
    pm = ref_m1_unnorm(g, th)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (pm[1:] + pm[:-1]) * np.diff(g))])
    cdf /= cdf[-1]
    med = float(np.interp(0.5, cdf, g))
    check("median primary", abs(np.median(b["m1"]) / med - 1) < 2e-3,
          f"{np.median(b['m1']):.3f} against {med:.3f}")
    over = 1 - float(np.interp(20.0, g, cdf))
    check("share of primaries above 20 Msun", abs(np.mean(b["m1"] > 20) - over) < 3e-3,
          f"{np.mean(b['m1'] > 20):.4f} against {over:.4f}")
    # P(m2 < 8) = int dm1 p(m1) P(q < 8 / m1 | m1), by quadrature
    mm = np.interp((np.arange(1500) + 0.5) / 1500, cdf, g)
    qg = np.linspace(1e-3, 1, 20001)
    pq = [(qg ** th[11] * ref_taper(qg * m, th[12], th[13])) for m in mm]
    want = np.mean([f[qg < 8 / m].sum() / f.sum() for f, m in zip(pq, mm)])
    check("share of secondaries below 8 Msun", abs(np.mean(b["m1"] * b["q"] < 8) - want) < 5e-3,
          f"{np.mean(b['m1'] * b['q'] < 8):.4f} against {want:.4f}")


def test_population_prior() -> None:
    """The weights that swap an event's default prior for a population (README, section 9)."""
    from scipy.stats import norm

    import analysis

    print("events with a population as the prior")
    th = [np.array([1.7, 4.5, 35, 9.8, 0.7, 32, 4, 5, 4, 0.85, 0.1, 1.2, 3.5, 4, 0.15, 0.15,
                    0.6, 1.0, 0.6, 3.0]),
          np.array([2.2, 6.0, 40, 9.5, 1.0, 34, 5, 4, 3, 0.75, 0.2, 2.0, 3.2, 3, 0.10, 0.25,
                    0.3, 0.8, 0.4, 1.5])]
    n, n_ev = 80, 3
    m1 = np.concatenate([RNG.uniform(8, 14, n), RNG.uniform(60, 130, n),
                         RNG.uniform(1.5, 3.5, n)])                # the last below any black hole
    m1[:3] = 2.0                                                   # three samples below m1_low
    q = np.concatenate([RNG.uniform(0.75, 1, n), RNG.uniform(0.3, 1, n), RNG.uniform(0.9, 1, n)])
    a1, a2 = RNG.uniform(0, 0.99, (2, n_ev * n))
    ct1, ct2 = RNG.uniform(-1, 1, (2, n_ev * n))
    z = RNG.uniform(0.02, 1.5, n_ev * n)
    ln_pe = RNG.normal(0, 1, n_ev * n)                             # any sampling prior will do
    offsets = np.arange(n_ev + 1) * n
    zg = pop.ZGrid(3.0, n=30001)
    base = np.log(PLANCK15.dvc_dz(z) * 1e-9) - np.log1p(z) - ln_pe
    out, want = np.zeros(n_ev * n), np.zeros(n_ev * n)
    for t in th:
        c = pop.setup(t, zg.l1z, zg.dvdz_w)
        pop.add_event_weights(m1, np.log(m1), q, np.log(q), a1, a2, ct1, ct2, np.log1p(z), base,
                              offsets, c, out)
        with np.errstate(divide="ignore", invalid="ignore"):
            lp = ref_log_p(m1[:2 * n], q[:2 * n], a1[:2 * n], a2[:2 * n], ct1[:2 * n],
                           ct2[:2 * n], z[:2 * n], t) - ln_pe[:2 * n]
        for i in range(2):
            w = np.exp(lp[i * n:(i + 1) * n])
            w = np.where(np.isfinite(w), w, 0.0)
            want[i * n:(i + 1) * n] += w / w.sum()
    check("weights equal a brute-force p_pop / prior, normalised per event",
          np.allclose(out, want, rtol=3e-3, atol=1e-12),
          f"worst difference {np.max(np.abs(out - want)):.1e}")
    check("each event's weights add up to the number of population draws",
          np.allclose([out[:n].sum(), out[n:2 * n].sum()], len(th)))
    check("samples outside the population get no weight, not NaN",
          bool(np.all(out[:3] == 0) and np.all(out[2 * n:] == 0)))
    # what it is for: a mass measured as 80 +- 12 with a flat prior, seen with the population
    c = pop.setup(th[0], zg.l1z, zg.dvdz_w)
    x = norm.ppf((np.arange(400000) + 0.5) / 400000, 80, 12)      # evenly spaced: no noise
    x = x[x > 20]
    got = analysis._weighted_percentiles(x, pop.p_m1_grid(x, c))
    g = np.linspace(20, 160, 200001)
    dens = np.exp(-0.5 * ((g - 80) / 12) ** 2) * pop.p_m1_grid(g, c)
    cdf = np.cumsum(dens) / dens.sum()
    exact = [float(np.interp(t, cdf, g)) for t in (0.5, 0.05, 0.95)]
    check("reweighted percentiles equal the product of likelihood and population",
          np.allclose(got, exact, rtol=2e-4),
          "median, 5%, 95%: " + ", ".join(f"{a:.2f} ({b:.2f})" for a, b in zip(got, exact)))
    check("... and the heavy mass moves down, as it must", got[0] < 75)
    # a 90% region in two pieces, 70% and 30% of the points (the histogram's smoothing widens
    # narrow pieces a little, so somewhat more than 90% falls inside)
    xy = np.concatenate([RNG.normal((0, 0), 0.10, (14000, 2)), RNG.normal((1, 1), 0.05, (6000, 2))])
    got = analysis.islands(*xy.T, *xy.T)
    share = np.sort(np.bincount(got, minlength=3)[1:] / len(xy))[::-1]
    check("a 90% region in two pieces is split into them",
          got.max() == 2 and abs(share[0] / share.sum() - 0.7) < 0.02 and 0.88 < share.sum() < 0.95,
          f"shares {np.round(share, 3)}")


def test_inspiral_law() -> None:
    """VT and horizons if only the inspiral counted (sensitivity.py, figures 4 and 5)."""
    import astropy.units as u
    from astropy.cosmology import FlatLambdaCDM
    from scipy.integrate import quad
    from scipy.optimize import brentq

    import config as cfg
    import sensitivity as S

    print("the inspiral law, nearby and in an expanding universe")
    ap = FlatLambdaCDM(H0=67.74, Om0=0.3075)

    def volume(x0, mc):                # everything with d_L / [(1 + z) Mc]^(5/6) < x0, Gpc^3
        def gap(z):
            return ap.luminosity_distance(z).value - x0 * ((1 + z) * mc) ** (5 / 6)
        z1 = brentq(gap, 1e-9, 2.9)
        return quad(lambda z: (ap.differential_comoving_volume(z) * 4 * np.pi * u.sr).to(
            u.Gpc ** 3).value / (1 + z), 0, z1)[0]

    worst = 0.0
    for x0, mc in ((20.0, 10.0), (120.0, 10.0), (120.0, 60.0), (60.0, 30.0)):
        ours = S.law_volumes(np.array([0.0, x0]), mc, z_max=3.0)[0, 0]
        worst = max(worst, abs(ours / volume(x0, mc) - 1))
    check("volumes agree with astropy + root finding to 1e-4", worst < 1e-4, f"{worst:.1e}")
    near = S.law_volumes(np.array([0.0, 0.05]), [10.0, 60.0], z_max=3.0)[:, 0]
    check("nearby it is the textbook law: (60/10)^(5/2) = 88.2",
          abs(near[1] / near[0] / 6 ** 2.5 - 1) < 2e-3, f"{near[1] / near[0]:.2f}")
    d = S.law_distance(120.0, np.array([10.0, 60.0]))
    z = PLANCK15.z_at_dl(d)
    check("equal loudness: d_L / [(1 + z) Mc]^(5/6) is the same at both masses",
          np.allclose(d / ((1 + z) * np.array([10.0, 60.0])) ** (5 / 6), 120.0, rtol=1e-5),
          f"d_L = {d[0]:.0f} and {d[1]:.0f} Mpc")
    if not (cfg.CACHE_DIR / "injections_GWTC-5.0.npz").exists():
        print("  (injections not prepared: skipping the comparison with the measured VT)")
        return
    grid = S.pdet_grid("GWTC-5.0")
    vt = S.vt_interp(grid)
    light = np.array([6.0, 10.0, 15.0, 20.0, 25.0])
    r = S.inspiral_vt(light, "GWTC-5.0") / vt(light)
    check("the law reproduces the measured VT of light binaries to 5%",
          bool(np.all(np.abs(r - 1) < 0.05)), str(np.round(r, 3)))
    law = S.inspiral_vt(np.array([10.0, 60.0]), "GWTC-5.0")
    three = (6 ** 2.5, law[1] / law[0], vt(60.0) / vt(10.0))
    check("VT(60) / VT(10): textbook > expanding universe > measured",
          three[0] > 1.5 * three[1] > 1.5 ** 2 * three[2],
          ", ".join(f"{v:.1f}" for v in three))
    mc, flat = S.vt_evolving("GWTC-5.0", 0.0, z_max=S.Z_REF)
    check("no rate growth gives back the plain VT", np.allclose(flat, vt(mc), rtol=0.05),
          f"worst {np.max(np.abs(flat / vt(mc) - 1)):.1e}")


def test_importance_sampling() -> None:
    """refine.Proposal (the widened mixture SMC starts from) samples and evaluates its own
    density consistently: importance weights against it recover a known posterior from a
    chain that is too narrow. A wrong density would bias every tempering step."""
    print("the starting mixture (importance sampling)")
    from scipy.special import logsumexp

    from refine import Proposal

    rng = np.random.default_rng(11)
    d = 6
    a = rng.normal(size=(d, d))
    cov = a @ a.T / d + 0.3 * np.eye(d)          # a correlated target
    mean = rng.normal(size=d)
    sd = np.sqrt(np.diag(cov))
    chol = np.linalg.cholesky(cov)

    def log_target(v):
        y = np.linalg.solve(chol, (v - mean).T)
        return -0.5 * (y ** 2).sum(axis=0)

    # a "chain" with 60% of the true widths, like an under-converged sampler's
    chain = mean + 0.6 * rng.standard_normal((5000, d)) @ chol.T
    q = Proposal.fit(chain, seed=1)
    v = q.sample(20000, rng)
    lw = log_target(v) - q.logpdf(v)
    w = np.exp(lw - logsumexp(lw))
    m = w @ v
    s = np.sqrt(w @ (v - m) ** 2)
    ess = 1.0 / np.sum(w ** 2)
    check("weighted widths recover the true ones (the chain's were 0.6x) to 5%",
          np.max(np.abs(s / sd - 1)) < 0.05, f"ratios {np.round(s / sd, 3)}, ESS {ess:.0f}")
    c = np.cov(v.T, aweights=w)
    r_true = cov[0, 1] / (sd[0] * sd[1])
    r_got = c[0, 1] / np.sqrt(c[0, 0] * c[1, 1])
    # Monte Carlo scatter of one weighted correlation here is ~0.015 (checked over seeds)
    check("... and the correlations", abs(r_got - r_true) < 0.05,
          f"r01 {r_got:.3f} vs {r_true:.3f}")


def test_smc() -> None:
    """refine.smc, started from a broad 'prior', recovers a two-mode posterior with a hard
    wall: the main mode's widths and the minor mode's weight (the GWTC-4.0 posterior has
    such a minor region, which emcee misses)."""
    print("sequential Monte Carlo")
    from scipy.stats import norm

    from refine import smc

    rng = np.random.default_rng(5)
    d = 10
    a = rng.normal(size=(d, d))
    cov = a @ a.T / d + 0.3 * np.eye(d)
    sd = np.sqrt(np.diag(cov))
    m0 = rng.normal(size=d)
    m1 = m0.copy()
    m1[0] += 6 * sd[0]                           # a minor mode 6 sigma away, 2.5x broader
    w1, k1 = 0.1, 2.5
    l0, l1 = np.linalg.cholesky(cov), np.linalg.cholesky(k1 * cov)
    wall = m0[1] + 0.5 * sd[1]                   # zero density beyond, like the variance cut

    def logn(v, m, chol):
        y = np.linalg.solve(chol, (v - m).T)
        return -0.5 * (y ** 2).sum(axis=0) - np.log(np.diag(chol)).sum()

    def target(v):
        lt = np.logaddexp(np.log(1 - w1) + logn(v, m0, l0), np.log(w1) + logn(v, m1, l1))
        lt[v[:, 1] > wall] = -np.inf
        return lt, np.zeros((len(v), 3))

    class Broad:                                 # a wide logistic "prior", like PriorStart
        s = 4.0

        def sample(self, n, rng):
            u = rng.uniform(size=(n, d))
            return self.s * (np.log(u) - np.log1p(-u))

        def logpdf(self, v):
            z = v / self.s
            return -np.sum(np.logaddexp(0.0, -z) + np.logaddexp(0.0, z), axis=1)

    v, _, info = smc(Broad(), target, 1000, np.random.default_rng(1000), log=None)
    # the wall keeps Phi(0.5) of the main mode and Phi(0.5 / sqrt(2.5)) of the minor one
    f0, f1 = norm.cdf(0.5), norm.cdf(0.5 / np.sqrt(k1))
    expect = w1 * f1 / ((1 - w1) * f0 + w1 * f1)
    minor = v[:, 0] > m0[0] + 3 * sd[0]
    truth = m0 + rng.standard_normal((400000, d)) @ l0.T
    truth = truth[truth[:, 1] < wall]
    ratio = v[~minor].std(axis=0) / truth.std(axis=0)
    shift = (v[~minor].mean(axis=0) - truth.mean(axis=0)) / truth.std(axis=0)
    # with these settings the minor weight scatters by about 0.012 between seeds
    check("SMC finds the minor mode's weight to 0.02", abs(minor.mean() - expect) < 0.02,
          f"{minor.mean():.4f} vs {expect:.4f}, {len(info['stages'])} stages")
    check("... and the main mode's widths to 10%", np.max(np.abs(ratio - 1)) < 0.10,
          f"ratios {np.round(ratio, 3)}")
    check("... and its means to 0.15 sigma", np.max(np.abs(shift)) < 0.15,
          f"shifts {np.round(shift, 3)}")
    check("no particle beyond the wall", bool(np.all(v[:, 1] <= wall)))


def test_smc_resume() -> None:
    """An SMC run interrupted twice (while drawing its starting particles, then during a
    tempering stage) and restarted from its checkpoint ends exactly where an
    uninterrupted run with the same seed does."""
    print("sequential Monte Carlo: resuming after interruptions")
    import json
    import tempfile
    from pathlib import Path

    from refine import smc

    d, n = 4, 400

    def target(v):
        lt = -0.5 * np.sum(((v - 1.0) / 0.3) ** 2, axis=1)
        lt[v[:, 0] > 1.2] = -np.inf                # a wall: 40% of the first draws are beyond
        return lt, np.zeros((len(v), 3))

    class Broad:
        def sample(self, n, rng):
            u = rng.uniform(size=(n, d))
            return 3.0 * (np.log(u) - np.log1p(-u))

        def logpdf(self, v):
            z = v / 3.0
            return -np.sum(np.logaddexp(0.0, -z) + np.logaddexp(0.0, z), axis=1)

    class Stop(Exception):
        pass

    def stops_at(call):
        count = [0]

        def t(v):
            count[0] += 1
            if count[0] == call:
                raise Stop
            return target(v)
        return t

    ref_v, _, ref = smc(Broad(), target, n, np.random.default_rng(7), log=None)
    with tempfile.TemporaryDirectory() as tmp:
        ck = Path(tmp) / "checkpoint.npz"
        phases = []
        # call 2 is the first top-up of the starting draws; call 30 a sweep a few stages in
        for call in (2, 30):
            try:
                smc(Broad(), stops_at(call), n, np.random.default_rng(7), log=None,
                    checkpoint=ck, tag="toy")
            except Stop:
                with np.load(ck) as z:
                    phases.append(json.loads(str(z["meta"]))["phase"])
        v, _, info = smc(Broad(), target, n, np.random.default_rng(7), log=None,
                         checkpoint=ck, tag="toy")
        fresh = smc(Broad(), target, n, np.random.default_rng(7), log=None,
                    checkpoint=ck, tag="a different run")[2]
    check("interrupted while starting, then while tempering", phases == ["start", "tempering"],
          f"checkpoints at the interruptions: {phases}")
    check("the resumed run ends exactly where the uninterrupted one does",
          bool(np.array_equal(v, ref_v)) and info["stages"] == ref["stages"]
          and info["n_evaluations"] == ref["n_evaluations"],
          f"{len(ref['stages'])} stages, {ref['n_evaluations']} evaluations, "
          f"resumed {info['resumes']} times")
    check("a checkpoint of a different run is ignored", fresh["resumes"] == 0)


def test_polish() -> None:
    """refine.polish (Metropolis-Hastings sweeps at b = 1 after tempering) carries an
    over-weighted region's excess back: particles shaped like the two modes of the
    test_smc posterior but with 30% in the minor mode (3-4 times its weight) end with
    the right weight, while particles that already have it stay put. And a polishing
    run interrupted midway resumes exactly. (The same moves with the mixture fitted
    to the particles being moved, as during tempering, drain the minor mode instead:
    9% to 4% in 30 sweeps.)"""
    print("polishing after tempering")
    import json
    import tempfile
    from pathlib import Path

    from scipy.stats import norm

    from refine import polish

    rng = np.random.default_rng(5)
    d = 10
    a = rng.normal(size=(d, d))
    cov = a @ a.T / d + 0.3 * np.eye(d)
    sd = np.sqrt(np.diag(cov))
    m0 = rng.normal(size=d)
    m1 = m0.copy()
    m1[0] += 6 * sd[0]
    w1, k1 = 0.1, 2.5
    l0, l1 = np.linalg.cholesky(cov), np.linalg.cholesky(k1 * cov)
    wall = m0[1] + 0.5 * sd[1]

    def logn(v, m, chol):
        y = np.linalg.solve(chol, (v - m).T)
        return -0.5 * (y ** 2).sum(axis=0) - np.log(np.diag(chol)).sum()

    def target(v):
        lt = np.logaddexp(np.log(1 - w1) + logn(v, m0, l0), np.log(w1) + logn(v, m1, l1))
        lt[v[:, 1] > wall] = -np.inf
        return lt, np.zeros((len(v), 3))

    f0, f1 = norm.cdf(0.5), norm.cdf(0.5 / np.sqrt(k1))
    expect = w1 * f1 / ((1 - w1) * f0 + w1 * f1)

    def draws(m, chol, k, g):
        out = np.empty((0, d))
        while len(out) < k:
            z = m + g.standard_normal((4 * k, d)) @ chol.T
            out = np.vstack([out, z[z[:, 1] < wall]])
        return out[:k]

    def minor(v):
        return {"tail_fraction": float(np.mean(v[:, 0] > m0[0] + 3 * sd[0]))}

    g = np.random.default_rng(6)
    n = 1000
    wrong = np.vstack([draws(m0, l0, 700, g), draws(m1, l1, 300, g)])
    right = np.vstack([draws(m0, l0, n - round(n * expect), g),
                       draws(m1, l1, round(n * expect), g)])
    v, _, _, info = polish(wrong, target, np.random.default_rng(8), 0.3, sweeps=30,
                           track=minor, log=None)
    got = minor(v)["tail_fraction"]
    path = [h["tail_fraction"] for h in info["history"]]
    check("30 sweeps bring a minor mode holding 30% back to its weight (to 0.02)",
          abs(got - expect) < 0.02,
          f"{got:.4f} vs {expect:.4f}; after 0/6/15/24/30 sweeps "
          f"{[round(path[i], 3) for i in (0, 2, 5, 8, 10)]}")
    v2, _, _, _ = polish(right, target, np.random.default_rng(9), 0.3, sweeps=15,
                         track=minor, log=None)
    stay = minor(v2)["tail_fraction"]
    check("... and leave particles that already have it there (to 0.02)",
          abs(stay - expect) < 0.02,
          f"{stay:.4f} after 15 sweeps, from {minor(right)['tail_fraction']:.4f}")

    class Stop(Exception):
        pass

    count = [0]

    def stops(v):
        count[0] += 1
        if count[0] == 9:                          # the second sweep of the third block
            raise Stop
        return target(v)

    ref_v, _, _, ref = polish(wrong, target, np.random.default_rng(10), 0.3, sweeps=9,
                              log=None)
    with tempfile.TemporaryDirectory() as tmp:
        ck = Path(tmp) / "checkpoint.npz"
        try:
            polish(wrong, stops, np.random.default_rng(10), 0.3, sweeps=9, log=None,
                   checkpoint=ck, tag="toy")
        except Stop:
            with np.load(ck) as z:
                done = json.loads(str(z["meta"]))["done"]
        v3, _, _, info3 = polish(wrong, target, np.random.default_rng(10), 0.3, sweeps=9,
                                 log=None, checkpoint=ck, tag="toy")
    check("an interrupted polishing run resumes exactly",
          bool(np.array_equal(v3, ref_v)) and info3["n_evaluations"] == ref["n_evaluations"]
          and info3["resumes"] == 1,
          f"interrupted after {done} of 9 sweeps; {ref['n_evaluations']} evaluations")


def main() -> int:
    t0 = time.time()
    test_cosmology()
    test_prior_transform()
    test_population_model()
    test_estimators()
    test_detector_networks()
    test_draws()
    test_population_prior()
    test_inspiral_law()
    test_importance_sampling()
    test_smc()
    test_smc_resume()
    test_polish()
    print(f"{'ALL PASSED' if not FAILURES else f'{len(FAILURES)} FAILED: {FAILURES}'} "
          f"({time.time() - t0:.0f} s)")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
