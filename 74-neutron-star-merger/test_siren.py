"""Self-checks for the standard-siren and prior machinery, on known answers.

Run with ``python test_siren.py``. No data: the distance samples here are
manufactured, so the right answer is known in advance.

What they guard against:
- the fast H0 posterior (one FFT in log space) drifting from the brute-force
  sum it replaces;
- the analytic velocity likelihood (a Gaussian times a difference of normal
  CDFs) being wrong in a way that still gives a smooth curve;
- the interval summaries quoting the wrong convention (highest-density vs
  equal-tail);
- the Lambda-tilde prior used to reweight to "flat in Lambda-tilde";
- the PE prior: volume-uniform distance, isotropic orientation and sky, and
  the hemisphere split used for the LIGO-only sky run.
"""

from __future__ import annotations

import sys

import numpy as np
from scipy import integrate, stats

import analysis
import pe
import siren

FAILURES: list[str] = []
RNG = np.random.default_rng(4993)


def check(label: str, got: float, expected: float, tol: float, unit: str = "",
          absolute: bool = False) -> None:
    """Assert ``got`` is within ``tol`` of ``expected`` (fractional unless ``absolute``)."""
    err = abs(got - expected) if absolute else (
        abs(got - expected) / abs(expected) if expected else abs(got))
    ok = err <= tol
    if not ok:
        FAILURES.append(label)
    how = f"+/-{tol:g} {unit}" if absolute else f"tol {tol * 100:g}%"
    print(f"  [{'ok  ' if ok else 'FAIL'}] {label:<58} {got:>11.5g} vs {expected:>10.5g} {unit:<5} ({how})")


def truth(label: str, condition: bool) -> None:
    if not condition:
        FAILURES.append(label)
    print(f"  [{'ok  ' if condition else 'FAIL'}] {label}")


def main() -> int:
    print("Velocity likelihood V(u)")
    v_r, s_vr, vp, s_vp, rng_vp = 3327.0, 72.0, 310.0, 150.0, (-1000.0, 1000.0)
    for u in (2500.0, 3017.0, 3600.0):
        num, _ = integrate.quad(lambda x: stats.norm.pdf(v_r, x + u, s_vr) * stats.norm.pdf(vp, x, s_vp),
                                *rng_vp, points=[v_r - u, vp], limit=200)
        got = float(siren.velocity_likelihood(u, v_r=v_r, sigma_vr=s_vr, vp_mean=vp, sigma_vp=s_vp,
                                              vp_range=rng_vp))
        check(f"analytic vs quadrature over v_p, u = {u:.0f} km/s", got, num, 1e-8)
    narrow = siren.velocity_likelihood(3017.0, v_r=v_r, sigma_vr=s_vr, vp_mean=vp, sigma_vp=s_vp,
                                       vp_range=(-100.0, 100.0))
    num, _ = integrate.quad(lambda x: stats.norm.pdf(v_r, x + 3017.0, s_vr) * stats.norm.pdf(vp, x, s_vp),
                            -100.0, 100.0, limit=200)
    check("... and with a narrow v_p range that clips the Gaussian", float(narrow), num, 1e-8)

    print("H0 posterior: FFT in log space vs the direct sum")
    d = RNG.lognormal(np.log(40.0), 0.18, 20000)
    w = RNG.uniform(0.0, 1.0, d.size)
    grid = np.linspace(20.0, 160.0, 1401)
    for label, kw in (("equal weights", {}), ("random weights", dict(weights=w))):
        g1, p1 = siren.h0_posterior_direct(d, grid=grid, **kw)
        g2, p2 = siren.h0_posterior(d, grid=grid, **kw)
        check(f"worst relative difference, {label}", float(np.max(np.abs(p2 - p1)) / p1.max()), 0.0, 1e-4,
              absolute=True)
    s = siren.summarize(*siren.h0_posterior(d, grid=grid))
    truth(f"posterior peaks near v / d = 3017 / 40 = 75 ({s['map']:.1f})", 65 < s["map"] < 85)

    print("Interval summaries on a Gaussian (mean 70, sigma 8)")
    x = np.linspace(0, 200, 40001)
    p = stats.norm.pdf(x, 70, 8)
    s = siren.summarize(x, p)
    check("MAP", s["map"], 70.0, 1e-3, absolute=True)
    check("highest-density 68.3% half-width = 1 sigma", s["map_plus_68"], 8.0, 1e-3)
    check("highest-density 90% half-width = 1.645 sigma", s["map_minus_90"], 8 * 1.6449, 1e-3)
    check("equal-tail 68.3% = highest-density for a symmetric curve", s["median_plus_68"], s["map_plus_68"], 1e-3)
    p_skew = stats.lognorm.pdf(x, 0.3, scale=70)
    s = siren.summarize(x, p_skew)
    check("skewed (lognormal) curve: MAP = scale e^(-s^2)", s["map"], 70 * np.exp(-0.09), 1e-3)
    check("skewed curve: median = scale", s["median"], 70.0, 1e-3)

    print("Kernel density estimate")
    samp = RNG.normal(0.0, 1.0, 50000)
    gk = np.linspace(-5, 5, 1001)
    dens, bw = siren.kde(samp, gk)
    check("KDE of N(0,1) samples at the peak", float(dens[500]), stats.norm.pdf(0) / np.sqrt(1 + bw ** 2), 0.02)
    u = RNG.uniform(-1, 1, 50000)
    gu = np.linspace(-1, 1, 801)
    dens, _ = siren.kde(u, gu, bounds=(-1, 1))
    check("reflection at hard bounds keeps a flat density flat at the edge", float(dens[0]), 0.5, 0.05)

    print("Jet viewing-angle band")
    truth("weight 1 inside, 0 outside 0.25 < theta d / 41 Mpc < 0.45",
          list(siren.jet_weights(np.array([41.0, 41.0, 41.0]), np.cos([0.2, 0.35, 0.5]))) == [0.0, 1.0, 0.0])
    check("viewing angle uses the nearer jet: theta_JN = 150 deg -> 30 deg",
          float(np.degrees(siren.viewing_angle(np.cos(np.radians(150))))), 30.0, 1e-9, "deg", absolute=True)

    print("Lambda-tilde prior induced by flat Lambda1, Lambda2 (analysis.py)")
    import waveforms as wf

    m1, m2, lmax = 1.55, 1.22, 5000.0
    lt = wf.lambda_tilde(m1, m2, RNG.uniform(0, lmax, 2_000_000), RNG.uniform(0, lmax, 2_000_000))
    h, e = np.histogram(lt, bins=40, range=(0, 7000), density=True)
    mid = 0.5 * (e[1:] + e[:-1])
    dens = analysis.lambda_tilde_prior_density(mid, m1, m2, lmax)
    check("analytic trapezoid vs Monte Carlo, worst bin (relative)", float(np.max(np.abs(h - dens)) / dens.max()),
          0.0, 0.02, absolute=True)
    check("prior density integrates to 1", float(np.trapezoid(analysis.lambda_tilde_prior_density(
        np.linspace(0, 12000, 120001), m1, m2, lmax), np.linspace(0, 12000, 120001))), 1.0, 1e-4)

    print("Parameter-estimation prior (pe.prior_transform)")
    u = RNG.uniform(0, 1, (200000, 12))
    th = np.array([pe.prior_transform(row, True) for row in u[:20000]])
    dl, dh = pe.config.PE_DISTANCE_RANGE_MPC
    frac_below_half = ((dh / 2) ** 3 - dl ** 3) / (dh ** 3 - dl ** 3)
    check("distance uniform in volume: P(d < d_max / 2)", float(np.mean(th[:, 6] < dh / 2)), frac_below_half, 0.01,
          absolute=True)
    check("cos(iota) uniform: mean", float(np.mean(th[:, 7])), 0.0, 0.02, absolute=True)
    check("sky isotropic: mean sin(dec)", float(np.mean(th[:, 11])), 0.0, 0.02, absolute=True)
    north = np.array([pe.prior_transform(row, True, +1)[11] for row in u[:5000]])
    south = np.array([pe.prior_transform(row, True, -1)[11] for row in u[:5000]])
    truth("hemisphere +1 keeps sin(dec) in [0, 1], -1 in [-1, 0]",
          north.min() >= 0 and north.max() <= 1 and south.min() >= -1 and south.max() <= 0)
    check("each hemisphere prior is uniform in sin(dec): mean", float(np.mean(north)), 0.5, 0.03)
    q_spin = np.array([pe.prior_transform(row, False)[2] for row in u[:20000, :10]])
    check("aligned-spin prior p(chi) = -ln(|chi|/0.05)/0.1: mean |chi| = 0.05/4", float(np.mean(np.abs(q_spin))),
          0.0125, 0.03)

    print("Evidence-weighted mixture of two hemisphere runs (pe.combine_hemispheres)")
    # Z = (Z_N + Z_S) / 2 when each run's prior is the full prior restricted to one half:
    # a 1-D toy with a two-peaked likelihood on [-1, 1], split at 0
    xs = np.linspace(-1, 1, 200001)
    like = 3.0 * np.exp(-0.5 * ((xs - 0.4) / 0.05) ** 2) + np.exp(-0.5 * ((xs + 0.5) / 0.08) ** 2)
    z_full = np.trapezoid(like * 0.5, xs)                      # flat prior 1/2 on [-1, 1]
    z_n = np.trapezoid(like[xs >= 0] * 1.0, xs[xs >= 0])       # prior 1 on [0, 1]
    z_s = np.trapezoid(like[xs <= 0] * 1.0, xs[xs <= 0])
    check("Z_full = (Z_north + Z_south) / 2", float(z_full), float((z_n + z_s) / 2), 1e-6)
    check("posterior mass north = Z_north / (Z_north + Z_south)",
          float(np.trapezoid(like[xs >= 0], xs[xs >= 0]) / np.trapezoid(like, xs)), float(z_n / (z_n + z_s)), 1e-6)

    print()
    if FAILURES:
        print(f"{len(FAILURES)} CHECK(S) FAILED: {', '.join(FAILURES)}")
        return 1
    print("All siren and prior checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
