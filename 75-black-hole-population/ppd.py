"""What the inferred populations look like: distributions and rates from hyperposterior samples.

For every hyperposterior sample Lambda (ours, or the LVK's GWTC-4.0 samples)
we evaluate the model's own densities on grids and report the median and the
5-95% band across samples:

* dR/dm1 at z = 0.2: merger rate density per unit primary mass,
  R(0.2) p(m1 | Lambda), in Gpc^-3 yr^-1 Msun^-1 (the LVK's standard plot);
* p(q): mass ratio, marginalised over m1;
* spin magnitude p(a) and tilt p(cos t);
* p(chi_eff): by drawing binaries from each sampled population;
* R(z) = R(0) (1 + z)^kappa;
* the fraction of mergers with 8 < m1 < 15 Msun (the "10 Msun peak").
"""

from __future__ import annotations

import math

import numpy as np

import population as pop

M_GRID = np.geomspace(3.0, 300.0, 600)
Q_GRID = np.linspace(0.02, 1.0, 197)
A_GRID = np.linspace(0.0, 1.0, 201)
CT_GRID = np.linspace(-1.0, 1.0, 201)
CHI_EFF_GRID = np.linspace(-1.0, 1.0, 161)
Z_GRID = np.linspace(0.0, 1.5, 151)


def _constants(x, zgrid: pop.ZGrid):
    return pop.setup(np.asarray(x, float), zgrid.l1z, zgrid.dvdz_w)


def mass_ppd(xs: np.ndarray, rates: np.ndarray | None, zgrid: pop.ZGrid,
             m: np.ndarray = M_GRID) -> np.ndarray:
    """p(m1) (or dR/dm1 when ``rates`` at z = 0.2 are given) for each sample."""
    out = np.empty((len(xs), m.size))
    for i, x in enumerate(xs):
        out[i] = pop.p_m1_grid(m, _constants(x, zgrid))
        if rates is not None:
            out[i] *= rates[i]
    return out


def q_ppd(xs: np.ndarray, zgrid: pop.ZGrid, q: np.ndarray = Q_GRID,
          m: np.ndarray = M_GRID) -> np.ndarray:
    """p(q) = int p(q | m1) p(m1) dm1, for each sample."""
    out = np.empty((len(xs), q.size))
    dm = np.gradient(m)
    for i, x in enumerate(xs):
        c = _constants(x, zgrid)
        pm = pop.p_m1_grid(m, c) * dm
        acc = np.zeros(q.size)
        for k in np.nonzero(pm > 1e-12 * pm.max())[0]:
            acc += pm[k] * np.exp(pop.log_p_q_given_m1(q, m[k], c))
        out[i] = acc / max(pm.sum(), 1e-300)
    return out


def spin_ppd(xs: np.ndarray) -> np.ndarray:
    return np.array([pop.spin_magnitude_pdf(A_GRID, x) for x in xs])


def tilt_ppd(xs: np.ndarray) -> np.ndarray:
    return np.array([pop.tilt_pdf(CT_GRID, x) for x in xs])


def rate_of_z(xs: np.ndarray, rates_z02: np.ndarray, z: np.ndarray = Z_GRID) -> np.ndarray:
    kappa = xs[:, pop.IDX["kappa"]]
    r0 = rates_z02 / 1.2 ** kappa
    return r0[:, None] * (1.0 + z[None, :]) ** kappa[:, None]


def draw_binaries(x, zgrid: pop.ZGrid, n: int, rng: np.random.Generator,
                  m: np.ndarray = M_GRID) -> dict:
    """Binaries drawn from one population (m1 by inverse CDF on the grid, then q | m1)."""
    from scipy.stats import truncnorm

    c = _constants(x, zgrid)
    pm = pop.p_m1_grid(m, c)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (pm[1:] + pm[:-1]) * np.diff(m))])
    cdf /= cdf[-1]
    m1 = np.interp(rng.random(n), cdf, m)
    # q | m1: tabulated on a grid of m1 (2% steps); each binary takes the nearest node
    ln_m1 = np.log(m1)
    nodes = np.linspace(ln_m1.min(), ln_m1.max(), max(2, math.ceil(np.ptp(ln_m1) / 0.02) + 1))
    which = np.rint((ln_m1 - nodes[0]) / (nodes[1] - nodes[0])).astype(int)
    nodes = np.exp(nodes)
    q = np.empty(n)
    for k in np.unique(which):
        sel = which == k
        pq = np.exp(pop.log_p_q_given_m1(Q_GRID, nodes[k], c))
        cq = np.concatenate([[0.0], np.cumsum(0.5 * (pq[1:] + pq[:-1]) * np.diff(Q_GRID))])
        if cq[-1] <= 0:
            q[sel] = 1.0
            continue
        q[sel] = np.interp(rng.random(sel.sum()), cq / cq[-1], Q_GRID)
    mu, sig = x[pop.IDX["mu_chi"]], x[pop.IDX["sigma_chi"]]
    a = truncnorm.rvs(-mu / sig, (1 - mu) / sig, loc=mu, scale=sig, size=(2, n),
                      random_state=rng)
    mut, st, zeta = x[pop.IDX["mu_t"]], x[pop.IDX["sigma_t"]], x[pop.IDX["zeta"]]
    aligned = rng.random(n) < zeta
    ct = np.where(aligned[None, :],
                  truncnorm.rvs((-1 - mut) / st, (1 - mut) / st, loc=mut, scale=st,
                                size=(2, n), random_state=rng),
                  rng.uniform(-1, 1, size=(2, n)))
    chi_eff = (a[0] * ct[0] + q * a[1] * ct[1]) / (1 + q)
    return {"m1": m1, "q": q, "a1": a[0], "a2": a[1], "ct1": ct[0], "ct2": ct[1],
            "chi_eff": chi_eff}


def chi_eff_ppd(xs: np.ndarray, zgrid: pop.ZGrid, rng: np.random.Generator,
                n: int = 4000) -> tuple[np.ndarray, np.ndarray]:
    """Histogram density of chi_eff per sample, and per-sample summary numbers."""
    edges = np.linspace(-1, 1, CHI_EFF_GRID.size + 1)
    out = np.empty((len(xs), CHI_EFF_GRID.size))
    stats = np.empty((len(xs), 3))       # mean, fraction negative, std
    for i, x in enumerate(xs):
        b = draw_binaries(x, zgrid, n, rng)
        h, _ = np.histogram(b["chi_eff"], bins=edges, density=True)
        out[i] = h
        stats[i] = (b["chi_eff"].mean(), np.mean(b["chi_eff"] < 0), b["chi_eff"].std())
    return out, stats


def fraction_between(xs: np.ndarray, zgrid: pop.ZGrid, lo: float, hi: float) -> np.ndarray:
    m = np.geomspace(lo, hi, 400)
    return np.array([np.trapezoid(pop.p_m1_grid(m, _constants(x, zgrid)), m) for x in xs])


def bands(a: np.ndarray, axis: int = 0) -> dict:
    p5, p50, p95 = np.nanpercentile(a, [5, 50, 95], axis=axis)
    return {"p05": p5, "median": p50, "p95": p95}


def summarise(v: np.ndarray, digits: int = 2) -> dict:
    p5, p50, p95 = np.percentile(v, [5, 50, 95])
    return {"median": round(float(p50), digits), "p05": round(float(p5), digits),
            "p95": round(float(p95), digits), "plus": round(float(p95 - p50), digits),
            "minus": round(float(p50 - p5), digits)}
