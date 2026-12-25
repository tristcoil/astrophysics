"""Two kinds of burst: fitting the distribution of durations.

T90 is the time in which a burst's counts climb from 5% to 95% of its total.
Plotted on a logarithmic axis, the T90 values of thousands of bursts make two
humps, one around a fraction of a second and one around half a minute. A sum of
Gaussians in log T90 (a "mixture") describes them, and the fit says how many
humps the data need and where one kind of burst gives way to the other.

Three different "dividing lines" are often confused:

* the classic 2 s of Kouveliotou et al. (1993), read off BATSE's histogram;
* the **dip**: the duration where the fitted distribution has its minimum;
* the **crossover**: the duration where a burst is equally likely to belong to
  either component (the two weighted components are equal). Because the long
  component holds three quarters of the bursts, its tail outweighs the short
  bump before the dip, so the crossover lies at longer durations than the dip.

Fits are done with and without the catalogue's T90 uncertainties. With them,
each burst's measured log T90 is treated as the true value blurred by its own
error ("extreme deconvolution", Bovy, Hogg & Roweis 2011): the components'
widths are then the intrinsic spreads. All fits here are maximum likelihood by
expectation-maximization with many random restarts; BIC (Bayesian information
criterion, lower is better) picks the number of components.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import optimize, special, stats

from config import CROSSOVER_N_BOOT, MIXTURE_K, MIXTURE_N_INIT

LOG_2PI = np.log(2.0 * np.pi)
VAR_FLOOR = 1e-6  # (dex)^2; keeps a component from collapsing onto one burst


# ---------------------------------------------------------------------------
# Gaussian mixtures in one dimension, optionally deconvolving measurement errors
# ---------------------------------------------------------------------------


@dataclass
class Mixture1D:
    weights: np.ndarray
    means: np.ndarray
    sigmas: np.ndarray  # intrinsic widths (the measurement errors are not in them)
    loglike: float
    n: int
    deconvolved: bool
    n_iter: int = 0
    extra: dict = field(default_factory=dict)

    @property
    def k(self) -> int:
        return len(self.weights)

    @property
    def n_params(self) -> int:
        return 3 * self.k - 1

    @property
    def bic(self) -> float:
        return -2.0 * self.loglike + self.n_params * np.log(self.n)

    @property
    def aic(self) -> float:
        return -2.0 * self.loglike + 2.0 * self.n_params

    def component_pdf(self, x, j: int, err: float = 0.0) -> np.ndarray:
        s = np.sqrt(self.sigmas[j] ** 2 + err ** 2)
        return self.weights[j] * stats.norm.pdf(x, self.means[j], s)

    def pdf(self, x, err: float = 0.0) -> np.ndarray:
        return sum(self.component_pdf(x, j, err) for j in range(self.k))

    def as_dict(self) -> dict:
        return {"k": self.k, "weights": self.weights.tolist(), "means_log10_s": self.means.tolist(),
                "sigmas_dex": self.sigmas.tolist(),
                "medians_s": (10 ** self.means).tolist(), "loglike": self.loglike,
                "bic": self.bic, "aic": self.aic, "n": self.n, "deconvolved": self.deconvolved}


def _log_resp(x, err2, w, mu, var):
    """log of w_j N(x_i | mu_j, var_j + err2_i), shape (n, k)."""
    t = var[None, :] + err2[:, None]
    return (np.log(w)[None, :] - 0.5 * (LOG_2PI + np.log(t))
            - 0.5 * (x[:, None] - mu[None, :]) ** 2 / t)


def _em(x, err2, w, mu, var, max_iter, tol):
    ll_old = -np.inf
    for it in range(1, max_iter + 1):
        lr = _log_resp(x, err2, w, mu, var)
        lse = special.logsumexp(lr, axis=1)
        ll = float(lse.sum())
        r = np.exp(lr - lse[:, None])
        nk = r.sum(0)
        if np.any(nk < 1e-8 * len(x)):
            return w, mu, var, -np.inf, it  # an empty component: discard this start
        t = var[None, :] + err2[:, None]
        # Extreme-deconvolution update (Bovy et al. 2011, eqs. 16-18); with no
        # errors b = x and B = 0, and it is ordinary EM.
        b = mu[None, :] + var[None, :] / t * (x[:, None] - mu[None, :])
        big_b = var[None, :] - var[None, :] ** 2 / t
        w = nk / len(x)
        mu = (r * b).sum(0) / nk
        var = np.maximum((r * ((b - mu[None, :]) ** 2 + big_b)).sum(0) / nk, VAR_FLOOR)
        if ll - ll_old < tol * abs(ll):
            break
        ll_old = ll
    # Final likelihood at the returned parameters.
    ll = float(special.logsumexp(_log_resp(x, err2, w, mu, var), axis=1).sum())
    return w, mu, var, ll, it


def _loglike(x, err2, w, mu, var) -> float:
    return float(special.logsumexp(_log_resp(x, err2, w, mu, var), axis=1).sum())


def _polish(x, err2, w, mu, var):
    """Finish an EM solution with a quasi-Newton step on the full likelihood.

    EM creeps toward the maximum when components overlap; from close by,
    L-BFGS on (softmax weights, means, log widths) gets there in a few dozen
    steps.
    """
    k = len(w)

    def unpack(p):
        a = np.concatenate([[0.0], p[: k - 1]])
        ww = np.exp(a - special.logsumexp(a))
        return ww, p[k - 1: 2 * k - 1], np.exp(2 * p[2 * k - 1:])

    def nll(p):
        ww, m, v = unpack(p)
        if np.any(v < VAR_FLOOR):
            return 1e300
        val = -_loglike(x, err2, ww, m, v)
        return val if np.isfinite(val) else 1e300

    p0 = np.concatenate([np.log(w[1:] / w[0]), mu, 0.5 * np.log(var)])
    r = optimize.minimize(nll, p0, method="L-BFGS-B", options={"maxiter": 500, "ftol": 1e-14, "gtol": 1e-8})
    ww, m, v = unpack(r.x)
    return ww, m, v, -float(r.fun)


def fit_mixture_1d(x, k: int, err=None, *, n_init: int = MIXTURE_N_INIT, rng=None,
                   init: Mixture1D | None = None, max_iter: int = 500,
                   tol: float = 1e-8) -> Mixture1D:
    """Maximum-likelihood mixture of k Gaussians, best of several starts.

    `err` (same length as x) are 1-sigma measurement errors to deconvolve.
    `init` adds a start from an earlier fit (used by the bootstrap).
    Each start runs EM to a loose tolerance; the best is then polished to
    the exact maximum. Components are returned sorted by mean.
    """
    x = np.asarray(x, float)
    err2 = np.zeros_like(x) if err is None else np.asarray(err, float) ** 2
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(err2))):
        raise ValueError("non-finite input")
    rng = np.random.default_rng(0) if rng is None else rng
    starts = []
    if init is not None:
        starts.append((init.weights.copy(), init.means.copy(), init.sigmas.copy() ** 2))
    qs = np.quantile(x, (np.arange(k) + 0.5) / k)
    starts.append((np.full(k, 1.0 / k), qs, np.full(k, np.var(x) / k)))
    for _ in range(n_init):
        mu0 = np.sort(rng.choice(x, size=k, replace=False))
        starts.append((rng.dirichlet(np.ones(k) * 5), mu0, np.full(k, np.var(x)) * rng.uniform(0.2, 1, k)))
    best = None
    for w0, mu0, var0 in starts:
        w, mu, var, ll, it = _em(x, err2, w0, mu0, var0, max_iter, tol)
        if np.isfinite(ll) and (best is None or ll > best[3]):
            best = (w, mu, var, ll, it)
    if best is None:
        raise RuntimeError("every start collapsed")
    w, mu, var, ll, it = best
    w2, mu2, var2, ll2 = _polish(x, err2, w, mu, var)
    if np.isfinite(ll2) and ll2 >= ll and np.all(w2 > 0):
        w, mu, var, ll = w2, mu2, var2, ll2
    o = np.argsort(mu)
    return Mixture1D(w[o], mu[o], np.sqrt(var[o]), ll, len(x), err is not None, it)


# ---------------------------------------------------------------------------
# Where does one kind give way to the other?
# ---------------------------------------------------------------------------


def crossover_log10(m: Mixture1D, a: int = 0, b: int = 1, err: float = 0.0) -> float:
    """log10 T90 where the weighted components a and b are equal, between their means.

    `err` adds a measurement error to both components (for classifying a
    single burst measured to that precision); 0 gives the intrinsic crossover.
    """
    def f(x):
        return np.log(m.component_pdf(x, a, err)) - np.log(m.component_pdf(x, b, err))

    lo, hi = m.means[a], m.means[b]
    fl, fh = f(lo), f(hi)
    if not (np.isfinite(fl) and np.isfinite(fh)) or fl * fh > 0:
        return float("nan")
    return float(optimize.brentq(f, lo, hi, xtol=1e-10))


def dip_log10(m: Mixture1D, a: int = 0, b: int = 1) -> float:
    """log10 T90 of the minimum of the whole fitted density between two means (if any)."""
    lo, hi = m.means[a], m.means[b]
    res = optimize.minimize_scalar(lambda x: m.pdf(x), bounds=(lo, hi), method="bounded",
                                   options={"xatol": 1e-9})
    x = float(res.x)
    # A true minimum, not just the lower end of a monotonic stretch.
    if x - lo < 1e-6 or hi - x < 1e-6:
        return float("nan")
    return x


def short_fraction(m: Mixture1D) -> float:
    return float(m.weights[0])


def crossover_bootstrap(x, err=None, *, n_boot: int = CROSSOVER_N_BOOT, rng=None,
                        best: Mixture1D | None = None) -> dict:
    """Resample the bursts with replacement and refit two components each time."""
    x = np.asarray(x, float)
    rng = np.random.default_rng(1) if rng is None else rng
    if best is None:
        best = fit_mixture_1d(x, 2, err, rng=rng)
    xs, dips, wshort = [], [], []
    for _ in range(n_boot):
        idx = rng.integers(0, len(x), len(x))
        e = None if err is None else np.asarray(err)[idx]
        m = fit_mixture_1d(x[idx], 2, e, n_init=1, rng=rng, init=best)
        xs.append(crossover_log10(m))
        dips.append(dip_log10(m))
        wshort.append(m.weights[0])
    xs, dips = np.array(xs), np.array(dips)
    q = lambda a: np.nanpercentile(a, [16, 50, 84]).tolist()  # noqa: E731
    return {"crossover_s_q16_50_84": (10 ** np.array(q(xs))).tolist(),
            "dip_s_q16_50_84": (10 ** np.array(q(dips))).tolist(),
            "short_weight_q16_50_84": q(np.array(wshort)),
            "n_boot": n_boot, "n_without_dip": int(np.sum(~np.isfinite(dips)))}


# ---------------------------------------------------------------------------
# Skewed components (Tarnopolski 2019): two lopsided humps instead of three?
# ---------------------------------------------------------------------------


def _skewnorm_logpdf(x, xi, omega, alpha):
    z = (x - xi) / omega
    return np.log(2.0) - np.log(omega) + stats.norm.logpdf(z) + special.log_ndtr(alpha * z)


@dataclass
class SkewMixture:
    weights: np.ndarray
    xi: np.ndarray
    omega: np.ndarray
    alpha: np.ndarray
    loglike: float
    n: int

    @property
    def k(self) -> int:
        return len(self.weights)

    @property
    def n_params(self) -> int:
        return 4 * self.k - 1

    @property
    def bic(self) -> float:
        return -2.0 * self.loglike + self.n_params * np.log(self.n)

    @property
    def aic(self) -> float:
        return -2.0 * self.loglike + 2.0 * self.n_params

    def component_pdf(self, x, j):
        return self.weights[j] * np.exp(_skewnorm_logpdf(np.asarray(x, float), self.xi[j],
                                                         self.omega[j], self.alpha[j]))

    def pdf(self, x):
        return sum(self.component_pdf(x, j) for j in range(self.k))

    def mode(self, j) -> float:
        r = optimize.minimize_scalar(lambda x: -self.component_pdf(x, j),
                                     bounds=(self.xi[j] - 3 * self.omega[j], self.xi[j] + 3 * self.omega[j]),
                                     method="bounded")
        return float(r.x)

    def as_dict(self) -> dict:
        return {"k": self.k, "weights": self.weights.tolist(), "xi": self.xi.tolist(),
                "omega": self.omega.tolist(), "alpha": self.alpha.tolist(),
                "modes_s": [10 ** self.mode(j) for j in range(self.k)],
                "loglike": self.loglike, "bic": self.bic, "aic": self.aic, "n": self.n}


def fit_skew_mixture_2(x, start: Mixture1D, rng=None, n_starts: int = 12) -> SkewMixture:
    """Two skew-normal components, maximum likelihood from several starts."""
    x = np.asarray(x, float)
    rng = np.random.default_rng(2) if rng is None else rng

    def unpack(p):
        w0 = special.expit(p[0])
        return (np.array([w0, 1 - w0]), p[1:3], np.exp(p[3:5]), p[5:7])

    def nll(p):
        w, xi, om, al = unpack(p)
        lp = np.stack([np.log(w[j]) + _skewnorm_logpdf(x, xi[j], om[j], al[j]) for j in range(2)], 1)
        v = -special.logsumexp(lp, axis=1).sum()
        return v if np.isfinite(v) else 1e300

    best = None
    for s in range(n_starts):
        a0 = np.zeros(2) if s == 0 else rng.normal(0, 3, 2)
        om0 = start.sigmas * (1 if s == 0 else rng.uniform(0.7, 1.6, 2))
        # Shift the location so a skewed start keeps roughly the same mean.
        d = a0 / np.sqrt(1 + a0 ** 2)
        xi0 = start.means - om0 * d * np.sqrt(2 / np.pi)
        p0 = np.concatenate([[special.logit(np.clip(start.weights[0], 0.02, 0.98))], xi0,
                             np.log(om0), a0])
        r = optimize.minimize(nll, p0, method="L-BFGS-B",
                              options={"maxiter": 2000, "ftol": 1e-14, "gtol": 1e-8})
        r = optimize.minimize(nll, r.x, method="Nelder-Mead",
                              options={"maxiter": 4000, "xatol": 1e-8, "fatol": 1e-9})
        if best is None or r.fun < best.fun:
            best = r
    w, xi, om, al = unpack(best.x)
    o = np.argsort(xi + om * al / np.sqrt(1 + al ** 2) * np.sqrt(2 / np.pi))  # by mean
    return SkewMixture(w[o], xi[o], om[o], al[o], -float(best.fun), len(x))


def skew_crossover_log10(m: SkewMixture) -> float:
    def f(x):
        return np.log(m.component_pdf(x, 0)) - np.log(m.component_pdf(x, 1))

    lo, hi = m.mode(0), m.mode(1)
    if f(lo) * f(hi) > 0:
        return float("nan")
    return float(optimize.brentq(f, lo, hi, xtol=1e-10))


# ---------------------------------------------------------------------------
# One call per sample
# ---------------------------------------------------------------------------


def analyse_durations(log_t90, log_t90_err=None, *, label: str, rng=None,
                      bootstrap: bool = True, skew: bool = True) -> dict:
    """Mixtures with 1-3 components (with and without errors), crossovers, bootstrap, skew fit."""
    x = np.asarray(log_t90, float)
    keep = np.isfinite(x)
    err = None
    if log_t90_err is not None:
        e = np.asarray(log_t90_err, float)
        keep &= np.isfinite(e) & (e >= 0)
    x = x[keep]
    if log_t90_err is not None:
        err = np.asarray(log_t90_err, float)[keep]
    rng = np.random.default_rng(12345) if rng is None else rng
    out = {"label": label, "n": int(len(x)), "n_short_2s": int(np.sum(x <= np.log10(2.0)))}
    fits = {}
    for mode, e in (("plain", None), ("deconvolved", err)):
        if mode == "deconvolved" and e is None:
            continue
        fits[mode] = {kk: fit_mixture_1d(x, kk, e, rng=rng) for kk in MIXTURE_K}
        two = fits[mode][2]
        res = {f"k{kk}": m.as_dict() for kk, m in fits[mode].items()}
        res["bic_best_k"] = int(min(fits[mode], key=lambda kk: fits[mode][kk].bic))
        res["delta_bic_3_minus_2"] = fits[mode][3].bic - two.bic
        res["crossover_s"] = 10 ** crossover_log10(two)
        res["dip_s"] = 10 ** dip_log10(two)
        res["short_weight"] = short_fraction(two)
        res["n_below_crossover"] = int(np.sum(x <= crossover_log10(two)))
        if mode == "deconvolved":
            # Where a burst measured with the sample's median error is 50/50.
            res["crossover_s_median_error"] = 10 ** crossover_log10(two, err=float(np.median(err)))
        out[mode] = res
    if bootstrap:
        out["plain"]["bootstrap"] = crossover_bootstrap(x, None, rng=rng, best=fits["plain"][2])
    if skew:
        sk = fit_skew_mixture_2(x, fits["plain"][2], rng=rng)
        out["skew2"] = sk.as_dict()
        out["skew2"]["crossover_s"] = 10 ** skew_crossover_log10(sk)
        out["skew2"]["delta_bic_vs_gauss3"] = sk.bic - fits["plain"][3].bic
        out["skew2"]["delta_bic_vs_gauss2"] = sk.bic - fits["plain"][2].bic
        out["_skew_model"] = sk
    out["_fits"] = fits
    out["_x"] = x
    return out


def public(d: dict) -> dict:
    """Strip the in-memory model objects (keys starting with '_') for results.json."""
    return {k: (public(v) if isinstance(v, dict) else v) for k, v in d.items() if not k.startswith("_")}


# ---------------------------------------------------------------------------
# The published GBM fit, as a check of the method
# ---------------------------------------------------------------------------

#: von Kienlin et al. (2020), ApJ 893, 46, Table 4: two-component fit (R's
#: Mclust) to the log10 T90 of the 4th catalogue. The column headed "sigma"
#: holds *variances*: read as widths it puts the crossover at 7.9 s instead of
#: the 4.2 s quoted in the paper's text.
VK2020_T90_FIT = {"means": (0.0208, 1.476), "variances": (0.367, 0.189), "weights": (0.245, 0.755),
                  "crossover_s": 4.2}


def published_gbm_mixture() -> Mixture1D:
    p = VK2020_T90_FIT
    return Mixture1D(np.array(p["weights"]), np.array(p["means"]), np.sqrt(np.array(p["variances"])),
                     np.nan, 0, False)


def published_gbm_mixture_misread() -> Mixture1D:
    """The same table read the natural way (the 'sigma' column as widths)."""
    p = VK2020_T90_FIT
    return Mixture1D(np.array(p["weights"]), np.array(p["means"]), np.array(p["variances"]),
                     np.nan, 0, False)
