"""Fit eclipses: a shared shape, and per-eclipse nuisances solved exactly.

Model of the flux in one eclipse window j of sector s:

    f(t) = B_j(t) m(t - t_j) + c_s

* ``m`` is the eclipse shape from ``eclipse.py`` (1 outside eclipse). It depends
  on the *shape parameters*: r1 + r2, k = r2/r1, cos i, e cos w, e sin w, star 2's
  share of the light, and two limb-darkening numbers per star.
* ``B_j`` is a low-order polynomial: slow trends of the instrument and the stars.
* ``c_s`` is light that does not take part in the eclipses: neighbours inside the
  aperture (third light) plus any error of the sky level. One number per sector,
  with a Gaussian prior centred on SPOC's crowding estimate.
* ``t_j`` is each eclipse's own middle, free, so that the shape does not depend on
  any assumption about the period.

Given the shape, B_j, c_s and a small shift of t_j enter linearly, so they are
solved (and marginalised) exactly inside every likelihood call. Only the ten or so
shape parameters are left for the optimiser and the sampler.

Velocities work the same way: V1 = g1 + K1 F(t), V2 = g2 - K2 F(t) is linear in the
two amplitudes and two zero points once e and w are given.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # before numpy: it sets one BLAS thread per process
import numba as nb
import numpy as np
from scipy.optimize import least_squares

import eclipse as ec
from tess import Window

SHAPE = ["rsum", "k", "cosi", "ecosw", "esinw", "light2", "ld1a", "ld1b", "ld2a", "ld2b"]


@dataclass
class Setup:
    """Everything that is held fixed during a fit."""
    period: float
    degree: tuple[int, int] = (3, 3)     # baseline polynomial, primary / secondary
    law: int = ec.POWER2
    exptime: float = 120.0               # s
    grid_step: float = 120.0             # s, spacing of the model grid
    c_prior: tuple[float, float] = (0.0053, 0.003)   # added light, fraction of the total
    fit_shift: bool = True
    use_bkg: bool = False                # also fit a multiple of the sky background
    ltt: float = 0.0
    priors: dict = field(default_factory=dict)       # name -> (mean, sigma)
    fixed: dict = field(default_factory=dict)        # name -> value
    tied: dict = field(default_factory=dict)         # name -> the parameter it always equals


def unpack(p: dict) -> dict:
    """Shape parameters -> physical ones."""
    r1 = p["rsum"] / (1.0 + p["k"])
    e = float(np.hypot(p["ecosw"], p["esinw"]))
    return dict(r1=r1, r2=p["rsum"] - r1, inc=float(np.arccos(p["cosi"])), e=e,
                omega=float(np.arctan2(p["esinw"], p["ecosw"])) if e > 0 else np.pi / 2)


def ld_coeffs(p: dict, law: int) -> tuple[float, float, float, float]:
    """The sampled limb-darkening numbers are (h1, h2) for the power-2 law and (u1, u2)
    for the quadratic law."""
    if law == ec.POWER2:
        a1, b1 = ec.h1h2_to_power2(p["ld1a"], p["ld1b"])
        a2, b2 = ec.h1h2_to_power2(p["ld2a"], p["ld2b"])
        return float(a1), float(b1), float(a2), float(b2)
    return p["ld1a"], p["ld1b"], p["ld2a"], p["ld2b"]


def shape_grid(p: dict, su: Setup, which: int, half_days: float) -> tuple[np.ndarray, np.ndarray]:
    """The eclipse shape on a uniform grid, averaged over the exposure time."""
    g = unpack(p)
    a1, b1, a2, b2 = ld_coeffs(p, su.law)
    step = su.grid_step / 86400.0
    n = int(np.ceil(half_days / step)) + 4
    x = np.arange(-n, n + 1) * step
    m = ec.eclipse_flux(x, su.period, g["r1"], g["r2"], g["inc"], g["e"], g["omega"], p["light2"],
                        su.law, a1, b1, a2, b2, which, su.ltt)
    if su.exptime > 0:
        # box average of width T: exact through third order, F + T^2/24 F''
        d2 = np.zeros_like(m)
        d2[1:-1] = (m[2:] - 2 * m[1:-1] + m[:-2]) / su.grid_step ** 2
        w = su.exptime / su.grid_step
        if w <= 1.5:
            m = m + su.exptime ** 2 / 24.0 * d2
        else:                                   # fine grid: average the samples themselves
            k = int(round(w / 2))
            ker = np.ones(2 * k + 1)
            ker[0] = ker[-1] = 0.5
            ker /= ker.sum()
            pad = np.pad(m, k, mode="edge")
            m = np.convolve(pad, ker, mode="valid")
    return x, m


@nb.njit(cache=True)
def _interp(x0, step, y, xq, f, df):
    """4-point Lagrange interpolation on a uniform grid, with the derivative."""
    n = y.size
    for i in range(xq.size):
        u = (xq[i] - x0) / step
        j = int(np.floor(u))
        if j < 1:
            j = 1
        elif j > n - 3:
            j = n - 3
        s = u - j
        y0, y1, y2, y3 = y[j - 1], y[j], y[j + 1], y[j + 2]
        c1 = -y0 / 3.0 - 0.5 * y1 + y2 - y3 / 6.0
        c2 = 0.5 * (y0 + y2) - y1
        c3 = (y3 - y0) / 6.0 + 0.5 * (y1 - y2)
        f[i] = y1 + s * (c1 + s * (c2 + s * c3))
        df[i] = (c1 + s * (2.0 * c2 + 3.0 * c3 * s)) / step


@nb.njit(cache=True)
def _solve_window(t, y, w, bkg, m, dm, deg, shift, nshared, tscale):
    """Normal equations of one window; the window's own columns are eliminated.

    Own columns: m L_0..L_deg (Legendre), and m' if ``shift``. Shared columns: 1, (bkg).
    Returns the Schur complement pieces and what is needed to recover the solution."""
    nown = deg + 1 + (1 if shift else 0)
    N = np.zeros((nown, nown))
    b = np.zeros(nown)
    C = np.zeros((nown, nshared))
    S = np.zeros((nshared, nshared))
    d = np.zeros(nshared)
    yy = 0.0
    col = np.empty(nown)
    sh = np.empty(nshared)
    for i in range(t.size):
        if w[i] <= 0.0:
            continue
        x = t[i] / tscale
        p0, p1 = 1.0, x
        col[0] = m[i]
        if deg >= 1:
            col[1] = m[i] * x
        for q in range(2, deg + 1):
            p2 = ((2 * q - 1) * x * p1 - (q - 1) * p0) / q
            col[q] = m[i] * p2
            p0, p1 = p1, p2
        if shift:
            col[nown - 1] = -dm[i]
        sh[0] = 1.0
        if nshared > 1:
            sh[1] = bkg[i]
        for a in range(nown):
            wa = w[i] * col[a]
            b[a] += wa * y[i]
            for c in range(a, nown):
                N[a, c] += wa * col[c]
            for c in range(nshared):
                C[a, c] += wa * sh[c]
        for a in range(nshared):
            d[a] += w[i] * sh[a] * y[i]
            for c in range(nshared):
                S[a, c] += w[i] * sh[a] * sh[c]
        yy += w[i] * y[i] * y[i]
    for a in range(nown):
        for c in range(a):
            N[a, c] = N[c, a]
    return N, b, C, S, d, yy


class EclipseFit:
    """Likelihood of a set of eclipse windows (possibly plus velocities)."""

    def __init__(self, windows: list[Window], su: Setup, rv=None, crowd: dict | None = None):
        self.win = windows
        self.su = su
        self.rv = rv                                 # object with .solve(period, t_peri, e, w)
        self.crowd = crowd or {}                     # sector -> expected added light
        self.sectors = sorted({w.sector for w in windows})
        self.tmid = np.array([w.tc for w in windows])
        self.sigma = [np.full(w.t.size, 1.4826 * np.median(np.abs(np.diff(w.f))) / np.sqrt(2) + 1e-9)
                      for w in windows]
        self.tscale = np.array([max(abs(w.t - w.tc).max(), 1e-3) for w in windows])
        self.half = {q: max([self.tscale[j] for j, w in enumerate(windows) if w.which == q],
                            default=0.0) for q in (1, 2)}
        self.names = [n for n in SHAPE if n not in su.fixed and n not in su.tied]

    # -- model ------------------------------------------------------------------------
    def params(self, theta) -> dict:
        p = {**self.su.fixed, **dict(zip(self.names, map(float, theta)))}
        return {**p, **{a: p[b] for a, b in self.su.tied.items()}} if self.su.tied else p

    def valid(self, p: dict) -> bool:
        if not (0 < p["rsum"] < 1 and 0.05 < p["k"] < 20 and 0 <= p["cosi"] < 1
                and 0 < p["light2"] < 1):
            return False
        if np.hypot(p["ecosw"], p["esinw"]) >= 0.95:
            return False
        if self.su.law == ec.POWER2:
            for h1, h2 in ((p["ld1a"], p["ld1b"]), (p["ld2a"], p["ld2b"])):
                if not (h2 > 1e-3 and 1 - h1 > 1e-3 and h1 - h2 >= 0.0):
                    return False
        else:
            for u1, u2 in ((p["ld1a"], p["ld1b"]), (p["ld2a"], p["ld2b"])):
                if u1 + u2 > 1 or u1 < 0 or u1 + 2 * u2 < 0:
                    return False
        return True

    def solve(self, p: dict, want: bool = False):
        """Best linear parameters for shape ``p``.

        Returns chi^2 (with the prior on the added light), log-determinant of the linear
        problem and, if ``want``, the coefficients and model of every window."""
        su = self.su
        grids = {q: shape_grid(p, su, q, self.half[q]) for q in (1, 2) if self.half[q] > 0}
        nsh = 2 if su.use_bkg else 1
        chi2, logdet = 0.0, 0.0
        res: dict = {"win": [None] * len(self.win), "sector": {}}
        for s in self.sectors:
            S = np.zeros((nsh, nsh))
            d = np.zeros(nsh)
            mu, sig = su.c_prior
            mu = self.crowd.get(s, mu)
            S[0, 0] += 1 / sig ** 2
            d[0] += mu / sig ** 2
            tot = mu ** 2 / sig ** 2
            if nsh > 1:                              # background scale: weak prior, 0 +- 0.3
                S[1, 1] += 1 / 0.3 ** 2
            store = []
            for j, w in enumerate(self.win):
                if w.sector != s:
                    continue
                x, m = grids[w.which]
                dt = w.t - self.tmid[j]
                f, df = np.empty(dt.size), np.empty(dt.size)
                _interp(x[0], x[1] - x[0], m, dt, f, df)
                wt = np.where(w.keep, 1 / self.sigma[j] ** 2, 0.0)
                deg = su.degree[w.which - 1]
                N, b, C, S1, d1, yy = _solve_window(dt, w.f, wt, w.bkg, f, df, deg, su.fit_shift,
                                                    nsh, self.tscale[j])
                L = np.linalg.cholesky(N)
                Li_b = np.linalg.solve(L, b)
                Li_C = np.linalg.solve(L, C)
                S += S1 - Li_C.T @ Li_C
                d += d1 - Li_C.T @ Li_b
                tot += yy - Li_b @ Li_b
                logdet += 2 * np.log(np.diag(L)).sum()
                store.append((j, L, Li_b, Li_C, f, df, dt, deg))
            c = np.linalg.solve(S, d)
            chi2 += tot - d @ c
            logdet += np.linalg.slogdet(S)[1]
            if want:
                Sinv = np.linalg.inv(S)
                res["sector"][s] = dict(c=c, c_err=np.sqrt(np.diag(Sinv)))
                for j, L, Li_b, Li_C, f, df, dt, deg in store:
                    own = np.linalg.solve(L.T, Li_b - Li_C @ c)
                    G = np.linalg.solve(L.T, Li_C)
                    cov = np.linalg.inv(L @ L.T) + G @ Sinv @ G.T
                    base = np.polynomial.legendre.legval(dt / self.tscale[j], own[:deg + 1])
                    add = c[0] + (c[1] * self.win[j].bkg if nsh > 1 else 0.0)
                    mod = base * f + add - (own[-1] * df if su.fit_shift else 0.0)
                    res["win"][j] = dict(own=own, cov=cov, base=base, shape=f, dshape=df, add=add,
                                         model=mod, dt=dt,
                                         shift=float(own[-1] / own[0]) if su.fit_shift else 0.0,
                                         shift_err=float(np.sqrt(cov[-1, -1]) / own[0])
                                         if su.fit_shift else np.nan)
        res["chi2"], res["logdet"] = float(chi2), float(logdet)
        return res

    # -- probabilities ----------------------------------------------------------------------
    def log_prior(self, p: dict) -> float:
        return -0.5 * sum(((p[n] - m) / s) ** 2 for n, (m, s) in self.su.priors.items())

    def log_prob(self, theta) -> float:
        p = self.params(theta)
        if not self.valid(p):
            return -np.inf
        lp = self.log_prior(p)
        if self.win:
            try:
                r = self.solve(p)
            except np.linalg.LinAlgError:
                return -np.inf
            lp += -0.5 * r["chi2"] - 0.5 * r["logdet"]
        if self.rv is not None:
            g = unpack(p)
            v = self.rv.solve(self.su.period, g["e"], g["omega"], g["inc"])
            lp += -0.5 * v["chi2"] - 0.5 * v["logdet"]
        return float(lp) if np.isfinite(lp) else -np.inf

    # -- optimisation ---------------------------------------------------------------------------
    def residual_vector(self, theta) -> np.ndarray:
        """Whitened residuals after the linear solve ("variable projection"), plus priors."""
        p = self.params(theta)
        if not self.valid(p):
            return np.full(self._nres, 1e3)
        r = self.solve(p, want=True)
        parts = []
        for j, w in enumerate(self.win):
            q = (w.f - r["win"][j]["model"]) / self.sigma[j]
            parts.append(np.where(w.keep, q, 0.0))
        mu, sig = self.su.c_prior
        parts.append(np.array([(r["sector"][s]["c"][0] - self.crowd.get(s, mu)) / sig
                               for s in self.sectors]))
        parts.append(np.array([(p[n] - m) / s for n, (m, s) in self.su.priors.items()]))
        if self.rv is not None:
            g = unpack(p)
            parts.append(self.rv.solve(self.su.period, g["e"], g["omega"], g["inc"])["res"])
        return np.concatenate(parts)

    @property
    def _nres(self) -> int:
        return (sum(w.t.size for w in self.win) + len(self.sectors) + len(self.su.priors)
                + (self.rv.n_res if self.rv is not None else 0))

    def optimise(self, theta0, scale, iterations: int = 4, clip: float = 4.5, noise_block: int = 31,
                 one_sided: float | None = None, verbose: bool = False):
        """Alternate: least squares for the shape; re-centre the eclipses; estimate the
        local noise from the residuals; drop outliers. Returns theta and its covariance."""
        th = np.asarray(theta0, float)
        scale = np.asarray(scale, float)
        for it in range(iterations):
            sol = least_squares(self.residual_vector, th, x_scale=scale, method="trf",
                                diff_step=1e-6 + 0 * scale, ftol=1e-10, xtol=1e-10, gtol=1e-10,
                                max_nfev=40)
            th = sol.x
            r = self.solve(self.params(th), want=True)
            moved = 0.0
            for j, w in enumerate(self.win):
                q = r["win"][j]
                res = w.f - q["model"]
                self.sigma[j] = local_noise(res, w.keep, noise_block)
                z = res / self.sigma[j]
                w.keep = (z > -clip) & (z < (one_sided if one_sided is not None else clip))
                self.tmid[j] += q["shift"]
                moved = max(moved, abs(q["shift"]) * 86400)
            if verbose:
                n = sum(int(w.keep.sum()) for w in self.win)
                print(f"    pass {it + 1}: chi2 {2 * sol.cost:.1f}, {n} points kept, "
                      f"largest shift {moved:.2f} s, nfev {sol.nfev}", flush=True)
        sol = least_squares(self.residual_vector, th, x_scale=scale, method="trf", ftol=1e-11,
                            xtol=1e-11, gtol=1e-11, max_nfev=40)
        cov = np.linalg.inv(sol.jac.T @ sol.jac)
        return sol.x, cov

    def summary(self, theta) -> dict:
        p = self.params(theta)
        r = self.solve(p, want=True)
        rms = [float(np.std((w.f - r["win"][j]["model"])[w.keep])) for j, w in enumerate(self.win)]
        return dict(params=p, **unpack(p), chi2=r["chi2"], rms=rms, solve=r)


def local_noise(res: np.ndarray, keep: np.ndarray, block: int) -> np.ndarray:
    """Running robust scatter of the residuals (median absolute deviation), so that the
    noisy stretches of a sector get less weight."""
    from scipy.ndimage import median_filter

    a = np.abs(res - np.median(res[keep]))
    s = 1.4826 * median_filter(a, size=block, mode="nearest")
    s = median_filter(s, size=block, mode="nearest")
    floor = 0.5 * 1.4826 * np.median(a[keep])
    return np.maximum(s, floor)


def stacked(fit: "EclipseFit", s: dict, half_h: tuple[float, float], bin_h: float) -> dict:
    """All eclipses of each kind laid on top of each other, averaged in bins: flux with every
    window's own trend divided out and the uneclipsed light removed, and what the model leaves."""
    out = {}
    for which in (1, 2):
        edges = np.arange(-half_h[which - 1], half_h[which - 1] + bin_h / 2, bin_h) / 24
        j = [i for i, w in enumerate(fit.win) if w.which == which]
        dt = np.concatenate([fit.win[i].t - fit.tmid[i] for i in j])
        m = [s["solve"]["win"][i] for i in j]
        keep = np.concatenate([fit.win[i].keep for i in j])
        y = np.concatenate([(fit.win[i].f - q["add"]) / q["base"] for i, q in zip(j, m)])[keep]
        z = np.concatenate([(q["model"] - q["add"]) / q["base"] for q in m])[keep]
        k = np.digitize(dt[keep], edges)
        ok = [b for b in range(1, edges.size) if (k == b).sum() > 3]
        n = np.array([(k == b).sum() for b in ok])
        out[str(which)] = dict(
            h=[float(24 * dt[keep][k == b].mean()) for b in ok],
            flux=[float(y[k == b].mean()) for b in ok],
            res=[float(1e6 * (y - z)[k == b].mean()) for b in ok],
            res_err=[float(1e6 * (y - z)[k == b].std() / np.sqrt(c)) for b, c in zip(ok, n)],
            eclipses=len(j))
    return out


# --- Velocities ------------------------------------------------------------------------------

class VelocityData:
    """Both stars' velocities. Linear in the zero points and amplitudes (g1, K1, g2, K2) and,
    to first order, in a time shift ``dt`` of the whole data set.

    Why the shift: a third body moves AI Phe toward and away from us, so eclipses arrive
    early or late by minutes over the decades, and velocities taken in 2011-2017 cannot use
    a clock set by eclipses of 2018-2026."""

    def __init__(self, t, v1, s1, v2, s2, t0, fit_shift: bool = True, K_guess=(51.0, 49.0),
                 common_gamma: bool = False, rho=None):
        self.t = np.asarray(t, float)
        self.v1, self.v2 = np.asarray(v1, float), np.asarray(v2, float)
        self.s1, self.s2 = np.asarray(s1, float), np.asarray(s2, float)
        self.t0, self.common, self.fit_shift = t0, common_gamma, fit_shift
        self.K_guess = K_guess
        self.rho = np.zeros(self.t.size) if rho is None else np.asarray(rho, float)
        self.n_res = 2 * self.t.size

    def solve(self, period, e, omega, inc, want: bool = False):
        tp = ec.time_of_periastron(self.t0, period, e, omega, inc)
        f, _ = ec.radial_velocity(self.t, tp, period, e, omega, 1.0, 1.0, 0.0, 0.0)
        n = self.t.size
        r = self.rho
        q = np.sqrt(1 - r * r)
        z, one = np.zeros(n), np.ones(n)
        c1, c2 = ([one, f, z], [one, z, -f]) if self.common else ([one, f, z, z], [z, z, one, -f])
        if self.fit_shift:                      # column: minutes of delay
            h = 1.0 / 1440.0
            fm, _ = ec.radial_velocity(self.t - h, tp, period, e, omega, 1.0, 1.0, 0.0, 0.0)
            c1 = c1 + [self.K_guess[0] * (fm - f)]
            c2 = c2 + [-self.K_guess[1] * (fm - f)]
        # whiten the pair (V1, V2) of each epoch: covariance [[s1^2, r s1 s2], [., s2^2]]
        A1 = np.column_stack(c1) / self.s1[:, None]
        A2 = np.column_stack(c2) / self.s2[:, None]
        b1, b2 = self.v1 / self.s1, self.v2 / self.s2
        A = np.vstack([A1, (A2 - r[:, None] * A1) / q[:, None]])
        b = np.concatenate([b1, (b2 - r * b1) / q])
        N = A.T @ A
        x = np.linalg.solve(N, A.T @ b)
        res = b - A @ x
        ig2, iK2 = (0, 2) if self.common else (2, 3)
        out = dict(chi2=float(res @ res), logdet=float(np.linalg.slogdet(N)[1]), res=res, x=x,
                   K1=float(x[1]), K2=float(x[iK2]), g1=float(x[0]), g2=float(x[ig2]),
                   delay_s=float(x[-1] * 60) if self.fit_shift else 0.0, iK=(1, iK2))
        if want:
            out["cov"] = np.linalg.inv(N)
            out["f"] = f
            out["r1"] = self.v1 - np.column_stack(c1) @ x
            out["r2"] = self.v2 - np.column_stack(c2) @ x
        return out
