"""Joint fits of dark-halo models to the four measurements.

A model is the McMillan (2017) baryons (bulge, thin and thick stellar
discs, atomic and molecular gas; the stellar discs' mass may be scaled by
f_disc) plus a spherical dark halo: NFW, Einasto, Burkert (cored) or
generalised NFW, described by its M200 and concentration c200 (and a shape
parameter for Einasto and gNFW).

Each measurement contributes a log-likelihood:

* rotation curve: v_c(R) points with errors (Gaussian);
* escape speed: the posterior pdf of v_esc(R0) from the tail fit, compared
  with the model's speed needed to climb from the Sun to 2 R200 (the
  boundary Deason et al. 2019 calibrated on simulations);
* distant tracers: the spherical Jeans likelihood of every globular
  cluster's and satellite's 3D velocity given its radius (jeans_sph.py),
  with a constant anisotropy per population and, optionally, a mean
  velocity of the tracers beyond 30 kpc (the LMC's pull on the inner Galaxy
  makes the outer halo appear to move);
* local dark-matter density: rho_DM(R0) with its error.

The posterior is sampled with emcee.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

import jeans_sph as J
import potential as P
from config import G_KPC, R0_KPC

PROFILES = ("nfw", "einasto", "burkert", "gnfw")


# --------------------------------------------------------------------------
# Parameters
# --------------------------------------------------------------------------

@dataclass
class ParamSpec:
    names: list
    lo: np.ndarray
    hi: np.ndarray


def param_spec(profile: str, *, tracers: bool, reflex: bool, rc_jitter: bool = False) -> ParamSpec:
    names = ["log_m200", "log_c200"]
    lo, hi = [10.5, math.log10(1.0)], [13.0, math.log10(60.0)]
    if rc_jitter:
        # intrinsic scatter of the rotation curve about any smooth model, km/s
        # (log-uniform prior between 0.1 and 20 km/s)
        names.append("ln_rc_jitter"); lo.append(math.log(0.1)); hi.append(math.log(20.0))
    if profile == "einasto":
        # up to 5: the 2023 'light halo' fits needed alpha ~ 1-2.5, a sharply
        # truncated halo (Jiao et al. 2023 allowed 1/n = alpha up to 5)
        names.append("alpha_ein"); lo.append(0.05); hi.append(5.0)
    if profile == "gnfw":
        names.append("gamma_in"); lo.append(0.0); hi.append(2.0)
    names.append("f_disc"); lo.append(0.6); hi.append(1.4)
    if tracers:
        names += ["beta_gc", "beta_sat"]; lo += [-1.0, -1.0]; hi += [0.95, 0.95]
        if reflex:
            names += ["vx_off", "vy_off", "vz_off"]; lo += [-150.0] * 3; hi += [150.0] * 3
    return ParamSpec(names, np.array(lo), np.array(hi))


def build_model(profile: str, p: dict, h0: float = P.H0_DEFAULT) -> P.MassModel:
    shape = p.get("alpha_ein", p.get("gamma_in", float("nan")))
    halo = P.Halo(profile, 10 ** p["log_m200"], 10 ** p["log_c200"], shape, h0=h0)
    return P.MassModel(halo, f_disc=p.get("f_disc", 1.0))


def m200_total(model: P.MassModel, h0: float = P.H0_DEFAULT) -> tuple[float, float]:
    """M200 and R200 of the *total* mass (dark matter + baryons): the radius
    inside which the mean density is 200 rho_crit."""
    from scipy.optimize import brentq

    rc = P.rho_crit(h0)
    f = lambda r: model.mass_sphere(r) / (4 / 3 * math.pi * r**3) - 200 * rc
    r = brentq(f, 5.0, 2000.0)
    return float(model.mass_sphere(r)), r


# --------------------------------------------------------------------------
# Likelihood pieces
# --------------------------------------------------------------------------

@dataclass
class RotationCurve:
    """Gaussian likelihood of a measured curve: statistical errors (diagonal),
    optionally a covariance of correlated systematics, and an intrinsic
    scatter ('jitter') for the wiggles no smooth model follows -- a fixed
    number of km/s or 'free' (then a fitted parameter, ln_rc_jitter)."""
    R: np.ndarray
    vc: np.ndarray
    err: np.ndarray
    label: str = ""
    sys_cov: np.ndarray | None = None
    jitter: float | str = 0.0

    def __post_init__(self):
        self._fixed = None
        if self.jitter != "free":
            self._fixed = self._chol(float(self.jitter))

    def _chol(self, jit: float):
        C = np.diag(self.err**2 + jit**2)
        if self.sys_cov is not None:
            C = C + self.sys_cov
        return np.linalg.cholesky(C)

    def loglike(self, model: P.MassModel, p: dict | None = None) -> float:
        from scipy.linalg import solve_triangular

        r = self.vc - model.vc(self.R)
        if self.sys_cov is None and self.jitter != "free":
            var = self.err**2 + float(self.jitter) ** 2
            return float(-0.5 * np.sum(r**2 / var) - 0.5 * np.sum(np.log(var)))
        L = self._fixed if self._fixed is not None else self._chol(math.exp(p["ln_rc_jitter"]))
        x = solve_triangular(L, r, lower=True)
        return float(-0.5 * x @ x - np.sum(np.log(np.diag(L))))


@dataclass
class EscapeSpeed:
    grid: np.ndarray
    pdf: np.ndarray  # posterior of v_esc(R0) on grid (flat prior on v_esc assumed)
    R: float = R0_KPC
    boundary: str = "2R200"

    def __post_init__(self):
        p = np.maximum(self.pdf / self.pdf.max(), 1e-300)
        self.logp = np.log(p)

    def loglike(self, model: P.MassModel) -> float:
        v = float(model.escape_speed(self.R, to=self.boundary))
        if v < self.grid[0] or v > self.grid[-1]:
            return -1e3
        return float(np.interp(v, self.grid, self.logp))


@dataclass
class LocalDensity:
    rho: float  # Msun/pc^3
    err: float
    R: float = R0_KPC

    def loglike(self, model: P.MassModel) -> float:
        m = float(model.rho_dm(self.R)) / 1e9
        return -0.5 * ((m - self.rho) / self.err) ** 2


@dataclass
class TracerSet:
    tracers: object  # tracers.Tracers
    alpha_gc: float = 3.5
    alpha_sat: float = 2.5
    r_reflex: float = 30.0

    def __post_init__(self):
        t = self.tracers
        self.is_gc = t.kind == "gc"
        self.outer = t.r > self.r_reflex

    def loglike(self, model: P.MassModel, p: dict) -> float:
        t = self.tracers
        mass_fn = model.mass_sphere
        s_r2 = np.empty(len(t.r))
        s_t2 = np.empty(len(t.r))
        for sel, alpha, beta in ((self.is_gc, self.alpha_gc, p["beta_gc"]),
                                 (~self.is_gc, self.alpha_sat, p["beta_sat"])):
            if sel.any():
                s = J.sigma_r2(t.r[sel], mass_fn, alpha, beta)
                s_r2[sel] = s
                s_t2[sel] = (1.0 - beta) * s
        v = t.v
        if "vx_off" in p:
            off = np.array([p["vx_off"], p["vy_off"], p["vz_off"]])
            mean = np.einsum("nij,j->ni", t.basis, off) * self.outer[:, None]
            v = v - mean
        return J.log_likelihood(v, t.cov, s_r2, s_t2)


# --------------------------------------------------------------------------
# The posterior
# --------------------------------------------------------------------------

@dataclass
class JointFit:
    profile: str
    rc: RotationCurve | None = None
    vesc: EscapeSpeed | None = None
    rho: LocalDensity | None = None
    tracers: TracerSet | None = None
    reflex: bool = False
    f_disc_prior: tuple = (1.0, 0.1)
    alpha_prior: tuple | None = (0.17, 0.05)  # Einasto shape (simulated haloes: ~0.16-0.18); None = flat
    c_prior: str = "flat"  # or 'dutton_maccio'
    h0: float = P.H0_DEFAULT
    spec: ParamSpec = field(init=False)

    def __post_init__(self):
        self.spec = param_spec(self.profile, tracers=self.tracers is not None, reflex=self.reflex,
                               rc_jitter=self.rc is not None and self.rc.jitter == "free")

    def unpack(self, x):
        return dict(zip(self.spec.names, x))

    def log_prior(self, p: dict) -> float:
        lp = -0.5 * ((p["f_disc"] - self.f_disc_prior[0]) / self.f_disc_prior[1]) ** 2
        if "alpha_ein" in p and self.alpha_prior is not None:
            lp += -0.5 * ((p["alpha_ein"] - self.alpha_prior[0]) / self.alpha_prior[1]) ** 2
        if self.c_prior == "dutton_maccio":
            # Dutton & Maccio (2014), NFW c200 at z = 0: log c = 0.905 - 0.101 log(M h / 1e12),
            # scatter 0.11 dex
            h = self.h0 / 100.0
            mu = 0.905 - 0.101 * (p["log_m200"] + math.log10(h) - 12.0)
            lp += -0.5 * ((p["log_c200"] - mu) / 0.11) ** 2
        return lp

    def log_prob(self, x) -> float:
        x = np.asarray(x, float)
        if np.any(x < self.spec.lo) or np.any(x > self.spec.hi):
            return -np.inf
        p = self.unpack(x)
        try:
            model = build_model(self.profile, p, self.h0)
        except (ValueError, FloatingPointError, ZeroDivisionError):
            return -np.inf
        lp = self.log_prior(p)
        if self.rc is not None:
            lp += self.rc.loglike(model, p)
        if self.vesc is not None:
            lp += self.vesc.loglike(model)
        if self.rho is not None:
            lp += self.rho.loglike(model)
        if self.tracers is not None:
            lp += self.tracers.loglike(model, p)
        return float(lp) if np.isfinite(lp) else -np.inf

    def initial(self, rng, n):
        centre = {"log_m200": 12.0, "log_c200": 1.0, "alpha_ein": 0.17, "gamma_in": 1.0, "f_disc": 1.0,
                  "ln_rc_jitter": 1.0,
                  "beta_gc": 0.3, "beta_sat": 0.2, "vx_off": 0.0, "vy_off": 0.0, "vz_off": 20.0}
        x0 = np.array([centre[k] for k in self.spec.names])
        width = 0.02 * (self.spec.hi - self.spec.lo)
        return x0 + width * rng.standard_normal((n, len(x0)))


def run_mcmc(fit: JointFit, *, n_walkers: int = 32, n_steps: int = 2500, burn: int = 800,
             seed: int = 1, optimise_first: bool = True) -> dict:
    import emcee
    from scipy import optimize

    rng = np.random.default_rng(seed)
    x0 = fit.initial(rng, 1)[0]
    if optimise_first:
        best = None
        for trial in range(6):
            start = fit.initial(rng, 1)[0] if trial else x0
            r = optimize.minimize(lambda x: -fit.log_prob(x), start, method="Nelder-Mead",
                                  options={"maxiter": 4000, "xatol": 1e-4, "fatol": 1e-4})
            if np.isfinite(r.fun) and (best is None or r.fun < best.fun):
                best = r
        x0 = best.x
    ndim = len(x0)
    width = 1e-3 * (fit.spec.hi - fit.spec.lo)
    p0 = x0 + width * rng.standard_normal((n_walkers, ndim))
    p0 = np.clip(p0, fit.spec.lo + 1e-9, fit.spec.hi - 1e-9)
    sampler = emcee.EnsembleSampler(n_walkers, ndim, fit.log_prob)
    sampler.random_state = np.random.RandomState(seed).get_state()  # emcee seeding (see notes)
    sampler.run_mcmc(p0, n_steps, progress=False)
    chain = sampler.get_chain(discard=burn, flat=True)
    lp = sampler.get_log_prob(discard=burn, flat=True)
    try:
        tau = sampler.get_autocorr_time(discard=burn, quiet=True)
    except Exception:  # noqa: BLE001
        tau = np.full(ndim, np.nan)
    return {"names": fit.spec.names, "chain": chain, "log_prob": lp, "best": chain[np.argmax(lp)],
            "max_log_prob": float(lp.max()), "tau": tau, "acceptance": float(np.mean(sampler.acceptance_fraction))}


def derived(fit: JointFit, chain: np.ndarray, n: int = 600, seed: int = 2) -> dict:
    """Derived quantities over a thinned chain: M200 (DM and total), R200,
    v_c(R0), v_esc(R0) to 2 R200 and to infinity, rho_DM(R0), M(<50, 100 kpc)."""
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(chain), size=min(n, len(chain)), replace=False)
    out = {k: [] for k in ("m200_dm", "c200", "m200_tot", "r200_tot", "vc_r0", "vesc_2r200", "vesc_inf",
                           "rho_dm_r0", "m50", "m100", "m200kpc")}
    for i in idx:
        p = fit.unpack(chain[i])
        model = build_model(fit.profile, p, fit.h0)
        mt, rt = m200_total(model, fit.h0)
        out["m200_dm"].append(model.halo.m200)
        out["c200"].append(model.halo.c200)
        out["m200_tot"].append(mt)
        out["r200_tot"].append(rt)
        out["vc_r0"].append(float(model.vc(R0_KPC)))
        out["vesc_2r200"].append(float(model.escape_speed(R0_KPC, to="2R200")))
        out["vesc_inf"].append(float(model.escape_speed(R0_KPC)))
        out["rho_dm_r0"].append(float(model.rho_dm(R0_KPC)) / 1e9)
        out["m50"].append(float(model.mass_sphere(50.0)))
        out["m100"].append(float(model.mass_sphere(100.0)))
        out["m200kpc"].append(float(model.mass_sphere(200.0)))
    return {k: np.array(v) for k, v in out.items()}


def summarise(x) -> dict:
    q = np.percentile(np.asarray(x, float), [16, 50, 84])
    return {"median": float(q[1]), "minus": float(q[1] - q[0]), "plus": float(q[2] - q[1])}
