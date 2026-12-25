"""A Bayesian fit of the neutron-star equation of state to NICER, GW170817 and radio masses.

The model is Read et al. (2009)'s piecewise polytrope: the SLy crust, then
three polytropes p = K rho^Gamma joined at 10^14.7 and 10^15 g/cm^3. Four
numbers describe the core: log10 p1 (the pressure at 10^14.7 g/cm^3, about
1.85 times nuclear saturation density) and the three adiabatic indices
Gamma1-3. Their priors are uniform (config.PRIOR), and every EOS must stay
causal (sound speed <= c) up to the centre of its heaviest stable star.

For each draw we solve the TOV equations for the whole family of stars and
multiply the likelihoods:

* each NICER pulsar: its M-R density integrated along the EOS's M-R curve
  up to M_TOV (a mass prior flat over a fixed range; scenario
  xpsi_now_normpop instead spreads the masses evenly from 1 Msun to M_TOV,
  which penalises a high M_TOV);
* GW170817: the (q, Lambda_tilde) likelihood along the EOS's prediction at the
  measured chirp mass (gw170817.py);
* each radio mass: the probability that the pulsar is lighter than M_TOV
  (masses.py).

The posterior is sampled with dynesty's nested sampler. Scenarios combine the
data in different ways, so the effect of each choice (which NICER team, old
or new data, population prior) can be seen.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import time
from dataclasses import dataclass

import numpy as np

import config as cfg
import eos as E
import tov

#: Which data each scenario uses. ``hard_mmax``: LIGO/Virgo-style hard cut on
#: M_TOV instead of a mass likelihood. ``normalised``: masses uniform between
#: 1 Msun and M_TOV (instead of over a fixed range).
SCENARIOS = {
    "prior": dict(label="Prior only (causal, M_TOV > 1 Msun)", nicer=[], gw=False, radio=[]),
    "gw_lvk": dict(label="GW170817 + M_TOV >= 1.97 (as LIGO/Virgo 2018)", nicer=[], gw=True,
                   radio=[], hard_mmax=1.97, cs_tol=0.1),
    "gw_j0740": dict(label="GW170817 + J0740 radio mass", nicer=[], gw=True,
                     radio=["J0740_fonseca21"]),
    "xpsi_2021": dict(label="2021: X-PSI J0030 + J0740, GW170817, J0348",
                      nicer=cfg.NICER_SETS["xpsi_2021"], gw=True, radio=["J0348_antoniadis13"]),
    "im_2021": dict(label="2021: Illinois-Maryland J0030 + J0740, GW170817, J0348",
                    nicer=cfg.NICER_SETS["im_2021"], gw=True, radio=["J0348_antoniadis13"]),
    "xpsi_now": dict(label="Now: X-PSI (5 pulsars) + GW170817",
                     nicer=cfg.NICER_SETS["xpsi_now"], gw=True, radio=[]),
    "im_now": dict(label="Now: Illinois-Maryland (4 pulsars) + GW170817 + J1614 mass",
                   nicer=cfg.NICER_SETS["im_now"], gw=True, radio=["J1614_agazie23"]),
    "xpsi_now_stammler": dict(label="Now, X-PSI with Stammler+2026 for J0437",
                              nicer=[k if k != "J0437_choudhury24" else "J0437_stammler26"
                                     for k in cfg.NICER_SETS["xpsi_now"]],
                              gw=True, radio=[]),
    "xpsi_now_normpop": dict(label="Now, X-PSI, masses uniform up to M_TOV",
                             nicer=cfg.NICER_SETS["xpsi_now"], gw=True, radio=[],
                             normalised=True),
}

#: Smallest M_TOV allowed at all (every scenario; the prior run uses only this).
M_TOV_FLOOR = 1.0
#: Mass grid for the NICER integrals (points across each source's KDE window).
N_MASS = 400
#: Stars per family before the dense spline (the maximum is then refined). The
#: same scan is used everywhere: a family ends at its *first* turnover, so an
#: EOS whose mass curve dips and rises again (a 'third family') ends at the dip.
N_FAMILY = 60

PARAMS = ("logp1", "gamma1", "gamma2", "gamma3")


def prior_transform(u):
    out = np.empty(4)
    for i, name in enumerate(("logp1", "gamma1", "gamma2", "gamma3")):
        lo, hi = cfg.PRIOR[name]
        out[i] = lo + (hi - lo) * u[i]
    return out


@dataclass
class Star:
    """What the likelihood needs from one EOS."""
    ok: bool
    m: np.ndarray | None = None
    r: np.ndarray | None = None
    lam: np.ndarray | None = None
    m_max: float = np.nan
    reason: str = ""


def solve(theta, n: int = N_FAMILY, cs_tol: float = cfg.CAUSALITY_TOLERANCE) -> Star:
    return solve_eos(E.make_pp(*theta), n=n, cs_tol=cs_tol)


def solve_eos(eos, n: int = N_FAMILY, cs_tol: float = cfg.CAUSALITY_TOLERANCE,
              **family_kw) -> Star:
    try:
        fam = tov.family(eos, n=n, cs2_max=(1.0 + cs_tol) ** 2, **family_kw)
    except Exception as exc:  # pragma: no cover - numerical failure
        return Star(False, reason=f"tov: {exc}")
    if not fam.causal:
        return Star(False, reason="acausal")
    if not np.isfinite(fam.m_max) or fam.m_max < M_TOV_FLOOR:
        return Star(False, reason="light")
    d = tov.dense(fam, n=250)
    if not (np.all(np.isfinite(d.r)) and np.all(d.lam > 0)):
        return Star(False, reason="numerics")
    return Star(True, m=d.m, r=d.r, lam=d.lam, m_max=fam.m_max)


class Likelihood:
    def __init__(self, scenario: str):
        import gw170817
        import masses
        import nicer

        sc = SCENARIOS[scenario]
        self.scenario = scenario
        self.normalised = bool(sc.get("normalised", False))
        self.hard_mmax = sc.get("hard_mmax")
        #: LIGO/Virgo (2018) let the sound speed exceed c by up to 10%
        self.cs_tol = sc.get("cs_tol", cfg.CAUSALITY_TOLERANCE)
        self.kdes = [nicer.posterior(k).kde for k in sc["nicer"]]
        self.gw = gw170817.GWLikelihood() if sc["gw"] else None
        self.radio = masses.MassLikelihood(sc["radio"], normalised=self.normalised) \
            if sc["radio"] else None

    def nicer_term(self, star: Star, kde) -> float:
        lo = max(kde.m_axis[0], star.m[0])
        hi = min(kde.m_axis[-1], star.m_max)
        if hi <= lo:
            return -np.inf
        mg = np.linspace(lo, hi, N_MASS)
        rg = np.interp(mg, star.m, star.r)
        val = np.trapezoid(kde.pdf(mg, rg), mg)
        if self.normalised:
            val /= star.m_max - masses_min()
        return float(np.log(val)) if val > 0 else -np.inf

    def __call__(self, theta) -> float:
        return self.of_star(solve(theta, cs_tol=self.cs_tol))

    def terms(self, star: Star) -> dict:
        """Each data set's log-likelihood separately (for the scorecard)."""
        out = {}
        for key, kde in zip(SCENARIOS[self.scenario]["nicer"], self.kdes):
            out[key] = self.nicer_term(star, kde)
        if self.gw is not None:
            out["GW170817"] = self.gw.loglike(star.m, star.lam, star.m_max)
        if self.radio is not None:
            for key in self.radio.keys:
                out[key] = type(self.radio)([key], self.normalised).loglike(star.m_max)
        return out

    def of_star(self, star: Star) -> float:
        if not star.ok:
            return -np.inf
        if self.hard_mmax is not None and star.m_max < self.hard_mmax:
            return -np.inf
        total = 0.0
        for kde in self.kdes:
            total += self.nicer_term(star, kde)
            if not np.isfinite(total):
                return -np.inf
        if self.gw is not None:
            total += self.gw.loglike(star.m, star.lam, star.m_max)
        if self.radio is not None:
            total += self.radio.loglike(star.m_max)
        return float(total) if np.isfinite(total) else -np.inf


def masses_min():
    import masses
    return masses.M_POP_MIN


# --- running dynesty ------------------------------------------------------------------------

_LIKE: Likelihood | None = None


def _init_worker(scenario):
    global _LIKE
    from threadpoolctl import threadpool_limits
    threadpool_limits(1)
    _LIKE = Likelihood(scenario)


def _loglike(theta):
    return _LIKE(theta)


def _prior_ok(theta):
    return np.isfinite(_LIKE(theta))


def run_prior(n_target: int = 6000, nproc: int = 8, seed: int = cfg.SEED) -> dict:
    """The prior itself, by rejection: uniform draws that give a valid EOS
    (causal, M_TOV >= 1 Msun). The accepted fraction is the prior volume."""
    t0 = time.time()
    _init_worker("prior")
    rng = np.random.default_rng(seed)
    kept, tried = [], 0
    with mp.get_context("fork").Pool(nproc, initializer=_init_worker,
                                     initargs=("prior",)) as pool:
        while len(kept) < n_target:
            batch = np.array([prior_transform(u) for u in rng.random((4000, 4))])
            ok = pool.map(_prior_ok, batch, chunksize=50)
            kept.extend(batch[np.array(ok)])
            tried += len(batch)
    samples = np.array(kept[:n_target])
    frac = len(kept) / tried
    out = dict(scenario="prior", samples=samples, logwt=np.zeros(len(samples)),
               logl=np.zeros(len(samples)), weights=np.full(len(samples), 1 / len(samples)),
               logz=float(np.log(frac)), logzerr=float(np.sqrt((1 - frac) / len(kept))),
               ncall=tried, runtime_s=time.time() - t0, accepted_fraction=frac)
    np.savez_compressed(cfg.DERIVED_DIR / "dynesty_prior.npz",
                        **{k: v for k, v in out.items() if isinstance(v, np.ndarray)},
                        meta=json.dumps({k: v for k, v in out.items()
                                         if not isinstance(v, np.ndarray)}))
    return out


def run(scenario: str, nlive: int = 500, nproc: int = 8, dlogz: float = 0.1,
        seed: int = cfg.SEED, verbose: bool = False) -> dict:
    """Run dynesty for one scenario and save the weighted samples."""
    import dynesty

    if scenario == "prior":
        return run_prior(nproc=nproc, seed=seed)
    t0 = time.time()
    # load the data (and compile numba) once in the parent so forked workers inherit it
    _init_worker(scenario)
    ctx = mp.get_context("fork")
    rng = np.random.default_rng(seed + sum(map(ord, scenario)))
    with ctx.Pool(nproc, initializer=_init_worker, initargs=(scenario,)) as pool:
        sampler = dynesty.NestedSampler(_loglike, prior_transform, 4, nlive=nlive,
                                        sample="rwalk", bound="multi", pool=pool,
                                        queue_size=nproc, rstate=rng)
        sampler.run_nested(dlogz=dlogz, print_progress=verbose)
    res = sampler.results
    w = np.exp(res.logwt - res.logz[-1])
    out = dict(scenario=scenario, samples=res.samples, logwt=res.logwt, logl=res.logl,
               weights=w / w.sum(), logz=float(res.logz[-1]), logzerr=float(res.logzerr[-1]),
               ncall=int(np.sum(res.ncall)), runtime_s=time.time() - t0)
    path = cfg.DERIVED_DIR / f"dynesty_{scenario}.npz"
    np.savez_compressed(path, **{k: v for k, v in out.items() if isinstance(v, np.ndarray)},
                        meta=json.dumps({k: v for k, v in out.items()
                                         if not isinstance(v, np.ndarray)}))
    return out


def load_run(scenario: str) -> dict:
    d = np.load(cfg.DERIVED_DIR / f"dynesty_{scenario}.npz")
    out = {k: d[k] for k in d.files if k != "meta"}
    out.update(json.loads(str(d["meta"])))
    return out


def equal_weight(run_out: dict, n: int | None = None, seed: int = cfg.SEED) -> np.ndarray:
    """Resample the nested-sampling output to equally weighted draws."""
    rng = np.random.default_rng(seed)
    w = run_out["weights"]
    n_eff = int(1.0 / np.sum(w**2))
    n = n or n_eff
    idx = rng.choice(len(w), size=n, p=w)
    return run_out["samples"][idx]


if __name__ == "__main__":
    import sys
    for name in sys.argv[1:] or ["gw_lvk"]:
        o = run(name, verbose=False)
        print(f"{name}: logZ {o['logz']:.2f} +/- {o['logzerr']:.2f}, {o['ncall']} calls, "
              f"{o['runtime_s']:.0f} s")
