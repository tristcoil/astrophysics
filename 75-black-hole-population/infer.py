"""Sample the population hyperposterior of one catalogue.

1. ``sample``: run emcee from walkers spread around a generic starting point
   (not a published fit; burn-in is discarded). The walkers
   live in the unit cube of ``population.prior_transform``, where every prior
   of the model (uniform, triangular, Dirichlet) is flat, so the posterior is
   just the likelihood there. Points where the Monte Carlo variance of ln L is
   >= 1 are rejected, the papers' convergence rule. Each step stores, as
   emcee "blobs", the variance, the detectable fraction xi and the effective
   sample sizes, so rates and diagnostics need no second pass.

2. ``optimise`` (diagnostic only): the maximum-likelihood point, which sits on
   the variance boundary with a needle-thin 10 Msun peak: the overfitting the
   variance rule exists to stop, and a reminder that the posterior bulk, not
   the best fit, is the answer.

The chain is saved in ``data/cache/emcee_<catalog>.h5`` after every step and a
rerun continues it. Typical cost on an 8-core laptop: 15-25 ms per
likelihood, about an hour for the GWTC-5.0 run.

    python infer.py --catalog GWTC-5.0 --steps 4000
"""

from __future__ import annotations

import argparse
import json
import time

import numpy as np

import config as cfg
import inputs
import population as pop

#: A generic starting point for the optimiser (not a published fit): a
#: power law with a peak near 10 and 35 Msun, small spins, rate growing with z.
START = {"alpha_1": 2.0, "alpha_2": 4.0, "m_break": 35.0, "mu_1": 10.0, "sigma_1": 1.0,
         "mu_2": 33.0, "sigma_2": 4.0, "m1_low": 6.0, "delta_m1": 3.0, "lambda_0": 0.8,
         "lambda_1": 0.1, "beta_q": 1.0, "m2_low": 4.0, "delta_m2": 3.0, "mu_chi": 0.2,
         "sigma_chi": 0.2, "mu_t": 0.5, "sigma_t": 1.0, "zeta": 0.5, "kappa": 2.5}

BLOBS = [("variance", float), ("xi", float), ("neff_inj", float), ("neff_ev_min", float)]


def chain_path(catalog: str):
    return cfg.CACHE_DIR / f"emcee_{catalog}.h5"


class LogPosterior:
    """ln posterior in unit-cube coordinates (= ln L where the cube's prior is flat)."""

    def __init__(self, like: pop.HierarchicalLikelihood, max_variance: float = 1.0):
        self.like = like
        self.max_variance = max_variance

    def __call__(self, u: np.ndarray):
        bad = (-np.inf, np.nan, np.nan, np.nan, np.nan)
        if np.any(u <= 0.0) or np.any(u >= 1.0):
            return bad
        t = self.like.terms(pop.prior_transform(u))
        blobs = (t["variance"], t["xi"], t["neff_inj"], float(np.nanmin(t["neff_ev"])))
        if not np.isfinite(t["lnl"]) or not t["variance"] < self.max_variance:
            return (-np.inf,) + blobs
        return (t["lnl"],) + blobs


def optimise(like: pop.HierarchicalLikelihood, start: dict | None = None,
             maxfev: int = 6000) -> dict:
    """Maximum-likelihood point (variance rule enforced), Powell in logit(u)."""
    from scipy.optimize import minimize

    x0 = np.array([(start or START)[n] for n in pop.NAMES])
    u0 = np.clip(pop.inverse_prior_transform(x0), 1e-4, 1 - 1e-4)
    post = LogPosterior(like)
    best = {"lnl": -np.inf}

    def f(v):
        u = 1.0 / (1.0 + np.exp(-v))
        r = post(u)
        if r[0] > best["lnl"]:
            best.update(lnl=r[0], u=u.copy(), variance=r[1])
        return 1e10 if not np.isfinite(r[0]) else -r[0]

    v0 = np.log(u0 / (1 - u0))
    t0 = time.time()
    res = minimize(f, v0, method="Powell", options={"maxfev": maxfev, "xtol": 1e-3,
                                                     "ftol": 1e-4})
    u = best["u"]
    return {"u": u.tolist(), "x": pop.prior_transform(u).tolist(), "lnl": best["lnl"],
            "variance": best["variance"], "nfev": int(res.nfev),
            "seconds": round(time.time() - t0, 1)}


def initial_walkers(post: LogPosterior, walkers: int, rng: np.random.Generator,
                    centre: dict | None = None, width: float = 0.08,
                    max_tries: int = 20000) -> np.ndarray:
    """Walkers spread uniformly in a box of +-width (unit-cube units) around a generic
    starting point; only points with a finite posterior (variance < 1) are kept."""
    u0 = np.clip(pop.inverse_prior_transform(np.array([(centre or START)[n] for n in pop.NAMES])),
                 1e-3, 1 - 1e-3)
    p0, tries = [], 0
    while len(p0) < walkers:
        if tries >= max_tries:
            raise RuntimeError(f"only {len(p0)} valid starting points in {tries} tries")
        u = np.clip(u0 + width * rng.uniform(-1, 1, pop.NDIM), 1e-4, 1 - 1e-4)
        tries += 1
        if np.isfinite(post(u)[0]):
            p0.append(u)
    return np.array(p0)


def sample(catalog: str, steps: int, walkers: int = 64, seed: int = cfg.RNG_SEED,
           threads: int | None = None, log_every: int = 50) -> None:
    import emcee
    import numba

    if threads:
        numba.set_num_threads(threads)
    like, info = inputs.build(catalog)
    post = LogPosterior(like)
    path = chain_path(catalog)
    backend = emcee.backends.HDFBackend(str(path), name="chain")
    rng = np.random.default_rng(seed)
    done = backend.iteration if backend.initialized else 0
    if done == 0:
        t0 = time.time()
        p0 = initial_walkers(post, walkers, rng)
        print(f"{catalog}: {like.n_events} events, {like.pe.n} PE samples, {like.inj.n} "
              f"found injections; {walkers} starting points in {time.time() - t0:.0f} s",
              flush=True)
        backend.reset(walkers, pop.NDIM)
        todo = steps
    else:
        # positions, ln L, blobs and the random state saved after the last step:
        # a resumed chain continues exactly as an uninterrupted one would
        p0 = backend.get_last_sample()
        todo = max(0, steps - done)
        print(f"{catalog}: resuming at step {done}", flush=True)
    moves = [(emcee.moves.DEMove(), 0.8), (emcee.moves.DESnookerMove(), 0.2)]
    np.random.seed(seed)           # emcee copies numpy's global RNG ...
    sampler = emcee.EnsembleSampler(walkers, pop.NDIM, post, moves=moves, backend=backend,
                                    blobs_dtype=BLOBS)
    if done == 0:                  # ... so seed its own copy (a resume restores it instead)
        sampler.random_state = np.random.RandomState(seed).get_state()
    t0 = time.time()
    for k, _state in enumerate(sampler.sample(p0, iterations=todo, progress=False), 1):
        if k % log_every == 0 or k == todo:
            it = backend.iteration
            lp = backend.get_log_prob()[-1]
            try:
                tau = np.nanmax(backend.get_autocorr_time(tol=0, discard=it // 3))
            except Exception:  # noqa: BLE001
                tau = np.nan
            acc = np.mean(backend.accepted / max(it, 1))
            print(f"  step {it}: lnL max {np.max(lp):.2f} median {np.median(lp):.2f}, "
                  f"accept {acc:.2f}, tau_max {tau:.0f}, "
                  f"{(time.time() - t0) / k:.2f} s/step", flush=True)


def load_chain(catalog: str, burn_frac: float = 0.4, thin: int | None = None) -> dict:
    """Posterior samples (physical hyperparameters) and blobs from the saved chain."""
    import emcee

    backend = emcee.backends.HDFBackend(str(chain_path(catalog)), name="chain", read_only=True)
    it = backend.iteration
    discard = int(burn_frac * it)
    tau = backend.get_autocorr_time(tol=0, discard=discard)
    th = thin or max(1, int(np.nanmax(tau) / 2))
    u = backend.get_chain(discard=discard, thin=th, flat=True)
    blobs = backend.get_blobs(discard=discard, thin=th, flat=True)
    lnl = backend.get_log_prob(discard=discard, thin=th, flat=True)
    x = np.array([pop.prior_transform(row) for row in u])
    return {"x": x, "u": u, "lnl": lnl, "blobs": blobs, "tau": tau, "iterations": it,
            "discard": discard, "thin": th, "walkers": backend.shape[0]}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--catalog", default="GWTC-5.0", choices=["GWTC-5.0", "GWTC-4.0"])
    ap.add_argument("--steps", type=int, default=4000)
    ap.add_argument("--walkers", type=int, default=64)
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--optimise-only", action="store_true")
    args = ap.parse_args(argv)
    if args.optimise_only:
        import numba
        numba.set_num_threads(args.threads)
        like, _ = inputs.build(args.catalog)
        opt = optimise(like)
        (cfg.CACHE_DIR / f"optimum_{args.catalog}.json").write_text(json.dumps(opt, indent=1))
        print(json.dumps(opt, indent=1))
        return 0
    sample(args.catalog, args.steps, args.walkers, threads=args.threads)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
