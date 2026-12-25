"""Sequential Monte Carlo (SMC) for the hyperposterior: the final samples.

Why not emcee. Its walkers move slowly through this 20-dimensional posterior
(autocorrelation times of ~200 steps) and drift out of a region they rarely
re-enter: a tail towards a lower, broader 10 Msun peak (mu_1 below 9 Msun,
sigma_1 ~1.5, m1_low ~6.7), which holds 9.4% of the GWTC-4.0 posterior. After
6,000 steps the chain had 2.3% there, and its 90% intervals were 20% too narrow
for a typical parameter and 50% for mu_1. Plain importance sampling from a
mixture fitted to the chain fails too: the posterior is pressed against the
variance cut, and a proposal wide enough for its tails throws half its draws
over that wall (61% of the mixture's draws, on GWTC-4.0). SMC started from the
same mixture (``--start chain``) fixed most widths but, with random-walk moves
only, found too little of the tail: the mixture does reach mu_1 < 9, but at the
posterior's tail samples the posterior-to-mixture density ratio is typically
~30 times what it is in the main region.

What works is SMC from the prior, finished by a long run of exact moves:

1. Draw particles from the prior, in v = logit(u) (u: the unit-cube coordinates
   of ``population.prior_transform``, where the prior is flat), keeping those that
   pass the variance cut until there are N. About 9% of the draws pass for
   GWTC-4.0, 3% for GWTC-5.0.
2. Move through the distributions prior x (L x c)^b, b from 0 to 1, where L is the
   likelihood (zero where the ln L variance reaches 1) and c converts the prior of
   ``prior_transform`` to the published one (``population.ln_prior_correction``).
   Each step of b is chosen so that the reweighted particles keep 70% of their
   effective sample size; then they are resampled.
3. After every step, Metropolis-Hastings moves let the duplicated particles spread
   out again: sweeps alternate between independence proposals from a Gaussian
   mixture fitted to the particles (which carry particles between separate
   regions in one jump) and random-walk proposals (particle covariance, scale
   tuned to ~25% acceptance), until the average particle has accepted MOVES[0]
   moves, or MOVES[1] at b = 1.
4. Polishing (``polish``): POLISH_SWEEPS more sweeps at b = 1, in which each tenth
   of the particles moves with a mixture fitted to the other nine tenths.

Steps 1-3 find the tail: early on, the tempered distributions are broad and the
tail is joined to the main peak. But they leave it too heavy. On GWTC-4.0, 24% of
the particles ended in the tail, against the reference's 9.4%, although inside
each region they matched the reference in all 20 parameters. Tempering favours
regions with more prior volume at small b (the tail has ~5 times the main
region's), and the weights hand the mass back to the main peak only as fast as
the moves let the particles there keep up with the narrowing target; here that
was about two accepted moves per particle per step. The moves of step 3 may add
to it: a mixture fitted to the particles it moves favours leaving sparsely
populated regions (``_split_moves``), and at small b that is the main peak. (On
test problems the steps needed the independence proposals, at least two moves
per step, and gentle steps: halving the effective sample size per step left
occasional outliers.)

Step 4 removes most of the excess. Its moves leave the posterior exactly
invariant, so particles distributed as the posterior stay put and any others
drift towards it. On GWTC-4.0 the tail's excess shrank by a factor e every ~50
sweeps at first, but only every ~150 by the end: after 240 sweeps (3.1 hours)
the tail held 10.5% of the particles, and the medians sat within 0.11 of the
reference's 90% half-widths (rms 0.046; a set of 1000 exact draws: 0.025). The
slowest parameter is m1_low, whose 90% range widened from 0.80 to 0.88 of the
reference's and was still widening. The reference is not exactly our posterior
either, and the two approach each other from opposite sides (``validate.py``:
``_variance_wall`` and ``reference_drift``).

The final particles are the hyperposterior. On GWTC-4.0 they are checked
against the LVK's own samples reweighted to our likelihood (``validate.py``),
which needs no sampler at all.

A run takes hours, so it saves its state after every stage of tempering and
every block of polishing (``data/cache/refined_<catalog>_<start>_checkpoint.npz``
and ``..._polished_checkpoint.npz``). Run the same command again after an
interruption and it carries on from there; it ends exactly where an
uninterrupted run would. The tempered particles are cached on their own, and the
polishing checkpoint is kept, so more polishing sweeps continue from the last one.

    python refine.py --catalog GWTC-4.0                   # from the prior (the default)
    python refine.py --catalog GWTC-4.0 --tempering-only  # stop after step 3
    python refine.py --catalog GWTC-4.0 --start chain     # from the emcee chain, for comparison
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import numpy as np
from scipy.special import expit, logsumexp

import config as cfg
import inputs
import population as pop

N_PARTICLES = 1000
N_COMPONENTS = 6
WIDEN = 1.5
DEFENSIVE = (0.1, 2.0, 3.0)  # weight, width relative to the overall covariance, t dof
N_FIT = 20000                # chain samples used to fit the starting mixture
ESS_FRACTION = 0.7           # each tempering step keeps 70% of the effective sample size
MOVES = (2.0, 6.0)           # accepted moves per particle: per step, and at the end
MAX_SWEEPS = (12, 30)
#: the mixture fitted to the particles for independence moves: components, widening,
#: defensive (weight, width, t dof), covariance floor
MIX = (8, 1.0, (0.05, 1.5, 5.0), 1e-5)
#: start from q restricted to the target's support (see smc)
FILL_SUPPORT = True
#: after tempering: Metropolis-Hastings sweeps on the posterior itself (b = 1), in
#: blocks of POLISH_BLOCK (independence, random walk, independence), the mixture
#: refitted to the particles before every block
POLISH_SWEEPS = 240
POLISH_BLOCK = 3
#: each of POLISH_FOLDS groups of particles moves with a mixture (components, widening,
#: defensive part, covariance floor) fitted to the other groups
POLISH_FOLDS = 10
POLISH_MIX = (4, 1.0, (0.05, 1.5, 5.0), 1e-5)
#: the region that tempering leaves over-weighted, tracked while polishing
TAIL = ("mu_1", 9.0)


STARTS = ("prior", "chain")


def path(catalog: str, start: str = "prior"):
    """The particles at the end of tempering."""
    return cfg.CACHE_DIR / f"refined_{catalog}_{start}.npz"


def summary_path(catalog: str, start: str = "prior"):
    return cfg.CACHE_DIR / f"refined_{catalog}_{start}.json"


def checkpoint_path(catalog: str, start: str = "prior"):
    return cfg.CACHE_DIR / f"refined_{catalog}_{start}_checkpoint.npz"


def polish_path(catalog: str, start: str = "prior"):
    """The final particles: tempering, then POLISH_SWEEPS sweeps at b = 1."""
    return cfg.CACHE_DIR / f"refined_{catalog}_{start}_polished.npz"


def polish_summary_path(catalog: str, start: str = "prior"):
    return cfg.CACHE_DIR / f"refined_{catalog}_{start}_polished.json"


def polish_checkpoint_path(catalog: str, start: str = "prior"):
    return cfg.CACHE_DIR / f"refined_{catalog}_{start}_polished_checkpoint.npz"


def _save_checkpoint(path, tag: str, arrays: dict, meta: dict) -> None:
    """Save the sampler's state. It is written to a temporary file that then replaces
    the old checkpoint, so an interruption while writing leaves the previous one."""
    path = Path(path)
    tmp = path.with_name(path.stem + ".partial.npz")
    np.savez(tmp, meta=np.array(json.dumps({"tag": tag, **meta})), **arrays)
    os.replace(tmp, path)


def _load_checkpoint(path, tag: str):
    """(meta, arrays) saved by an earlier, interrupted run with the same tag, or None."""
    if path is None or not Path(path).exists():
        return None
    with np.load(path) as z:
        meta = json.loads(str(z["meta"]))
        if meta.pop("tag", None) != tag:
            return None
        return meta, {k: z[k] for k in z.files if k != "meta"}


class Proposal:
    """A mixture of multivariate normal and Student-t components in v = logit(u)."""

    def __init__(self, weights, means, covs, dof=None):
        self.w = np.asarray(weights, float) / np.sum(weights)
        self.mu = np.asarray(means, float)
        self.chol = np.linalg.cholesky(np.asarray(covs, float))
        self.logdet = 2.0 * np.log(np.diagonal(self.chol, axis1=1, axis2=2)).sum(axis=1)
        self.dof = np.full(self.w.size, np.inf) if dof is None else np.asarray(dof, float)

    @classmethod
    def fit(cls, v: np.ndarray, seed: int, n_components: int = N_COMPONENTS,
            widen: float = WIDEN, defensive=DEFENSIVE, reg_covar: float = 1e-6) -> "Proposal":
        from sklearn.mixture import GaussianMixture

        gm = GaussianMixture(n_components, covariance_type="full", reg_covar=reg_covar,
                             random_state=seed, max_iter=500).fit(v)
        f_def, s_def, nu = defensive
        w = np.concatenate([(1.0 - f_def) * gm.weights_, [f_def]])
        mu = np.vstack([gm.means_, v.mean(axis=0)])
        cov = np.concatenate([gm.covariances_ * widen ** 2,
                              [np.cov(v, rowvar=False) * s_def ** 2]])
        dof = np.concatenate([np.full(n_components, np.inf), [nu]])
        return cls(w, mu, cov, dof)

    def sample(self, n: int, rng: np.random.Generator) -> np.ndarray:
        k = rng.choice(self.w.size, size=n, p=self.w)
        z = rng.standard_normal((n, self.mu.shape[1]))
        nu = self.dof[k]
        t = np.where(np.isfinite(nu), rng.chisquare(np.where(np.isfinite(nu), nu, 1.0)) /
                     np.where(np.isfinite(nu), nu, 1.0), 1.0)
        return self.mu[k] + np.einsum("nij,nj->ni", self.chol[k], z) / np.sqrt(t)[:, None]

    def logpdf(self, v: np.ndarray) -> np.ndarray:
        from scipy.special import gammaln

        d = self.mu.shape[1]
        out = np.empty((v.shape[0], self.w.size))
        for k in range(self.w.size):
            y2 = (np.linalg.solve(self.chol[k], (v - self.mu[k]).T) ** 2).sum(axis=0)
            nu = self.dof[k]
            if np.isfinite(nu):
                core = (gammaln(0.5 * (nu + d)) - gammaln(0.5 * nu) - 0.5 * d * np.log(nu * np.pi)
                        - 0.5 * (nu + d) * np.log1p(y2 / nu))
            else:
                core = -0.5 * y2 - 0.5 * d * np.log(2 * np.pi)
            out[:, k] = np.log(self.w[k]) - 0.5 * self.logdet[k] + core
        return logsumexp(out, axis=1)


class PriorStart:
    """The prior as the starting distribution, in v = logit(u): u is uniform on the unit
    cube of ``population.prior_transform``, so every v_k is standard logistic. The
    tempered targets are then prior x (likelihood x prior correction)^b."""

    def __init__(self, d: int):
        self.d = d

    def sample(self, n: int, rng: np.random.Generator) -> np.ndarray:
        u = rng.uniform(size=(n, self.d))
        return np.log(u) - np.log1p(-u)

    @staticmethod
    def logpdf(v: np.ndarray) -> np.ndarray:
        return -np.sum(np.logaddexp(0.0, -v) + np.logaddexp(0.0, v), axis=1)


def log_target(v: np.ndarray, post) -> tuple[np.ndarray, np.ndarray]:
    """ln posterior density in v = logit(u), and the blobs (variance, xi, neff_inj)."""
    u = expit(v)
    lt = np.empty(len(v))
    blobs = np.empty((len(v), 3))
    for i, ui in enumerate(u):
        ui = np.clip(ui, 1e-15, 1 - 1e-15)
        try:
            r = post(ui)
        except (ZeroDivisionError, OverflowError, FloatingPointError):
            # e.g. a Gaussian peak lying entirely below m1_low: the truncated normal
            # has no mass left to normalise, the model is undefined there (the LVK's
            # code returns NaN), so the posterior is zero
            lt[i], blobs[i] = -np.inf, np.nan
            continue
        x = pop.prior_transform(ui)
        lt[i] = r[0] + pop.ln_prior_correction(x) if np.isfinite(r[0]) else -np.inf
        blobs[i] = r[1], r[2], r[3]
    # Jacobian du/dv = u (1 - u) per coordinate, in a form that cannot overflow
    lt -= np.sum(np.logaddexp(0.0, -v) + np.logaddexp(0.0, v), axis=1)
    return lt, blobs


def _ess(lw: np.ndarray) -> float:
    ok = np.isfinite(lw)
    if not ok.any():
        return 0.0
    w = np.exp(lw[ok] - np.max(lw[ok]))
    return float(w.sum() ** 2 / np.sum(w ** 2))


def _next_beta(beta: float, d: np.ndarray) -> float:
    """The next tempering exponent: the effective sample size falls to ESS_FRACTION of
    what it is just above beta (particles outside the variance cut drop out first)."""
    target = ESS_FRACTION * _ess(1e-9 * d)
    if _ess((1.0 - beta) * d) >= target:
        return 1.0
    lo, hi = beta, 1.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if _ess((mid - beta) * d) >= target:
            lo = mid
        else:
            hi = mid
    return max(lo, beta + 1e-6)


def _resample(lw: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    w = np.exp(lw - np.max(lw[np.isfinite(lw)]))
    w[~np.isfinite(w)] = 0.0
    cdf = np.cumsum(w / w.sum())
    pos = (rng.uniform() + np.arange(w.size)) / w.size
    return np.minimum(np.searchsorted(cdf, pos), w.size - 1)


def _moves(v, lq, lt, blobs, beta, q, target, rng, scale, need, max_sweeps):
    """Metropolis-Hastings moves on q^(1-beta) target^beta (arrays updated in place) until
    the average particle has accepted `need` moves. Returns the tuned scale and statistics.

    Sweeps alternate between two kernels, each leaving the tempered target invariant:
    * independence proposals from a Gaussian mixture fitted to the particles themselves.
      These jump between separate regions of the posterior in one step, which is what
      keeps the weights of separate modes right (random walks alone let them drift);
    * random-walk proposals with the particles' covariance, scale tuned to ~25%
      acceptance, which refine positions locally."""
    n, d = v.shape
    cov = np.cov(v, rowvar=False)
    chol = np.linalg.cholesky(cov + 1e-9 * np.eye(d))
    g = Proposal.fit(v, seed=int(rng.integers(2 ** 31)), n_components=MIX[0], widen=MIX[1],
                     defensive=MIX[2], reg_covar=MIX[3])
    lg = g.logpdf(v)
    accepted = np.zeros(n)
    rates = {"independence": [], "random_walk": []}
    sweeps = 0
    while sweeps < max_sweeps and accepted.mean() < need:
        independent = sweeps % 2 == 0
        if independent:
            prop = g.sample(n, rng)
        else:
            prop = v + scale * rng.standard_normal((n, d)) @ chol.T
        lg_p = g.logpdf(prop)
        lq_p = q.logpdf(prop)
        lt_p, b_p = target(prop)
        with np.errstate(invalid="ignore"):
            log_a = (1.0 - beta) * (lq_p - lq) + beta * (lt_p - lt)
            if independent:
                log_a += lg - lg_p
        log_a[~np.isfinite(lt_p)] = -np.inf
        acc = np.log(rng.uniform(size=n)) < log_a
        v[acc], lq[acc], lt[acc], blobs[acc], lg[acc] = (prop[acc], lq_p[acc], lt_p[acc],
                                                          b_p[acc], lg_p[acc])
        accepted += acc
        rate = float(acc.mean())
        sweeps += 1
        if independent:
            rates["independence"].append(rate)
        else:
            rates["random_walk"].append(rate)
            # keep the acceptance near a quarter (optimal for random-walk Metropolis)
            scale *= float(np.exp(np.clip(rate - 0.25, -0.5, 0.5)))
    mean = lambda r: float(np.mean(r)) if r else float("nan")  # noqa: E731
    return scale, {"sweeps": sweeps,
                   "acceptance": float(np.mean(rates["independence"] + rates["random_walk"])),
                   "acceptance_independence": mean(rates["independence"]),
                   "acceptance_random_walk": mean(rates["random_walk"]),
                   "accepted_per_particle": float(accepted.mean()),
                   "never_moved": float(np.mean(accepted == 0))}


def smc(q: Proposal, target, n: int, rng: np.random.Generator, label: str = "",
        log=print, checkpoint=None, tag: str = "") -> tuple[np.ndarray, np.ndarray, dict]:
    """Tempered sequential Monte Carlo from q to `target` (v -> (ln density, blobs)).

    The particles start from q restricted to the target's support (draws from q
    that the target rejects, e.g. beyond the variance cut, are replaced by new
    draws), so the first tempering step does not have to rebuild the population
    from the few draws that happen to land inside it.

    With `checkpoint` (a path), the state is saved after every batch of starting
    draws and after every stage, and a later call with the same `tag` carries on
    from there. The random generator's state is saved too, so an interrupted run
    ends exactly where an uninterrupted one would.
    Returns the particles, their blobs and the run's statistics."""
    t0 = time.time()
    saved = _load_checkpoint(checkpoint, tag)
    elapsed0, resumes, n_eval = 0.0, 0, 0
    if saved is not None:
        meta, arr = saved
        rng.bit_generator.state = meta["rng"]
        elapsed0, resumes, n_eval = meta["elapsed"], meta["resumes"] + 1, meta["n_eval"]
        if log:
            log(f"  {label}: resuming from the checkpoint ({meta['phase']}, beta "
                f"{meta.get('beta', 0.0):.4f}, {elapsed0:.0f} s so far)", flush=True)

    def clock() -> float:
        return elapsed0 + time.time() - t0

    def save(phase: str, arrays: dict, **extra) -> None:
        if checkpoint is not None:
            _save_checkpoint(checkpoint, tag, arrays,
                             {"phase": phase, "rng": rng.bit_generator.state,
                              "elapsed": clock(), "resumes": resumes, "n_eval": n_eval, **extra})

    if saved is not None and meta["phase"] == "tempering":
        v, lq, lt, blobs = arr["v"], arr["lq"], arr["lt"], arr["blobs"]
        beta, scale, ln_z = meta["beta"], meta["scale"], meta["ln_z"]
        stages, invalid = meta["stages"], meta["invalid"]
    else:
        if saved is not None:
            v, lt, blobs = arr["v"], arr["lt"], arr["blobs"]
        else:
            v = q.sample(n, rng)
            lt, blobs = target(v)
            n_eval = n
            save("start", {"v": v, "lt": lt, "blobs": blobs})
        keep = np.isfinite(lt)
        while FILL_SUPPORT and keep.sum() < n:
            rate = max(keep.mean(), 1e-3) if len(keep) else 1e-3
            m = int(min(max(1.2 * (n - keep.sum()) / rate, 64), 20 * n))
            v2 = q.sample(m, rng)
            lt2, b2 = target(v2)
            n_eval += m
            v, lt, blobs = np.vstack([v, v2]), np.concatenate([lt, lt2]), np.vstack([blobs, b2])
            keep = np.isfinite(lt)
            save("start", {"v": v, "lt": lt, "blobs": blobs})
            if log:
                log(f"  {label}: start: {keep.sum()} of {len(keep)} draws inside the support "
                    f"({clock():.0f} s)", flush=True)
        invalid = float(np.mean(~keep))
        idx = np.flatnonzero(keep)[:n] if FILL_SUPPORT else np.arange(n)
        v, lt, blobs = v[idx], lt[idx], blobs[idx]
        lq = q.logpdf(v)
        beta, scale = 0.0, 2.38 / np.sqrt(v.shape[1])
        ln_z = 0.0
        stages = []
    while beta < 1.0:
        d = lt - lq
        new = _next_beta(beta, d)
        lw = (new - beta) * d
        ok = np.isfinite(lw)
        ln_z += float(logsumexp(lw[ok]) - np.log(lw.size))
        ess = _ess(lw)
        keep = _resample(lw, rng)
        v, lq, lt, blobs = v[keep], lq[keep], lt[keep], blobs[keep]
        beta = new
        final = beta >= 1.0
        scale, st = _moves(v, lq, lt, blobs, beta, q, target, rng, scale,
                           MOVES[1] if final else MOVES[0],
                           MAX_SWEEPS[1] if final else MAX_SWEEPS[0])
        n_eval += st["sweeps"] * n
        stages.append({"beta": round(beta, 5), "ess_before_resampling": round(ess, 1),
                       "scale": round(scale, 3), **st})
        save("tempering", {"v": v, "lq": lq, "lt": lt, "blobs": blobs}, beta=beta,
             scale=scale, ln_z=ln_z, stages=stages, invalid=invalid)
        if log:
            log(f"  {label}: beta {beta:.4f}  ESS {ess:7.1f}  sweeps {st['sweeps']:2d}  "
                f"acceptance {st['acceptance_independence']:.2f} (independence) "
                f"{st['acceptance_random_walk']:.2f} (random walk)  "
                f"({clock():.0f} s)", flush=True)
    return v, blobs, {"stages": stages, "n_evaluations": n_eval, "frac_start_invalid": invalid,
                      "ln_evidence_vs_q": ln_z, "seconds": clock(), "resumes": resumes}


def _split_moves(v, lt, blobs, target, rng, scale, sweeps, folds=POLISH_FOLDS,
                 mix=POLISH_MIX):
    """Metropolis-Hastings sweeps on the target itself (b = 1) that leave it exactly
    invariant (arrays updated in place). Like ``_moves``, but the particles are split
    at random into `folds` groups and each group moves with the mixture and the
    covariance fitted to all the other groups.

    Why: a mixture fitted to the very particles it moves is denser at those particles
    than at fresh points from the same distribution (a Gaussian fitted to ~90 points
    in 10 dimensions overfits them), so in the acceptance ratio q(old)/q(new) they
    leave too easily, most of all where particles are few. On test_smc's toy
    posterior that drained the minor mode from 9% to 4% in 30 sweeps, while a
    mixture fitted to other points left it where it was. Fitting to the other nine
    tenths (rather than the other half) keeps the fits nearly as good as one to all
    the particles: on GWTC-4.0 it accepts 9% of independence proposals against 6%
    for halves. Returns the tuned scale and statistics."""
    n, d = v.shape
    parts = np.array_split(rng.permutation(n), folds)
    fits = []
    for k in range(folds):
        other = v[np.concatenate([parts[j] for j in range(folds) if j != k])]
        g = Proposal.fit(other, seed=int(rng.integers(2 ** 31)), n_components=mix[0],
                         widen=mix[1], defensive=mix[2], reg_covar=mix[3])
        chol = np.linalg.cholesky(np.cov(other, rowvar=False) + 1e-9 * np.eye(d))
        fits.append((g, chol))
    lg = np.empty(n)
    for k in range(folds):
        lg[parts[k]] = fits[k][0].logpdf(v[parts[k]])
    accepted = np.zeros(n)
    rates = {"independence": [], "random_walk": []}
    for s in range(sweeps):
        independent = s % 2 == 0
        prop, lg_p = np.empty_like(v), np.empty(n)
        for k in range(folds):
            g, chol = fits[k]
            idx = parts[k]
            if independent:
                prop[idx] = g.sample(len(idx), rng)
            else:
                prop[idx] = v[idx] + scale * rng.standard_normal((len(idx), d)) @ chol.T
            lg_p[idx] = g.logpdf(prop[idx])
        lt_p, b_p = target(prop)
        with np.errstate(invalid="ignore"):
            log_a = lt_p - lt + ((lg - lg_p) if independent else 0.0)
        log_a[~np.isfinite(lt_p)] = -np.inf
        acc = np.log(rng.uniform(size=n)) < log_a
        v[acc], lt[acc], blobs[acc], lg[acc] = prop[acc], lt_p[acc], b_p[acc], lg_p[acc]
        accepted += acc
        rate = float(acc.mean())
        if independent:
            rates["independence"].append(rate)
        else:
            rates["random_walk"].append(rate)
            scale *= float(np.exp(np.clip(rate - 0.25, -0.5, 0.5)))
    mean = lambda r: float(np.mean(r)) if r else float("nan")  # noqa: E731
    return scale, {"sweeps": sweeps,
                   "acceptance_independence": mean(rates["independence"]),
                   "acceptance_random_walk": mean(rates["random_walk"]),
                   "accepted_per_particle": float(accepted.mean())}


def polish(v: np.ndarray, target, rng: np.random.Generator, scale: float,
           sweeps: int = POLISH_SWEEPS, block: int = POLISH_BLOCK, track=None,
           label: str = "", log=print, checkpoint=None, tag: str = ""):
    """Metropolis-Hastings sweeps on `target` itself (b = 1), starting from particles v.

    The moves are those of the tempering stages at b = 1, except that each tenth of
    the particles moves with a mixture fitted to the other nine tenths
    (``_split_moves``), in blocks of `block` sweeps with fresh groups and mixtures
    before every block; `sweeps` sweeps in all. They leave the posterior exactly
    invariant, so particles that are not yet distributed as the posterior drift
    towards it, and those that are stay put. Tempering leaves a region with much
    prior volume over-populated (see the module notes); these sweeps carry the
    excess back. `track(v)` returns statistics
    (a dict) that are recorded after every block. With `checkpoint`, the state is
    saved after every block, as in ``smc``. The path does not depend on `sweeps`
    (the run's first n sweeps are the same whatever the total), so a run with more
    sweeps carries on from where a shorter one ended.
    Returns the particles, their ln densities and blobs, and the run's statistics."""
    t0 = time.time()
    saved = _load_checkpoint(checkpoint, tag)
    if saved is not None and saved[0]["done"] > sweeps:
        saved = None                       # saved by a longer run: start afresh
    elapsed0, resumes = 0.0, 0
    if saved is not None:
        meta, arr = saved
        rng.bit_generator.state = meta["rng"]
        elapsed0, resumes = meta["elapsed"], meta["resumes"] + 1
        v, lt, blobs = arr["v"], arr["lt"], arr["blobs"]
        done, scale, n_eval, history = meta["done"], meta["scale"], meta["n_eval"], meta["history"]
        if log:
            log(f"  {label}: carrying on with the polishing from the checkpoint ({done} of "
                f"{sweeps} sweeps, {elapsed0:.0f} s so far)", flush=True)

    def clock() -> float:
        return elapsed0 + time.time() - t0

    def save() -> None:
        if checkpoint is not None:
            _save_checkpoint(checkpoint, tag, {"v": v, "lt": lt, "blobs": blobs},
                             {"rng": rng.bit_generator.state, "elapsed": clock(),
                              "resumes": resumes, "done": done, "scale": scale,
                              "n_eval": n_eval, "history": history})

    if saved is None:
        v = np.array(v, float)
        lt, blobs = target(v)
        if not np.all(np.isfinite(lt)):
            raise ValueError("polish: every particle must lie inside the target's support")
        done, n_eval = 0, len(v)
        history = [{"sweeps": 0, "seconds": round(clock(), 1), **(track(v) if track else {})}]
        save()
    while done < sweeps:
        scale, st = _split_moves(v, lt, blobs, target, rng, scale, min(block, sweeps - done))
        done += st["sweeps"]
        n_eval += st["sweeps"] * len(v)
        history.append({"sweeps": done, "seconds": round(clock(), 1),
                        "acceptance_independence": round(st["acceptance_independence"], 3),
                        "acceptance_random_walk": round(st["acceptance_random_walk"], 3),
                        "accepted_per_particle": round(st["accepted_per_particle"], 2),
                        **(track(v) if track else {})})
        save()
        if log:
            shown = {k: val for k, val in history[-1].items()
                     if k not in ("sweeps", "seconds") and not isinstance(val, (list, dict))}
            log(f"  {label}: polishing, sweep {done} of {sweeps}  "
                + "  ".join(f"{k} {val}" for k, val in shown.items())
                + f"  ({clock():.0f} s)", flush=True)
    return v, lt, blobs, {"history": history, "n_evaluations": n_eval, "seconds": clock(),
                          "resumes": resumes}


def _track(v: np.ndarray) -> dict:
    """What the polishing records after every block: the tail's share of the particles
    and every hyperparameter's 5th, 50th and 95th percentiles."""
    x = np.array([pop.prior_transform(row) for row in expit(v)])
    return {"tail_fraction": round(float(np.mean(x[:, pop.IDX[TAIL[0]]] < TAIL[1])), 4),
            "quantiles": np.round(np.quantile(x, [0.05, 0.5, 0.95], axis=0), 4).tolist()}


def chain_proposal(catalog: str, seed: int = cfg.RNG_SEED + 7) -> Proposal:
    """The starting mixture of ``--start chain``: fitted to N_FIT draws of the emcee chain
    (last 60%), every component widened by WIDEN, plus the defensive Student-t."""
    import infer

    ch = infer.load_chain(catalog, thin=1)
    u = np.clip(ch["u"], 1e-12, 1 - 1e-12)
    v_chain = np.log(u) - np.log1p(-u)
    pick = np.random.default_rng(seed).choice(len(v_chain), size=min(N_FIT, len(v_chain)),
                                              replace=False)
    return Proposal.fit(v_chain[pick], seed)


def settings(start: str, n_particles: int, seed: int, chain_iterations: int | None = None) -> dict:
    """Everything a cached result depends on."""
    out = {"start": start, "start_inside_support": True,
           "n_particles": n_particles, "seed": seed, "moves": list(MOVES),
           "max_sweeps": list(MAX_SWEEPS), "ess_fraction": ESS_FRACTION,
           "mix": [MIX[0], MIX[1], list(MIX[2]), MIX[3]]}
    if start == "chain":
        out.update({"chain_iterations": chain_iterations, "components": N_COMPONENTS,
                    "widen": WIDEN, "defensive": list(DEFENSIVE), "n_fit": N_FIT})
    return out


def refine(catalog: str, threads: int | None = None, seed: int = cfg.RNG_SEED + 7,
           force: bool = False, n_particles: int = N_PARTICLES, start: str = "prior",
           polished: bool = True) -> dict:
    """The hyperposterior of one catalogue: SMC from the prior (default) or from a
    mixture fitted to the emcee chain (start="chain"), then, unless polished=False,
    POLISH_SWEEPS Metropolis-Hastings sweeps at b = 1. The two parts are cached
    separately; each reruns when its settings change, or with force."""
    r = _tempered(catalog, threads, seed, force, n_particles, start)
    return _polished(catalog, r, threads, seed, force, start) if polished else r


def _polished(catalog: str, r: dict, threads: int | None, seed: int, force: bool,
              start: str) -> dict:
    import hashlib

    import infer

    want = {**json.loads(str(r["settings"])), "polish_sweeps": POLISH_SWEEPS,
            "polish_block": POLISH_BLOCK, "polish_folds": POLISH_FOLDS,
            "polish_mix": [POLISH_MIX[0], POLISH_MIX[1], list(POLISH_MIX[2]), POLISH_MIX[3]],
            "tempered_particles":
                hashlib.md5(np.ascontiguousarray(r["v"]).tobytes()).hexdigest()[:12]}
    if polish_path(catalog, start).exists() and not force:
        with np.load(polish_path(catalog, start)) as z:
            if "settings" in z.files and json.loads(str(z["settings"])) == want:
                return {k: z[k] for k in z.files}
    if threads:
        import numba
        numba.set_num_threads(threads)
    if force:
        polish_checkpoint_path(catalog, start).unlink(missing_ok=True)
    like, _ = inputs.build(catalog)
    post = infer.LogPosterior(like)
    scale = json.loads(str(r["stages_json"]))[-1]["scale"]
    # the checkpoint's tag leaves out the number of sweeps, and the checkpoint is kept
    # after the run, so that more sweeps can be added later without repeating these
    tag = json.dumps({"catalog": catalog, **{k: val for k, val in want.items()
                                              if k != "polish_sweeps"}}, sort_keys=True)
    v, _, blobs, info = polish(r["v"], lambda vv: log_target(vv, post),
                               np.random.default_rng([seed, 1]), scale, track=_track,
                               label=f"{catalog}, {start} start",
                               checkpoint=polish_checkpoint_path(catalog, start), tag=tag)
    x = np.array([pop.prior_transform(row) for row in expit(v)])
    out = {
        "x": x, "xi": blobs[:, 1], "variance": blobs[:, 0], "v": v,
        "settings": np.array(json.dumps(want)),
        "n_particles": r["n_particles"],
        "n_evaluations": np.array(int(r["n_evaluations"]) + info["n_evaluations"]),
        "frac_start_over_cut": r["frac_start_over_cut"],
        "ln_evidence_vs_q": r["ln_evidence_vs_q"],
        "n_distinct": np.array(np.unique(v, axis=0).shape[0]),
        "stages_json": r["stages_json"],
        "seconds": np.array(float(r["seconds"]) + info["seconds"]),
        "resumes": np.array((int(r["resumes"]) if "resumes" in r else 0) + info["resumes"]),
        "tempering_evaluations": r["n_evaluations"], "tempering_seconds": r["seconds"],
        "polish_json": np.array(json.dumps(info["history"])),
        "polish_evaluations": np.array(info["n_evaluations"]),
        "polish_seconds": np.array(info["seconds"]),
    }
    np.savez(polish_path(catalog, start), **out)
    polish_summary_path(catalog, start).write_text(json.dumps(summary(out), indent=1))
    return out


def _tempered(catalog: str, threads: int | None, seed: int, force: bool, n_particles: int,
              start: str) -> dict:
    """The tempering part of ``refine`` (sequential Monte Carlo up to b = 1)."""
    import infer

    ch = infer.load_chain(catalog, thin=1) if start == "chain" else None
    want = settings(start, n_particles, seed, ch["iterations"] if ch else None)
    if path(catalog, start).exists() and not force:
        with np.load(path(catalog, start)) as z:
            if "settings" in z.files and json.loads(str(z["settings"])) == want:
                return {k: z[k] for k in z.files}
    if threads:
        import numba
        numba.set_num_threads(threads)
    if force:
        checkpoint_path(catalog, start).unlink(missing_ok=True)
    rng = np.random.default_rng(seed)
    like, _ = inputs.build(catalog)
    post = infer.LogPosterior(like)
    q = PriorStart(pop.NDIM) if start == "prior" else chain_proposal(catalog, seed)
    v, blobs, info = smc(q, lambda vv: log_target(vv, post), n_particles, rng,
                         f"{catalog}, {start} start", checkpoint=checkpoint_path(catalog, start),
                         tag=json.dumps({"catalog": catalog, **want}, sort_keys=True))
    x = np.array([pop.prior_transform(row) for row in expit(v)])
    out = {
        "x": x, "xi": blobs[:, 1], "variance": blobs[:, 0], "v": v,
        "settings": np.array(json.dumps(want)),
        "n_particles": np.array(n_particles), "n_evaluations": np.array(info["n_evaluations"]),
        "frac_start_over_cut": np.array(info["frac_start_invalid"]),
        "ln_evidence_vs_q": np.array(info["ln_evidence_vs_q"]),
        "n_distinct": np.array(np.unique(v, axis=0).shape[0]),
        "stages_json": np.array(json.dumps(info["stages"])),
        "seconds": np.array(info["seconds"]),
        "resumes": np.array(info["resumes"]),
    }
    np.savez(path(catalog, start), **out)
    summary_path(catalog, start).write_text(json.dumps(summary(out), indent=1))
    checkpoint_path(catalog, start).unlink(missing_ok=True)
    return out


def summary(r: dict) -> dict:
    stages = json.loads(str(r["stages_json"]))
    last = stages[-1]
    out = {"particles": int(r["n_particles"]), "stages": len(stages),
           "evaluations": int(r["n_evaluations"]), "seconds": round(float(r["seconds"]), 1),
           "resumed_after_interruptions": int(r["resumes"]) if "resumes" in r else 0,
           "frac_start_over_variance_cut": round(float(r["frac_start_over_cut"]), 3),
           "distinct_particles": int(r["n_distinct"]),
           "final_acceptance": round(last["acceptance"], 3),
           "final_accepted_moves_per_particle": round(last["accepted_per_particle"], 2),
           "final_never_moved": round(last["never_moved"], 4),
           "final_acceptance_independence": round(last["acceptance_independence"], 3),
           "betas": [st["beta"] for st in stages],
           "settings": json.loads(str(r["settings"]))}
    if "polish_json" in r:
        out.update({"tempering_evaluations": int(r["tempering_evaluations"]),
                    "tempering_seconds": round(float(r["tempering_seconds"]), 1),
                    "polish": polish_summary(json.loads(str(r["polish_json"])),
                                             int(r["polish_evaluations"]),
                                             float(r["polish_seconds"]))})
    return out


def polish_summary(history: list, evaluations: int, seconds: float, window: int = 60) -> dict:
    """The polishing in brief: the tail's share before and after (and after every block),
    and how far the particles still moved over the last `window` sweeps: each
    hyperparameter's median shift and the change of the tail's share (with 1000
    particles, sampling noise alone moves a median by ~0.03 of its 90% half-width
    and the tail's share by ~0.01)."""
    first, last = history[0], history[-1]
    then = min(history, key=lambda h: abs(h["sweeps"] - (last["sweeps"] - window)))
    q_now, q_then = np.array(last["quantiles"]), np.array(then["quantiles"])
    shift = (q_now[1] - q_then[1]) / (0.5 * (q_now[2] - q_now[0]))
    worst = int(np.argmax(np.abs(shift)))
    moves = history[1:]
    return {"sweeps": last["sweeps"], "evaluations": evaluations, "seconds": round(seconds, 1),
            "tail": f"{TAIL[0]} < {TAIL[1]}",
            "tail_fraction_before": first["tail_fraction"],
            "tail_fraction_after": last["tail_fraction"],
            "tail_fraction_by_sweep": {h["sweeps"]: h["tail_fraction"] for h in history},
            "acceptance_independence": round(float(np.mean(
                [h["acceptance_independence"] for h in moves])), 3),
            "acceptance_random_walk": round(float(np.mean(
                [h["acceptance_random_walk"] for h in moves])), 3),
            "accepted_moves_per_particle": round(float(np.sum(
                [h["accepted_per_particle"] for h in moves])), 1),
            "last_sweeps": {"window": last["sweeps"] - then["sweeps"],
                            "largest_median_shift_in_half_widths": {
                                "parameter": pop.NAMES[worst],
                                "shift": round(float(shift[worst]), 3)},
                            "rms_median_shift_in_half_widths": round(float(
                                np.sqrt(np.mean(shift ** 2))), 3),
                            "tail_fraction_change": round(last["tail_fraction"]
                                                          - then["tail_fraction"], 4)}}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--catalog", default="GWTC-5.0", choices=["GWTC-5.0", "GWTC-4.0"])
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--start", default="prior", choices=STARTS)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--tempering-only", action="store_true",
                    help="stop at the end of tempering (no polishing sweeps)")
    args = ap.parse_args(argv)
    r = refine(args.catalog, threads=args.threads, force=args.force, start=args.start,
               polished=not args.tempering_only)
    print(json.dumps(summary(r), indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
