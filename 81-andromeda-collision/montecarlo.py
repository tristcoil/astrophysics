"""Monte Carlo over the measured inputs: draw them, turn them into orbits, count the mergers.

Sampling follows Sawala et al. (2025) exactly: quantity number k (in ``inputs.SAMPLING_ORDER``)
is drawn after ``np.random.seed(k)`` from a normal distribution truncated at +-2 sigma (scipy's
``truncnorm``). The same seeds in every scenario mean the same random numbers: two scenarios
that differ in one input differ in nothing else, so their difference is not Monte Carlo noise
(common random numbers).

Runs are cached in ``data/derived/runs/`` under a hash of everything that defines them.
"""

from __future__ import annotations

import hashlib
import json
import math
import time
from dataclasses import replace

import numpy as np
from scipy.stats import truncnorm

import config as cfg
import coords
import halos
import inputs
import orbits

RUN_DIR = cfg.DERIVED_DIR / "runs"
#: Bump when the orbit kernel or the bookkeeping changes, to invalidate cached runs.
CODE_VERSION = 4


# --- drawing samples ---------------------------------------------------------------------

def draw(scenario: inputs.Scenario, n: int, clip: float | None = None) -> dict[str, np.ndarray]:
    """Draw ``n`` samples of every quantity, seeded as Sawala et al. do."""
    clip = scenario.clip_sigma if clip is None else clip
    out = {}
    for k, name in enumerate(inputs.SAMPLING_ORDER):
        mean, sig = scenario.priors[name]
        np.random.seed(k)
        out[name] = truncnorm(-clip, clip, loc=mean, scale=sig).rvs(n)
    return out


def uniform_box(samples: dict, galaxy: str, ra_range, dec_range, seed: int = 1234) -> dict:
    """Replace one galaxy's proper motion by uniform draws over a box (for probability maps)."""
    rng = np.random.default_rng(seed)
    n = len(samples["m_MW"])
    s = dict(samples)
    s[f"pm_ra_cosdec_{galaxy}"] = rng.uniform(*ra_range, n)
    s[f"pm_dec_{galaxy}"] = rng.uniform(*dec_range, n)
    return s


def initial_conditions(samples: dict, galaxies) -> dict:
    """Galactocentric positions, velocities and halo parameters of every sample."""
    bodies = [g for g in inputs.GALAXIES if g in galaxies]
    S, n = len(samples["m_MW"]), len(bodies)
    pos = np.zeros((S, n, 3))
    vel = np.zeros((S, n, 3))
    for b, g in enumerate(bodies):
        if g == "MW":
            continue        # the Milky Way sits at the origin, at rest, before the COM shift
        ra, dec = coords.sky_position(g)
        x, v = coords.to_galactocentric(ra, dec, samples[f"dmod_{g}"], samples[f"pm_ra_cosdec_{g}"],
                                        samples[f"pm_dec_{g}"], samples[f"vr_{g}"])
        pos[:, b], vel[:, b] = x, v
    mass = np.stack([samples[f"m_{g}"] for g in bodies], axis=1)
    conc = np.stack([samples[f"c_{g}"] for g in bodies], axis=1)
    rs, r200, vmax = halos.nfw_parameters(mass, conc)
    return dict(bodies=bodies, pos=pos, vel=vel, mass=mass, conc=conc, rs=rs, r200=r200, vmax=vmax)


# --- running, with a cache ------------------------------------------------------------------

def _hash(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()[:20]


def simulate(scenario: inputs.Scenario, physics: orbits.Physics = orbits.SAWALA_PHYSICS,
             n: int = 10000, *, galaxies=None, samples: dict | None = None, tag: str = "",
             traj_every: int = 0, n_traj: int = 0, cache: bool = True, verbose: bool = True) -> dict:
    """Integrate ``n`` Monte Carlo samples of ``scenario`` with ``physics``; cached on disk.

    ``samples`` replaces the drawn inputs (e.g. a uniform proper-motion box); ``tag`` must then
    name it, since the cache key cannot see the arrays."""
    galaxies = tuple(galaxies or scenario.galaxies)
    if samples is not None and not tag:
        raise ValueError("custom samples need a tag for the cache key")
    key = _hash(dict(v=CODE_VERSION, priors=[scenario.priors[k] for k in inputs.SAMPLING_ORDER],
                     clip=scenario.clip_sigma, galaxies=galaxies, physics=physics.key(), n=n,
                     tag=tag, traj=(traj_every, n_traj)))
    path = RUN_DIR / f"{scenario.name}_{physics.name}_{'-'.join(galaxies)}_{n}_{key}.npz"
    if cache and path.exists():
        with np.load(path, allow_pickle=False) as z:
            res = {k: z[k] for k in z.files}
        res["bodies"] = [str(b) for b in res["bodies"]]
        return res
    if samples is None:
        samples = draw(scenario, n)
    ic = initial_conditions(samples, galaxies)
    t0 = time.time()
    out = orbits.run(ic["pos"], ic["vel"], ic["mass"], ic["conc"], ic["rs"], ic["r200"], ic["vmax"],
                     physics, traj_every=traj_every, n_traj=n_traj)
    if verbose:
        print(f"    {scenario.name} / {physics.name} / {'-'.join(galaxies)}: {n} samples in "
              f"{time.time() - t0:.1f} s", flush=True)
    res = {k: v for k, v in out.items() if v is not None and k not in ("n",)}
    res.update({f"in_{k}": v for k, v in samples.items()})
    res.update(mass0=ic["mass"], pos0=ic["pos"], vel0=ic["vel"], rs=ic["rs"], r200=ic["r200"],
               vmax=ic["vmax"], bodies=np.array(ic["bodies"]), nt=out["nt"], dt=out["dt"])
    if cache:
        RUN_DIR.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp.npz")
        np.savez_compressed(tmp, **res)
        tmp.replace(path)
    res["bodies"] = list(ic["bodies"])
    return res


# --- what happened ----------------------------------------------------------------------------

def _first_removal(rm: np.ndarray, a: int, b: int) -> np.ndarray:
    ra, rb = rm[:, a], rm[:, b]
    return np.where(ra >= 0, np.where(rb >= 0, np.minimum(ra, rb), ra), rb)


def sawala_summary(res: dict) -> dict:
    """Sawala et al.'s per-sample summary arrays (``calculate_mergers``), quirks included.

    * the merger index of a pair is the step at which *either* galaxy was absorbed by anything,
      so M31 swallowed by the Milky Way counts as an "M33-M31 merger";
    * the index is the loop step i that found the merger, whose state is at time (i+1) dt: the
      recorded time i dt is one step early;
    * the minimum distance skips the last state before the merger, and a galaxy absorbed earlier
      sits at (0, 0, 0) in the final saved state, so the survivor's distance from the origin
      enters the minimum."""
    bodies = list(res["bodies"])
    idx = {g: i for i, g in enumerate(bodies)}
    n, S = len(bodies), res["rm_step"].shape[0]
    out = {}
    for a, b, label in (("M31", "MW", "M31_MW"), ("LMC", "MW", "LMC_MW"), ("M33", "M31", "M33_M31")):
        if a not in idx or b not in idx:
            continue
        ia, ib = idx[a], idx[b]
        first = _first_removal(res["rm_step"], ia, ib)
        dmin = res["dmin"][:, orbits.pair_index(ia, ib, n)].copy()
        rem_a, rem_b = res["rm_step"][:, ia] >= 0, res["rm_step"][:, ib] >= 0
        one = rem_a ^ rem_b
        surv = np.where(rem_a, ib, ia)
        d_end = np.linalg.norm(res["pos_end"][np.arange(S), surv], axis=1)
        dmin = np.where(one & (d_end > 0), np.minimum(dmin, d_end), dmin)
        out[f"idx_merger_{label}"] = first
        out[f"t_m_{label}_array"] = np.where(first >= 0, first * float(res["dt"]), 11.0)
        out[f"dmin_{label}_array"] = dmin
    return out


def merger_times_gyr(res: dict, a: str = "MW", b: str = "M31") -> np.ndarray:
    """True time (Gyr) at which a and b (or what has absorbed them) became one; NaN if never.

    Follows each galaxy through the mergers it takes part in, so 'MW-M31' is the moment the
    two big haloes (with whatever they swallowed before) come within the merger radius."""
    bodies = list(res["bodies"])
    ia, ib = bodies.index(a), bodies.index(b)
    rm, into = res["rm_step"], res["rm_into"]
    S, n = rm.shape
    t = np.full(S, np.nan)
    for s in range(S):
        # follow the chain of absorptions of a and b
        def chain(i):
            seq = [(i, -1)]
            while rm[s, i] >= 0:
                seq.append((into[s, i], rm[s, i]))
                i = into[s, i]
            return seq
        ca, cb = chain(ia), chain(ib)
        best = None
        for na, sa in ca:
            for nbd, sb in cb:
                if na == nbd:
                    step = max(sa, sb)
                    best = step if best is None else min(best, step)
        if best is not None and best >= 0:
            t[s] = (best + 1) * float(res["dt"]) * cfg.CODE_TIME_GYR
    return t


def fraction_ci(k: int, n: int, z: float = 1.0) -> tuple[float, float, float]:
    """Fraction k/n with its Wilson score interval (z = 1: 68%)."""
    if n == 0:
        return float("nan"), float("nan"), float("nan")
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return p, c - h, c + h


def merged_within(res: dict, t_gyr: float, a: str = "MW", b: str = "M31") -> np.ndarray:
    t = merger_times_gyr(res, a, b)
    return np.isfinite(t) & (t <= t_gyr + 1e-12)


def physics_variant(base: orbits.Physics, name: str, label: str, **kw) -> orbits.Physics:
    return replace(base, name=name, label=label, **kw)
