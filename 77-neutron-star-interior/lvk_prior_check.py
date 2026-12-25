"""Why is our GW170817-only radius smaller than LIGO/Virgo's?

LIGO/Virgo (2018) found R = 11.9 +/- 1.4 km with Lindblom's spectral EOS; our
piecewise-polytrope fit to the same event (scenario gw_lvk) gives
R1.4 = 11.14 +1.80/-0.82 km. Either our likelihood differs from theirs or
the two priors do. To tell, we draw equations of state from *their* prior and
weight each by *our* likelihood (importance sampling):

* gamma_0..3 uniform in [0.2, 2], [-1.6, 1.7], [-0.6, 0.6], [-0.02, 0.02];
* adiabatic index Gamma(p) within [0.6, 4.5];
* sound speed below 1.1 c; M_TOV >= 1.97 Msun (their 'maxmass' run).

If the weighted radius comes back near 11.9 km, our likelihood agrees with
theirs and the shift is the prior.
"""

from __future__ import annotations

import json
import multiprocessing as mp
import time

import numpy as np
import pandas as pd

import config as cfg
import eos as E
import inference

LO = np.array([0.2, -1.6, -0.6, -0.02])
HI = np.array([2.0, 1.7, 0.6, 0.02])
GAMMA_RANGE = (0.6, 4.5)
N_VALID = 8000  # draws that pass the Gamma check, then solved
OUT_CSV = cfg.DERIVED_DIR / "lvk_prior_reweight.csv"
OUT_JSON = cfg.DERIVED_DIR / "lvk_prior_reweight.json"

_LIKE = None


def _init():
    global _LIKE
    from threadpoolctl import threadpool_limits
    threadpool_limits(1)
    _LIKE = inference.Likelihood("gw_lvk")


def _one(g):
    eos = E.make_spectral(g)
    star = inference.solve_eos(eos, cs_tol=0.1)
    if not star.ok or star.m_max < 1.97:
        return None
    r14 = float(np.interp(1.4, star.m, star.r))
    r15 = float(np.interp(1.5, star.m, star.r)) if star.m_max > 1.5 else np.nan
    lam14 = float(np.exp(np.interp(1.4, star.m, np.log(star.lam))))
    return dict(g0=g[0], g1=g[1], g2=g[2], g3=g[3], m_max=star.m_max, r14=r14, r15=r15,
                lam14=lam14, logl=_LIKE.of_star(star))


def gamma_ok(g: np.ndarray, n_x: int = 200) -> np.ndarray:
    """Gamma(x) within [0.6, 4.5] for 0 <= x <= x_max (LALSuite's x_max = 12.3081).
    98.9% of LIGO/Virgo's own posterior samples pass this, so it is (close to) the
    check they applied. Only ~1 in 2,300 uniform draws in their box passes."""
    lo = np.full(len(g), np.inf)
    hi = np.full(len(g), -np.inf)
    for x in np.linspace(0.0, E.SPEC_XMAX, n_x):
        lg = g[:, 0] + x * (g[:, 1] + x * (g[:, 2] + x * g[:, 3]))  # ln Gamma
        np.minimum(lo, lg, out=lo)
        np.maximum(hi, lg, out=hi)
    return (lo >= np.log(GAMMA_RANGE[0])) & (hi <= np.log(GAMMA_RANGE[1]))


def draw(n_valid: int = N_VALID, chunk: int = 1_000_000, seed: int = cfg.SEED,
         nproc: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    kept, tried = [], 0
    while sum(len(k) for k in kept) < n_valid:
        g = LO + (HI - LO) * rng.random((chunk, 4))
        kept.append(g[gamma_ok(g)])
        tried += chunk
    g = np.vstack(kept)[:n_valid]
    with mp.get_context("fork").Pool(nproc, initializer=_init) as pool:
        rows = pool.map(_one, g, chunksize=40)
    df = pd.DataFrame([r for r in rows if r is not None])
    df.attrs.update(n_try=tried, n_gamma_ok=int(len(g)))
    return df


def weighted_quantiles(x, w, qs=(0.05, 0.5, 0.95)):
    order = np.argsort(x)
    cw = np.cumsum(w[order])
    cw /= cw[-1]
    return [float(np.interp(q, cw, x[order])) for q in qs]


def summarise(df: pd.DataFrame) -> dict:
    w = np.exp(df["logl"] - df["logl"].max()).to_numpy()
    w[~np.isfinite(w)] = 0.0
    out = dict(n_prior=int(len(df)), n_eff=float(w.sum() ** 2 / np.sum(w**2)))
    for q in ("r14", "r15", "lam14", "m_max"):
        x = df[q].to_numpy()
        ok = np.isfinite(x)
        pr = np.percentile(x[ok], [5, 50, 95])
        po = weighted_quantiles(x[ok], w[ok])
        out[q] = dict(prior=[float(v) for v in pr], posterior=po)
    return out


def run(force: bool = False) -> dict:
    if OUT_CSV.exists() and not force:
        df = pd.read_csv(OUT_CSV, float_precision="round_trip")
        meta = json.loads(OUT_JSON.read_text())
    else:
        t = time.time()
        df = draw()
        df.to_csv(OUT_CSV, index=False, float_format="%.8g")
        meta = dict(n_try=df.attrs["n_try"], n_gamma_ok=df.attrs["n_gamma_ok"],
                    runtime_s=time.time() - t)
    meta["summary"] = summarise(df)
    OUT_JSON.write_text(json.dumps(meta, indent=1))
    return meta


if __name__ == "__main__":
    import sys
    m = run(force="--force" in sys.argv)
    s = m["summary"]
    print(f"{m['n_try']} draws, {m['n_gamma_ok']} with Gamma in range, {s['n_prior']} valid "
          f"(causal within 10%, M_TOV >= 1.97); n_eff after weighting {s['n_eff']:.0f}")
    for q in ("r14", "r15", "lam14", "m_max"):
        pr, po = s[q]["prior"], s[q]["posterior"]
        print(f"  {q:6s} prior {pr[1]:.2f} ({pr[0]:.2f}-{pr[2]:.2f})   weighted by our GW "
              f"likelihood {po[1]:.2f} ({po[0]:.2f}-{po[2]:.2f})")
