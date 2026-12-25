"""What each EOS posterior implies: radii, maximum mass, tides, central densities, crusts.

Every equally weighted posterior draw is turned back into its family of stars,
from which we read the quantities people quote (R_1.4, M_TOV, Lambda_1.4, the
pressure at twice nuclear density, ...), the bands for the figures (R(M) and
p(rho) percentiles), and the share of the moment of inertia that lives in
the crust, which the glitch analysis needs.
"""

from __future__ import annotations

import json
import multiprocessing as mp

import numpy as np

import config as cfg
import eos as E
import inference
import tov

#: Masses (Msun) at which R, Lambda and the crust's share of I are tabulated.
M_GRID = np.round(np.arange(0.5, 2.6001, 0.02), 4)
#: Rest-mass densities (g/cm^3) at which the pressure is tabulated.
RHO_GRID = np.geomspace(1e14, 3e15, 61)
#: LIGO/Virgo (2018) quoted the pressure at twice this density.
RHO_NUC_LVK = 2.8e14
#: Saturation density n_0 = 0.16 fm^-3 as a rest-mass density.
RHO_SAT = E.RHO_SAT_CGS
#: Draws per scenario turned back into stars.
N_DRAWS = 4000

QUANTITIES = ("m_max", "r_max", "r14", "r20", "lam14", "i1338", "crust14", "rho_c_max",
              "p_2nuc", "p_6nuc", "cs2_max", "r_crust14")


def properties(theta, cs_tol: float = 0.0) -> dict:
    eos = E.make_pp(*theta)
    fam = tov.family(eos, n=inference.N_FAMILY, cs2_max=(1 + cs_tol) ** 2)
    d = tov.dense(fam, n=400)
    def at(m, what):
        return d.at_mass(m, what)
    hc = fam.hc_mmax
    pc, ec, cs2c, rhoc = E.eos_eval(hc, eos.kind, eos.par)
    cs2_max = tov.cs2_peak(eos, hc)
    # p(rho): invert rho(h) on a fine h grid
    hh = np.geomspace(1e-3, max(hc, 1e-3) * 1.5, 1500)
    vals = np.array([E.eos_eval(h, eos.kind, eos.par) for h in hh])
    rho_cgs = vals[:, 3] / E.RHO_CGS_TO_KM
    p_cgs = vals[:, 0] / E.P_CGS_TO_KM
    lp = np.interp(np.log(RHO_GRID), np.log(rho_cgs), np.log(p_cgs), right=np.nan)
    def p_at(rho):
        return float(np.exp(np.interp(np.log(rho), np.log(rho_cgs), np.log(p_cgs))))
    inside = M_GRID <= fam.m_max
    def curve(what):
        out = np.full(M_GRID.size, np.nan)
        out[inside] = np.interp(M_GRID[inside], d.m, getattr(d, what))
        out[M_GRID < d.m[0]] = np.nan
        return out
    return dict(
        m_max=fam.m_max, r_max=fam.r_at_mmax, r14=at(1.4, "r"), r20=at(2.0, "r"),
        lam14=at(1.4, "lam"), i1338=at(1.338, "i45"), crust14=at(1.4, "crust_frac"),
        r_crust14=at(1.4, "r") - at(1.4, "r_crust"),
        rho_c_max=rhoc / E.RHO_CGS_TO_KM, p_2nuc=p_at(2 * RHO_NUC_LVK),
        p_6nuc=p_at(6 * RHO_NUC_LVK), cs2_max=cs2_max,
        r_curve=curve("r"), lam_curve=curve("lam"), crust_curve=curve("crust_frac"),
        logp_curve=lp / np.log(10),
    )


def _props(args):
    theta, cs_tol = args
    try:
        return properties(theta, cs_tol)
    except Exception:  # pragma: no cover
        return None


def compute(scenario: str, n: int = N_DRAWS, nproc: int = 8) -> dict:
    run = inference.load_run(scenario)
    draws = inference.equal_weight(run, n=n)
    cs_tol = inference.SCENARIOS[scenario].get("cs_tol", cfg.CAUSALITY_TOLERANCE)
    with mp.get_context("fork").Pool(nproc) as pool:
        props = pool.map(_props, [(t, cs_tol) for t in draws], chunksize=20)
    good = [p for p in props if p is not None]
    out = {q: np.array([p[q] for p in good]) for q in QUANTITIES}
    for c in ("r_curve", "lam_curve", "crust_curve", "logp_curve"):
        out[c] = np.vstack([p[c] for p in good])
    out["theta"] = draws[[p is not None for p in props]]
    np.savez_compressed(cfg.DERIVED_DIR / f"posterior_{scenario}.npz", **out)
    return out


def load(scenario: str) -> dict:
    d = np.load(cfg.DERIVED_DIR / f"posterior_{scenario}.npz")
    return {k: d[k] for k in d.files}


def interval(x, level=0.9):
    x = np.asarray(x)
    x = x[np.isfinite(x)]
    lo, med, hi = np.percentile(x, [50 - 50 * level, 50, 50 + 50 * level])
    return dict(median=float(med), plus=float(hi - med), minus=float(med - lo), level=level,
                n=int(x.size))


def summary(post: dict) -> dict:
    out = {}
    for q in QUANTITIES:
        out[q] = {"90": interval(post[q], 0.9), "68": interval(post[q], 0.68)}
    out["theta"] = {name: interval(post["theta"][:, i], 0.9)
                    for i, name in enumerate(inference.PARAMS)}
    return out


def bands(post: dict, levels=(5, 16, 50, 84, 95)) -> dict:
    """Percentiles of R(M) and log10 p(rho) across the posterior (NaN-aware:
    at a given mass only EOSs that reach it count)."""
    out = {}
    for c in ("r_curve", "lam_curve", "crust_curve", "logp_curve"):
        arr = post[c]
        frac = np.mean(np.isfinite(arr), axis=0)
        with np.errstate(all="ignore"):
            pct = np.nanpercentile(arr, levels, axis=0)
        pct[:, frac < 0.05] = np.nan
        out[c] = pct
        out[c + "_frac"] = frac
    return out


if __name__ == "__main__":
    import sys
    for sc in sys.argv[1:]:
        post = compute(sc)
        s = summary(post)
        print(sc, json.dumps({k: (round(v["90"]["median"], 3), round(v["90"]["plus"], 3),
                                  round(v["90"]["minus"], 3)) for k, v in s.items()
                              if k != "theta"}, indent=None))
