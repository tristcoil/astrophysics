"""From flat pictures to three-dimensional shapes.

A single galaxy image cannot tell a round disc seen at an angle from an egg seen from the
side. A whole population can, because galaxies are seen from random directions. Thin round
discs give as many round as elongated images. Cigars almost never look round.

Every galaxy is an ellipsoid with axes A >= B >= C, described by

    ellipticity   E = 1 - C/A                    (0 = ball, 0.75 = disc or cigar)
    triaxiality   T = (A^2 - B^2)/(A^2 - C^2)    (0 = round disc, 1 = cigar)

and a population by a Gaussian spread in both (van der Wel et al. 2014b; Zhang et al. 2019;
Pandya et al. 2024). The four numbers are fitted to the observed axis ratios.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import ndimage as ndi  # noqa: E402

E_GRID = np.linspace(0.0, 0.98, 50)
T_GRID = np.linspace(0.0, 1.0, 41)
N_Q = 50                                         # bins of 0.02 in projected axis ratio
Q_MID = (np.arange(N_Q) + 0.5) / N_Q
#: Measurement error of q against magnitude (injection tests, all six filters)
Q_ERR_MAG, Q_ERR = (22.0, 23.5, 24.5, 25.5, 26.4), (0.005, 0.012, 0.025, 0.045, 0.080)


def project(b, c, cos_t, phi):
    """Axis ratio of the image of an ellipsoid (A = 1, B = b, C = c) seen from the direction
    (theta, phi) (Binney 1985)."""
    ct2 = cos_t ** 2
    st2 = 1 - ct2
    sp, cp = np.sin(phi), np.cos(phi)
    p = ct2 / c ** 2 * (sp ** 2 + cp ** 2 / b ** 2) + st2 / b ** 2
    r = cos_t * 2 * sp * cp * (1 - 1 / b ** 2) / c ** 2
    s = (sp ** 2 / b ** 2 + cp ** 2) / c ** 2
    root = np.sqrt((p - s) ** 2 + r ** 2)
    return np.sqrt(np.maximum(p + s - root, 0) / (p + s + root))


def axes(e, t):
    """(B/A, C/A) from ellipticity and triaxiality."""
    c = 1 - np.asarray(e, float)
    return np.sqrt(np.maximum(1 - np.asarray(t, float) * (1 - c ** 2), 0)), c


_LIB: dict = {}


def library(q_err: float = 0.03, n_view: int = 40000) -> np.ndarray:
    """p(q | E, T): one histogram for every grid point, blurred by the measurement error."""
    if "sharp" not in _LIB:
        # evenly spread viewing directions (golden spiral on a hemisphere)
        i = np.arange(n_view) + 0.5
        cos_t, phi = i / n_view, np.pi * (1 + 5 ** 0.5) * i
        lib = np.zeros((E_GRID.size, T_GRID.size, N_Q))
        for a, e in enumerate(E_GRID):
            for k, t in enumerate(T_GRID):
                b, c = axes(e, t)
                h = np.bincount(np.minimum((project(b, c, cos_t, phi) * N_Q).astype(int), N_Q - 1), minlength=N_Q)
                lib[a, k] = h / n_view * N_Q
        _LIB["sharp"] = lib
    key = round(q_err, 3)
    if key not in _LIB:
        # q cannot exceed 1: errors that would push it over are reflected
        _LIB[key] = ndi.gaussian_filter1d(_LIB["sharp"], key * N_Q, axis=2, mode="reflect")
    return _LIB[key]


def weights(p) -> np.ndarray:
    """Population weights on the (E, T) grid for mu_E, sigma_E, mu_T, sigma_T."""
    me, se, mt, st = p
    we = np.exp(-0.5 * ((E_GRID - me) / se) ** 2)
    wt = np.exp(-0.5 * ((T_GRID - mt) / st) ** 2)
    wt[[0, -1]] *= 0.5
    w = np.outer(we, wt)
    return w / w.sum()


def model(p, q_err: float = 0.03) -> np.ndarray:
    return np.tensordot(weights(p), library(q_err), axes=2)


def classes(p) -> np.ndarray:
    """Fractions (elongated, disc, ball) with the borders of van der Wel et al. (2014b), read
    from the PostScript of their figure 2: a disc has (1 - B/A)^2 + (C/A)^2 < 0.4^2; the rest
    is elongated if B/A + C/A < 1 and ball-like otherwise."""
    w = weights(p)
    b, c = axes(E_GRID[:, None], T_GRID[None, :])
    disc = (1 - b) ** 2 + c ** 2 < 0.4 ** 2
    long = ~disc & (b + c < 1)
    return np.array([w[long].sum(), w[disc].sum(), w[~disc & ~long].sum()])


LO, HI = np.array([0.0, 0.02, 0.0, 0.02]), np.array([1.0, 1.0, 1.0, 1.0])


def fit(q: np.ndarray, *, q_err: float = 0.03, steps: int = 1500, seed: int = 0) -> dict:
    """Posterior of (mu_E, sigma_E, mu_T, sigma_T) with flat priors on 0-1."""
    import emcee
    k = np.clip((np.asarray(q, float) * N_Q).astype(int), 0, N_Q - 1)
    n = np.bincount(k, minlength=N_Q)

    lib = library(q_err).reshape(-1, N_Q)

    def lnp(p):
        if (p < LO).any() or (p > HI).any():
            return -np.inf
        return float((n * np.log(np.maximum(weights(p).ravel() @ lib, 1e-6))).sum())

    rng = np.random.default_rng(seed)
    s = emcee.EnsembleSampler(24, 4, lnp)
    s.random_state = np.random.RandomState(seed).get_state()
    start = np.clip([0.75, 0.1, 0.5, 0.4] + rng.normal(0, 0.05, (24, 4)), LO + 0.01, HI - 0.01)
    s.run_mcmc(start, steps)
    ch = s.get_chain(discard=steps // 3, thin=5, flat=True)
    f = np.array([classes(p) for p in ch[:: max(len(ch) // 600, 1)]])
    best = ch[np.argmax(s.get_log_prob(discard=steps // 3, thin=5, flat=True))]
    out = {"n": int(len(q))}
    for i, name in enumerate(("mu_E", "sigma_E", "mu_T", "sigma_T")):
        out[name], out[f"{name}_err"] = float(ch[:, i].mean()), float(ch[:, i].std())
    for i, name in enumerate(("f_elongated", "f_disc", "f_ball")):
        out[name], out[f"{name}_err"] = float(f[:, i].mean()), float(f[:, i].std())
    out.update({f"best_{name}": float(v) for name, v in zip(("mu_E", "sigma_E", "mu_T", "sigma_T"), best)})
    return out


Z_BINS = ((0.5, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 2.5), (2.5, 3.0), (3.0, 8.0))
M_BINS = ((9.0, 9.5), (9.5, 10.0), (10.0, 10.5))


def published() -> pd.DataFrame:
    return pd.read_csv(C.LIT_DIR / "shapes3d_pandya24.csv", comment="#")


def members(s: pd.DataFrame, r: pd.DataFrame, zl, zh, ml, mh) -> np.ndarray:
    """Star-forming galaxies of one bin with a trusted axis ratio."""
    return ((s.z >= zl) & (s.z < zh) & (s.logm >= ml) & (s.logm < mh) & ~s.quiescent).to_numpy() \
        & r.good_band.to_numpy(bool) & np.isfinite(r.q.to_numpy())


def run(s: pd.DataFrame, r: pd.DataFrame, *, steps: int = 1500) -> pd.DataFrame:
    """``s`` = sample, ``r`` = rest-frame table of the same rows."""
    rows = []
    for zl, zh in Z_BINS:
        for ml, mh in M_BINS:
            k = members(s, r, zl, zh, ml, mh)
            if k.sum() < 25:
                continue
            err = float(np.interp(np.nanmedian(r.mag[k]), Q_ERR_MAG, Q_ERR))
            rows.append({"z_lo": zl, "z_hi": zh, "logm_lo": ml, "logm_hi": mh, "q_err": err,
                         **fit(r.q.to_numpy()[k], q_err=err, steps=steps, seed=C.RANDOM_SEED % 2 ** 31)})
    return pd.DataFrame(rows)


def round_ones(cut: float = 0.6) -> pd.DataFrame:
    """Are round-looking galaxies missing only because face-on discs are too faint to be seen?
    Then they should be missing among the faint galaxies and present among the bright ones. Share
    of galaxies rounder than ``cut`` in the brightest and the faintest third of every bin; a
    round disc of thickness 0.2 seen from random directions gives column ``disc``."""
    import catalogs as K
    import restframe as F
    s = K.sample(9.0)
    r = F.rest_sizes(s)
    disc = 1 - np.sqrt((cut ** 2 - 0.04) / 0.96)
    rows = []
    for zl, zh in ((0.5, 1), (1, 1.5), (1.5, 2), (2, 3), (3, 8)):
        for ml, mh in M_BINS:
            k = members(s, r, zl, zh, ml, mh)
            q, m = r.q.to_numpy()[k], r.mag.to_numpy()[k]
            lo, hi = np.nanquantile(m, [1 / 3, 2 / 3])
            row = {"z_lo": zl, "z_hi": zh, "logm_lo": ml, "logm_hi": mh, "n": int(k.sum()), "disc": disc}
            for name, j in (("all", m > 0), ("bright", m < lo), ("faint", m >= hi)):
                f = float((q[j] > cut).mean())
                row[name], row[name + "_err"] = f, float(np.sqrt(f * (1 - f) / j.sum()))
            rows.append(row)
    return pd.DataFrame(rows)


CONTROL = {"round discs": (0.78, 0.06, 0.0, 0.05), "cigars": (0.75, 0.05, 0.95, 0.10)}


def control(n: int = 500, repeats: int = 3) -> pd.DataFrame:
    """Would our measurement turn faint round discs into cigars? Artificial galaxies of known
    axis ratio (simulate.py; magnitude 24.5-26.5, R_e 0.08-0.35 arcsec, like the smallest
    galaxies beyond z = 3) are drawn so that they form a population of round discs, or of
    cigars, and their *measured* axis ratios are fitted like the real ones."""
    path = C.DERIVED_DIR / "shapes3d_control.csv"
    if path.exists():
        return pd.read_csv(path)
    d = pd.concat([pd.read_csv(p) for p in sorted(C.DERIVED_DIR.glob("injections_F???W.csv"))], ignore_index=True)
    d = d[(d.status == "ok") & ((d.flag.fillna(99).astype(int) & 7) == 0) & (d.touch < 4)
          & d.in_mag.between(24.5, 26.5) & d.in_re.between(0.08, 0.35)]
    rng = np.random.default_rng([C.RANDOM_SEED, 31])
    rows = []
    for name, pop in CONTROL.items():
        w = np.interp(d.in_q, Q_MID, model(pop, 0.01))          # the artificial galaxies are spread evenly in q
        for k in range(repeats):
            q = d.q.to_numpy()[rng.choice(len(d), n, p=w / w.sum())]
            f = fit(q, q_err=float(np.interp(d.in_mag.median(), Q_ERR_MAG, Q_ERR)), steps=1200, seed=k)
            rows.append({"population": name, "pool": len(d), **{c: f[c] for c in ("f_elongated", "f_disc", "f_ball")}})
    t = pd.DataFrame(rows).groupby("population", as_index=False).mean()
    t.to_csv(path, index=False)
    return t


def main() -> pd.DataFrame:
    path = C.DERIVED_DIR / "shapes3d.csv"
    if path.exists():
        return pd.read_csv(path)
    import growth as G
    s, r, _ = G.tables()
    t = run(s, r)
    t.to_csv(path, index=False)
    return t


if __name__ == "__main__":
    # known answers: random views of thin round discs are evenly spread in q
    i = np.arange(200000) + 0.5
    ct, ph = i / i.size, np.pi * (1 + 5 ** 0.5) * i
    q = project(1.0, 0.2, ct, ph)
    print("disc, C/A = 0.2: q^2 = cos^2 + 0.04 sin^2 to", np.abs(q - np.sqrt(ct ** 2 + 0.04 * (1 - ct ** 2))).max())
    print("share rounder than 0.8: disc %.2f, cigar (B = C = 0.25) %.2f" % ((q > 0.8).mean(),
          (project(0.25, 0.25, ct, ph) > 0.8).mean()))
    rng = np.random.default_rng(1)
    for truth in ((0.75, 0.08, 0.1, 0.1), (0.75, 0.08, 0.9, 0.2)):
        p = model(truth)
        got = fit(rng.choice(Q_MID, 400, p=p / p.sum()), steps=900)
        print("truth", truth, "->", {k: round(v, 2) for k, v in got.items() if isinstance(v, float)})
