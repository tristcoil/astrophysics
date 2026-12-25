"""The size-mass relation of galaxies and its evolution.

The model is van der Wel et al. (2014, section 3.1): at fixed mass the sizes of each class
(star-forming, quiescent) follow a log-normal around

    R_e = A (M / 5e10 Msun)^alpha,

with intrinsic scatter sigma. The likelihood allows for size errors, a mass error of 0.15
dex, 10% of galaxies put in the wrong class, 1% outliers, and weights galaxies by the
inverse of their number density so that the many small galaxies do not dominate.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.cosmology import FlatLambdaCDM  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

COSMO = FlatLambdaCDM(H0=70, Om0=0.3)                 # ours (McGrath+26, Yang+25, Geron+25)
COSMO_VDW = FlatLambdaCDM(H0=71, Om0=0.27)            # van der Wel et al. 2014
LOGM0 = math.log10(5e10)
MASS_ERR = 0.15
MISCLASS, OUTLIERS = 0.10, 0.01
FIDUCIAL_SLOPE = {"Q": 0.7, "SF": 0.2}


def kpc_per_arcsec(z, cosmo=COSMO):
    grid = np.linspace(0.01, 15, 6000)
    val = 1.0 / cosmo.arcsec_per_kpc_proper(grid).value
    return np.interp(np.asarray(z, float), grid, val)


def quiescent_uvj(uv, vj, z=None):
    """Star-forming or quiescent from rest-frame colours (Whitaker et al. 2012 box)."""
    return (uv > 0.8 * vj + 0.7) & (uv > 1.3) & (vj < 1.5)


# --- Mass functions (weights and contamination) -----------------------------------------------------

_SMF = None


def smf(logm, z, sample="all", source="Weaver23"):
    """dN/dV/dlogM (Mpc^-3 dex^-1) from literature/mass_functions.csv, nearest z bin."""
    global _SMF
    if _SMF is None:
        _SMF = pd.read_csv(C.LIT_DIR / "mass_functions.csv", comment="#")
    t = _SMF[(_SMF["source"] == source) & (_SMF["sample"] == sample)]
    logm, z = np.broadcast_arrays(np.asarray(logm, float), np.asarray(z, float))
    out = np.zeros(logm.shape)
    mid = ((t.z_lo + t.z_hi) / 2).to_numpy()
    k = np.abs(z[..., None] - mid).argmin(-1)
    for i, r in enumerate(t.itertuples()):
        s = k == i
        m = 10 ** (logm[s] - r.logM)
        v = np.zeros(m.shape)
        for phi, a in ((r.phi1, r.a1), (r.phi2, r.a2)):
            if np.isfinite(phi) and np.isfinite(a):
                v += phi * m ** (a + 1)
        out[s] = math.log(10) * np.exp(-m) * v
    return out


# --- The fit -------------------------------------------------------------------------------------------

def _prepare(logm, logr, err, quiescent, z, mmin):
    keep = np.where(quiescent, logm > mmin["Q"], logm > mmin["SF"]) & np.isfinite(logr) & np.isfinite(err)
    logm, logr, err, quiescent, z = (np.asarray(a)[keep] for a in (logm, logr, err, quiescent, z))
    phi_q = np.maximum(smf(logm, z, "quiescent"), 1e-9)
    phi_all = np.maximum(smf(logm, z, "all"), 1e-9)
    phi_sf = np.maximum(phi_all - phi_q, 0.03 * phi_all)
    own, other = np.where(quiescent, phi_q, phi_sf), np.where(quiescent, phi_sf, phi_q)
    cont = MISCLASS * other / (MISCLASS * other + (1 - MISCLASS) * own)
    # equal weight per unit log mass, separately for the two classes
    w = np.zeros(logm.size)
    for cls in (False, True):
        s = quiescent == cls
        if s.any():
            inv = 1.0 / own[s]
            inv = np.minimum(inv, 30 * np.median(inv))
            w[s] = inv / inv.mean()
    return logm - LOGM0, logr, err, quiescent, cont, w


def fit_relation(logm, logr, err, quiescent, z, *, mmin=None, fix_slope=None, fix_sigma=None, n_boot=0, seed=0):
    """Maximum-likelihood A, alpha, sigma for both classes. ``err`` is the 1-sigma error of
    log10 R_e. ``fix_slope`` and ``fix_sigma`` hold values by class for samples too small to
    determine them. Returns a dict with values and (bootstrap) errors."""
    mmin = mmin or {"Q": math.log10(2e10), "SF": math.log10(3e9)}
    dat = _prepare(np.asarray(logm, float), np.asarray(logr, float), np.asarray(err, float),
                   np.asarray(quiescent, bool), np.broadcast_to(np.asarray(z, float), np.shape(logm)), mmin)

    def run(d, p0):
        x, r, e, q, c, w = d

        def nll(p):
            aq, sq, gq, al, sl, gl = p
            if fix_slope:
                sq, sl = fix_slope.get("Q", sq), fix_slope.get("SF", sl)
            if fix_sigma:
                gq, gl = fix_sigma.get("Q", gq), fix_sigma.get("SF", gl)
            if gq < 0.02 or gl < 0.02 or gq > 0.6 or gl > 0.6:
                return 1e9
            vq = gq ** 2 + e ** 2 + (FIDUCIAL_SLOPE["Q"] * MASS_ERR) ** 2
            vl = gl ** 2 + e ** 2 + (FIDUCIAL_SLOPE["SF"] * MASS_ERR) ** 2
            pq = np.exp(-0.5 * (r - aq - sq * x) ** 2 / vq) / np.sqrt(2 * np.pi * vq)
            pl = np.exp(-0.5 * (r - al - sl * x) ** 2 / vl) / np.sqrt(2 * np.pi * vl)
            own, oth = np.where(q, pq, pl), np.where(q, pl, pq)
            return -float((w * np.log((1 - c) * own + c * oth + OUTLIERS)).sum())

        best = None
        for start in p0:
            s = minimize(nll, start, method="Nelder-Mead",
                         options={"maxiter": 6000, "maxfev": 6000, "xatol": 1e-4, "fatol": 1e-4})
            if best is None or s.fun < best.fun:
                best = s
        return best.x, best.fun

    q = dat[3]
    med = lambda s, dflt: float(np.median(dat[1][s])) if s.any() else dflt      # noqa: E731
    p0 = [[med(q, 0.2), 0.7, 0.13, med(~q, 0.6), 0.2, 0.17],
          [med(q, 0.2) + 0.1, 0.5, 0.2, med(~q, 0.6) + 0.1, 0.3, 0.2],
          [med(q, 0.2) - 0.1, 0.9, 0.1, med(~q, 0.6), 0.1, 0.25]]
    x, _ = run(dat, p0)
    boot = []
    rng = np.random.default_rng(seed)
    for _ in range(n_boot):
        i = rng.integers(0, dat[0].size, dat[0].size)
        boot.append(run(tuple(a[i] for a in dat), [x])[0])
    names = ("logA_Q", "alpha_Q", "sigma_Q", "logA_SF", "alpha_SF", "sigma_SF")
    if fix_slope:
        x[1], x[4] = fix_slope.get("Q", x[1]), fix_slope.get("SF", x[4])
    if fix_sigma:
        x[2], x[5] = fix_sigma.get("Q", x[2]), fix_sigma.get("SF", x[5])
    out = dict(zip(names, map(float, x)))
    out.update(n_Q=int(q.sum()), n_SF=int((~q).sum()))
    if n_boot:
        lo, hi = np.percentile(np.array(boot), [16, 84], axis=0)
        out.update({f"{k}_err": float((h - l) / 2) for k, l, h in zip(names, lo, hi)})
    return out


def power_law(z, loga, err):
    """log A = log B + beta log(1 + z): weighted least squares -> (B, beta, dlogB, dbeta)."""
    x = np.log10(1 + np.asarray(z, float))
    y, w = np.asarray(loga, float), 1 / np.asarray(err, float) ** 2
    a = np.stack([np.ones_like(x), x])
    cov = np.linalg.inv((a * w) @ a.T)
    b = cov @ ((a * w) @ y)
    return {"B": float(10 ** b[0]), "beta": float(b[1]), "dlogB": float(cov[0, 0] ** 0.5),
            "dbeta": float(cov[1, 1] ** 0.5),
            "chi2": float((w * (y - a.T @ b) ** 2).sum()), "n": int(x.size)}


# --- van der Wel et al. (2014), rebuilt from the released catalogues -----------------------------------------

VDW14 = {  # their Table: z: (logA, alpha, sigma) early | late
    0.25: ((0.60, 0.75, 0.10), (0.86, 0.25, 0.16)), 0.75: ((0.42, 0.71, 0.11), (0.78, 0.22, 0.16)),
    1.25: ((0.22, 0.76, 0.12), (0.70, 0.22, 0.17)), 1.75: ((0.09, 0.76, 0.14), (0.65, 0.23, 0.18)),
    2.25: ((-0.05, 0.76, 0.14), (0.55, 0.22, 0.19)), 2.75: ((-0.06, 0.79, 0.14), (0.51, 0.18, 0.19))}
VDW_FIELDS = {"aegis": "AEGIS", "cosmos": "COSMOS", "goodsn": "GOODS-N", "goodss": "GOODS-S", "uds": "UDS"}


def read_vdw(field: str, band: str) -> pd.DataFrame:
    path = C.RAW_DIR / "vdw" / field / f"{field}_3dhst.v4.1_{band.lower()}.galfit"
    cols = ["id", "ra", "dec", "f", "mag", "dmag", "re", "dre", "n", "dn", "q", "dq", "pa", "dpa", "sn"]
    return pd.read_csv(path, sep=r"\s+", comment="#", names=cols)


def gradient_late(logm, z):
    """d log R_e / d log lambda of star-forming galaxies (their eq. 1), never positive."""
    return np.minimum(-0.35 + 0.12 * z - 0.25 * (logm - 10.0), 0.0)


def vdw_sample() -> pd.DataFrame:
    """3D-HST masses, redshifts and rest-frame colours joined to the GALFIT sizes."""
    cache = C.DERIVED_DIR / "vdw14_sample.csv"
    if cache.exists():
        return pd.read_csv(cache)
    from astropy.table import Table
    t = Table.read(C.RAW_DIR / "3dhst" / "3dhst.v4.1.5.master.fits.gz")
    t = t[["phot_id", "field", "ra", "dec", "use_phot", "z_best", "z_best_s", "jh_mag", "lmass",
           "L153", "L155", "L161"]].to_pandas()
    t["field"] = [(v.decode() if isinstance(v, bytes) else str(v)).strip() for v in t["field"]]
    t["phot_id"] = [int(v) for v in t["phot_id"]]
    parts = []
    for f in VDW_FIELDS:
        a, b = read_vdw(f, "f125w"), read_vdw(f, "f160w")
        s = t[t.field == f].merge(b.add_suffix("_h"), left_on="phot_id", right_on="id_h")
        parts.append(s.merge(a.add_suffix("_j"), left_on="phot_id", right_on="id_j"))
    d = pd.concat(parts, ignore_index=True)
    d["uv"] = -2.5 * np.log10(d.L153 / d.L155)
    d["vj"] = -2.5 * np.log10(d.L155 / d.L161)
    d = d[(d.use_phot == 1) & (d.lmass > 8.5) & (d.z_best > 0) & (d.z_best < 3.2)]
    d.to_csv(cache, index=False)
    return d


def vdw_relation(*, n_boot=0, cosmo=COSMO_VDW, flag_max=1, hmax=24.5, sf_min=9.477, q_min=10.301):
    """Repeat their fit bin by bin from the released data."""
    d = vdw_sample()
    use_j = d.z_best < 1.5
    re = np.where(use_j, d.re_j, d.re_h)
    dre = np.where(use_j, d.dre_j, d.dre_h)
    f = np.where(use_j, d.f_j, d.f_h)
    q = quiescent_uvj(d.uv, d.vj)
    zp = np.where(use_j, 1.5, 2.2)
    # vdW14 scale the masses to the total light of the Sersic model. The released table has
    # no total magnitude to do that with (jh_mag is 0.2-0.35 mag fainter than the GALFIT
    # totals, so "correcting" with it inflates every mass); the masses are used as they are.
    logm = d.lmass
    g = np.where(q, -0.25, gradient_late(logm, d.z_best))
    with np.errstate(divide="ignore", invalid="ignore"):
        logr = np.log10(re * kpc_per_arcsec(d.z_best, cosmo)) + g * np.log10((1 + d.z_best) / (1 + zp))
        err = np.clip(dre / re / math.log(10), 0.01, 0.4)
    ok = (f <= flag_max) & (re > 0) & (d.jh_mag < 25.5)
    rows = []
    for zc in VDW14:
        s = ok & (d.z_best > zc - 0.25) & (d.z_best <= zc + 0.25)
        rows.append({"z": zc, **fit_relation(logm[s], logr[s], err[s], q[s], d.z_best[s], n_boot=n_boot,
                                             mmin={"Q": q_min, "SF": sf_min})})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    r = vdw_relation(n_boot=int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    print(r.round(3).to_string())
    for cls, k in (("Q", 0), ("SF", 1)):
        d = [r[f"logA_{cls}"][i] - VDW14[z][k][0] for i, z in enumerate(VDW14)]
        print(cls, "logA minus vdW14:", np.round(d, 3))
        e = r[f"logA_{cls}_err"] if f"logA_{cls}_err" in r else np.full(len(r), 0.01)
        print("   ours   R_e = B (1+z)^beta:", power_law(r.z, r[f"logA_{cls}"], np.maximum(e, 0.01)))
        print("   vdW14's own six intercepts:", power_law(list(VDW14), [v[k][0] for v in VDW14.values()],
              np.maximum(e, 0.01)))
