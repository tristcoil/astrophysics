"""How galaxies grew: the size-mass relation in redshift slices and its evolution.

Every published number is recomputed under several choices (whose sizes, which masses, which
filter, which cut), one change at a time, because the growth exponent depends on them.
"""

from __future__ import annotations

import math
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import catalogs as K  # noqa: E402
import restframe as F  # noqa: E402
import sizemass as Z  # noqa: E402

EDGES = (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 9.0)
MIN_N = {"SF": 20, "Q": 12}
SPARSE = {"SF": 80, "Q": 25}         # fewer galaxies than this: slope and scatter are held fixed
SCATTER = {"SF": 0.19, "Q": 0.13}    # dex, typical of the fuller slices
SF_MIN, Q_MIN = 9.5, 10.3            # log mass; vdW14: 3e9 and 2e10 Msun

# Published relations at the same rest-frame wavelength (R_e at 5e10 Msun, log kpc)
MCGRATH26 = {1.5: (0.64, 0.01, 0.23), 2.5: (0.52, 0.01, 0.24), 4.0: (0.35, 0.02, 0.19), 7.0: (0.17, 0.02, 0.22)}
YANG25_SF = {2.5: (0.47, 0.20, 0.19), 3.5: (0.33, 0.15, 0.21), 4.5: (0.27, 0.18, 0.22), 5.5: (0.16, 0.14, 0.21),
             6.5: (0.16, 0.19, 0.17), 7.5: (-0.19, 0.10, 0.25)}
YANG25_Q = {2.5: (-0.05, 0.52), 3.5: (-0.13, 0.78), 4.5: (-0.31, 0.64)}


def tables(source: str = "ours", *, calibrate: bool = True, rest: float = F.REST_UM):
    """The sample and its rest-frame sizes."""
    s = K.sample(9.0, calibrate=calibrate)
    c = F.cube(s, source)
    return s, F.rest_sizes(s, source, rest, c), c


def relation(s: pd.DataFrame, r: pd.DataFrame, *, n_boot: int = 60, edges=EDGES, keep=None) -> pd.DataFrame:
    """Size-mass fits in redshift slices. Slopes and scatter are free where the data allow it.
    Where they do not, the slope is 0.2 (star-forming) or 0.7 (quiescent) and the scatter is the
    typical one of the fuller slices."""
    lr = r.lre.to_numpy() + np.log10(Z.kpc_per_arcsec(s.z.to_numpy()))
    ok = (r.how.to_numpy() > 0) & np.isfinite(lr)
    if keep is not None:
        ok &= np.asarray(keep)
    z, m, q = s.z.to_numpy(), s.logm.to_numpy(), s.quiescent.to_numpy(bool)
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = (z >= lo) & (z < hi)
        limit = {"SF": max(SF_MIN, F.complete_mass(s, r, lo, hi, False)), "Q": Q_MIN}
        n_sf = int((k & ok & ~q & (m > limit["SF"])).sum())
        n_q = int((k & ok & q & (m > limit["Q"])).sum())
        fix, tie = {}, {}
        if n_sf < SPARSE["SF"]:
            fix["SF"], tie["SF"] = Z.FIDUCIAL_SLOPE["SF"], SCATTER["SF"]
        if n_q < SPARSE["Q"]:
            fix["Q"], tie["Q"] = Z.FIDUCIAL_SLOPE["Q"], SCATTER["Q"]
        a = Z.fit_relation(m[k & ok], lr[k & ok], r.err.to_numpy()[k & ok], q[k & ok], z[k & ok], mmin=limit,
                           fix_slope=fix or None, fix_sigma=tie or None, n_boot=n_boot, seed=C.RANDOM_SEED % 2 ** 31)
        a.update(z_lo=lo, z_hi=hi, z=float(np.median(z[k & ok & ~q & (m > limit["SF"])])) if n_sf else (lo + hi) / 2,
                 z_Q=float(np.median(z[k & ok & q & (m > limit["Q"])])) if n_q else np.nan,
                 mmin_SF=limit["SF"], fixed="+".join(fix),
                 share_with_size=float((k & ok & (m > limit["SF"]) & ~q).sum() / max((k & (m > limit["SF"]) & ~q).sum(), 1)))
        rows.append(a)
    return pd.DataFrame(rows)


def exponent(t: pd.DataFrame, cls: str, zmin: float = 0.0, zmax: float = 99.0, floor: float = 0.02) -> dict:
    """Power law R_e(5e10 Msun) = B (1 + z)^beta through the slices. ``floor`` (dex) stands
    for field-to-field differences and calibration, and is added to every error."""
    n = t[f"n_{cls}"] >= MIN_N[cls]
    zz = t.z if cls == "SF" else t.z_Q
    k = n & (t.z_lo >= zmin) & (t.z_hi <= zmax)
    if k.sum() < 3:
        return dict.fromkeys(("B", "beta", "dlogB", "dbeta", "chi2"), float("nan")) | {"n": int(k.sum())}
    e = np.hypot(t[f"logA_{cls}_err"], floor) if f"logA_{cls}_err" in t else np.full(len(t), 0.03)
    return Z.power_law(zz[k], t[f"logA_{cls}"][k], np.asarray(e)[k])


def hubble_rate(t: pd.DataFrame, cls: str = "SF") -> dict:
    """The same, as a power of the expansion rate H(z)/H0 (van der Wel et al. 2014 found this
    a better description than (1 + z) for star-forming galaxies)."""
    k = t[f"n_{cls}"] >= MIN_N[cls]
    h = Z.COSMO.efunc(t.z[k].to_numpy())
    e = np.hypot(t[f"logA_{cls}_err"][k], 0.02) if f"logA_{cls}_err" in t else np.full(k.sum(), 0.03)
    return Z.power_law(h - 1, t[f"logA_{cls}"][k], e)


# --- One change at a time --------------------------------------------------------------------------------

def red_dots(s: pd.DataFrame, c: dict) -> np.ndarray:
    """Look-alikes of the "little red dots" beyond z = 4: red at 2.8-4.4 micron, blue at 1.5-2
    micron, and in F444W smaller than half the blur. Some are growing black holes, and then
    neither their mass nor their size is that of a galaxy."""
    j = F.BANDS.index("F444W")
    small = np.where(c["good"][:, j], 10 ** c["lre"][:, j] < 0.08, s.flux_radius.to_numpy() < 0.12)
    return ((s.z > 4) & ~s.quiescent.astype(bool) & (s.mag_f277w - s.mag_f444w > 0.7) & (s.mag_f150w - s.mag_f200w < 0.8)).to_numpy() & small


def _variant(job):
    name, kw = job
    calibrate = kw.pop("calibrate", True)
    source = kw.pop("source", "ours")
    rest = kw.pop("rest", F.REST_UM)
    s, r, c = tables(source, calibrate=calibrate, rest=rest)
    keep = None
    if "band" in kw:                                   # everything measured in one filter
        j = F.BANDS.index(kw["band"])
        r = r.assign(lre=c["lre"][:, j], err=c["err"][:, j], how=c["good"][:, j].astype(int))
    if kw.get("two_bands"):
        keep = r.how.to_numpy() == 2
    if kw.get("spec"):
        keep = (s.z_type != "phot").to_numpy()
    if kw.get("circular"):
        r = r.assign(lre=r.lre + 0.5 * np.log10(np.clip(r.q, 0.05, 1)))
    if "uvj" in kw:                                    # move the class border by this much
        d = kw["uvj"]
        s = s.assign(quiescent=(s.uv > 0.8 * s.vj + 0.7 + d) & (s.uv > 1.3 + d) & (s.vj < 1.5))
    if "late" in kw:                                   # star-forming = low Sersic index
        s = s.assign(quiescent=(r.n > 2.5).to_numpy())
    if "masses" in kw:                                 # another code's stellar masses
        m = K.other_masses(s)[kw["masses"]].to_numpy()
        keep = np.isfinite(m)
        s = s.assign(logm=np.where(keep, m, s.logm))
    if "agree" in kw:                                  # the same galaxies, with the usual masses
        keep = np.isfinite(K.other_masses(s)["LePhare"].to_numpy())
    if kw.get("no_dots"):
        keep = ~red_dots(s, c)
    if "bright" in kw:
        keep = np.array([m < F.MAG_LIMIT[b] - kw["bright"] for m, b in zip(r.mag, r.band)])
    t = relation(s, r, n_boot=kw.get("n_boot", 0), keep=keep)
    out = {"variant": name}
    for cls in ("SF", "Q"):
        p = exponent(t, cls)
        out.update({f"beta_{cls}": p["beta"], f"dbeta_{cls}": p["dbeta"], f"B_{cls}": p["B"]})
    low, high = exponent(t, "SF", zmax=3.0), exponent(t, "SF", zmin=2.0)
    out.update(beta_SF_low=low["beta"], dbeta_SF_low=low["dbeta"], beta_SF_high=high["beta"], dbeta_SF_high=high["dbeta"])
    return out


VARIANTS = {
    "baseline": {}, "raw EAZY masses": {"calibrate": False}, "CEERS team's GALFIT sizes": {"source": "galfit"},
    "only sizes interpolated between two filters": {"two_bands": True},
    "only spectroscopic redshifts": {"spec": True}, "round sizes (sqrt(q) R_e)": {"circular": True},
    "class border 0.1 mag bluer": {"uvj": -0.1}, "class border 0.1 mag redder": {"uvj": 0.1},
    "one magnitude brighter limit": {"bright": 1.0},
    "everything in F150W": {"band": "F150W"}, "everything in F200W": {"band": "F200W"},
    "everything in F444W": {"band": "F444W"}, "at 1 micron instead of 0.5": {"rest": 1.0},
    "masses from LePhare": {"masses": "LePhare"}, "masses from Dense Basis": {"masses": "Dense Basis"},
    "masses from CIGALE": {"masses": "CIGALE"}, "the galaxies of those three, usual masses": {"agree": True},
    "without little red dots": {"no_dots": True},
}


def variants(workers: int = 6) -> pd.DataFrame:
    path = C.DERIVED_DIR / "size_variants.csv"
    old = pd.read_csv(path) if path.exists() else pd.DataFrame({"variant": []})
    todo = [(k, dict(v)) for k, v in VARIANTS.items() if k not in set(old.variant)]
    if todo:
        with Pool(min(workers, len(todo))) as pool:
            new = pd.DataFrame(pool.map(_variant, todo, chunksize=1))
        old = pd.concat([old, new], ignore_index=True) if len(old) else new
        old.to_csv(path, index=False)
    return old.set_index("variant").loc[list(VARIANTS)].reset_index()


def dots() -> dict:
    """How many red-dot look-alikes are among the star-forming galaxies above 10^9.5 at z = 4-7."""
    s, _, c = tables()
    k = ((s.logm > SF_MIN) & (s.z >= 4) & (s.z < 7) & ~s.quiescent.astype(bool)).to_numpy()
    return {"galaxies": int(k.sum()), "red_dots": int((k & red_dots(s, c)).sum())}


def unmeasured() -> dict:
    """Do the star-forming galaxies without a trusted size bias the result? The CEERS team has a
    size for many of them. Per redshift slice: the median distance (dex) from our relation of the
    galaxies we kept and of those we lost, both in the team's sizes, and how far the median would
    move if the lost ones were added."""
    s, r, _ = tables()
    g = F.rest_sizes(s, "galfit", F.REST_UM, F.cube(s, "galfit"))
    t = main()
    j = np.clip(np.searchsorted(t.z_lo, s.z, side="right") - 1, 0, len(t) - 1)
    off = g.lre.to_numpy() + np.log10(Z.kpc_per_arcsec(s.z.to_numpy())) - t.logA_SF.to_numpy()[j] \
        - t.alpha_SF.to_numpy()[j] * (s.logm.to_numpy() - np.log10(5e10))
    sf = ~s.quiescent.to_numpy(bool) & (s.logm.to_numpy() > SF_MIN)
    has, team = (r.how > 0).to_numpy(), (g.how > 0).to_numpy() & np.isfinite(off)
    rows = []
    for lo, hi in ((0.5, 1), (1, 1.5), (1.5, 2), (2, 3), (3, 4), (4, 5), (5, 7)):
        k = sf & (s.z.to_numpy() >= lo) & (s.z.to_numpy() < hi)
        kept, lost = off[k & has & team], off[k & ~has & team]
        rows.append({"z_lo": lo, "z_hi": hi, "n_kept": kept.size, "kept": float(np.median(kept)), "n_lost": lost.size,
                     "lost": float(np.median(lost)), "lost_err": float(1.253 * lost.std() / np.sqrt(lost.size)),
                     "shift_if_added": float(np.median(np.r_[kept, lost]) - np.median(kept))})
    return {"galaxies": int(sf.sum()), "without_size": int((sf & ~has).sum()), "of_these_sized_by_the_team": int((sf & ~has & team).sum()), "by_z": rows}


def main(n_boot: int = 200) -> pd.DataFrame:
    path = C.DERIVED_DIR / "size_mass_fits.csv"
    if path.exists():
        return pd.read_csv(path)
    s, r, _ = tables()
    t = relation(s, r, n_boot=n_boot)
    t.to_csv(path, index=False)
    return t


if __name__ == "__main__":
    src = sys.argv[1] if len(sys.argv) > 1 else "ours"
    s, r, c = tables(src)
    t = relation(s, r, n_boot=20)
    print(t[["z", "mmin_SF", "logA_SF", "logA_SF_err", "alpha_SF", "sigma_SF", "n_SF", "logA_Q", "logA_Q_err",
             "alpha_Q", "sigma_Q", "n_Q", "share_with_size", "fixed"]].round(2).to_string())
    for cls in ("SF", "Q"):
        print(cls, {k: round(v, 3) for k, v in exponent(t, cls).items()})
    print("SF against H(z):", {k: round(v, 3) for k, v in hubble_rate(t).items()})
    _ = math
