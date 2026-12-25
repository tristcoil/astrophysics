"""When did galaxies become smooth? Model-free shapes against redshift, with a control.

Distance itself makes galaxies look smoother: fewer pixels, more blur, more noise. So the
numbers of real galaxies are compared with those of z = 1-1.5 galaxies that were moved to
the same redshift by faraway.py, once at their own size and once as small as galaxies of
their mass were then. A difference between the real and the moved ones is a real change.

    python smoothness.py             # needs shapes_real.csv and shapes_moved.csv (shapes.py)
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import catalogs as K  # noqa: E402
import shapes as P  # noqa: E402

Z_BINS = ((0.5, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 2.5), (2.5, 3.0), (3.0, 4.0), (4.0, 5.0), (5.0, 7.0))
SN_MIN = 2.5                    # signal-to-noise per pixel below which statmorph is unreliable (Lotz et al. 2006)
A_DISTURBED = 0.35              # Conselice (2003): asymmetries above this mean a merger
STATS = {"asymmetry": "asymmetry", "rough": "light the smooth model misses", "gini": "Gini", "m20": "M20",
         "concentration": "concentration", "sersic": "Sersic index", "merger": "share above the Gini-M20 merger line",
         "disturbed": "share with A > 0.35"}


def _add(d: pd.DataFrame) -> pd.DataFrame:
    s = K.sample(P.LOGM_MIN).set_index("id")[["logm", "quiescent"]]
    d = d.join(s, on="id")
    good = (d.status == "ok") & ((d.fit_flag.fillna(99).astype(int) & 7) == 0) & (d.flag <= 1) & (d.sn_per_pixel > SN_MIN)
    # share of the light in the difference image; the line is Lotz et al.'s (2008)
    return d.assign(good=good, rough=d.rff, sersic=d.n, merger=(d.gini > -0.14 * d.m20 + 0.33).astype(float),
                    disturbed=(d.asymmetry > A_DISTURBED).astype(float))


def real() -> pd.DataFrame:
    return _add(P.real())


def moved() -> pd.DataFrame:
    """Moved copies of galaxies that were measurable at home; ``size`` = home, same or shrunk."""
    d = _add(P.moved())
    d["size"] = np.where(d.z2 == d.z1, "home", np.where(d.shrink < 1, "shrunk", "same"))
    home = d[(d["size"] == "home") & d.good].id
    return d[d.id.isin(home)]


def _summary(x: pd.DataFrame, rng, n_boot: int = 500) -> dict:
    """Median (or share) and its bootstrap error for every statistic."""
    out = {"n": len(x)}
    pick = rng.integers(0, len(x), (n_boot, len(x)))
    for k in STATS:
        v = x[k].to_numpy(float)
        f = np.mean if k in ("merger", "disturbed") else np.median
        out[k], out[k + "_err"] = float(f(v)), float(f(v[pick], axis=1).std())
    return out


def tables() -> tuple[pd.DataFrame, pd.DataFrame]:
    """(real galaxies per redshift bin and class, control per target redshift, class and size)."""
    rng = np.random.default_rng([C.RANDOM_SEED, 61])
    d, m = real(), moved()
    a, b = [], []
    for q, cls in ((False, "SF"), (True, "Q")):
        for lo, hi in Z_BINS:
            x = d[d.good & (d.quiescent == q) & (d.z >= lo) & (d.z < hi)]
            if len(x) >= 15:
                a.append({"cls": cls, "z_lo": lo, "z_hi": hi, "z": float(x.z.median()), **_summary(x, rng)})
        for (size, z2), x in m[m.good & (m.quiescent == q)].assign(z2=lambda t: t.z2.where(t["size"] != "home", 1.25)).groupby(["size", "z2"]):
            b.append({"cls": cls, "size": size, "z": float(x.z1.median()) if size == "home" else z2, **_summary(x, rng)})
    return pd.DataFrame(a), pd.DataFrame(b)


def expected(control: pd.DataFrame, cls: str, size: str, stat: str, z):
    """The control's value and error at any redshift from z = 1.25 up."""
    c = control[(control.cls == cls) & control["size"].isin(("home", size))].sort_values("z")
    x = np.log(1 + np.asarray(z, float))
    return np.interp(x, np.log(1 + c.z), c[stat]), np.interp(x, np.log(1 + c.z), c[stat + "_err"])


def comparison() -> pd.DataFrame:
    """Star-forming galaxies: real against moved, bin by bin, beyond the control's own redshift."""
    a, b = tables()
    a = a[(a.cls == "SF") & (a.z_lo >= 1.5)]
    rows = []
    for r in a.itertuples():
        for k in STATS:
            e = {"z": r.z, "n": r.n, "stat": k, "real": getattr(r, k), "err": getattr(r, k + "_err")}
            for size in ("same", "shrunk"):
                v, dv = expected(b, "SF", size, k, r.z)
                e[size] = float(v)
                e["sigma_" + size] = float((e["real"] - v) / np.hypot(e["err"], dv))
            rows.append(e)
    return pd.DataFrame(rows)


def together(z_lo: float = 2.0, z_hi: float = 7.0, n_boot: int = 1000) -> pd.DataFrame:
    """All star-forming galaxies of a redshift range at once: their median (or share) against the
    control read off at the very same redshifts. Whole galaxies are drawn again for the errors,
    because every control galaxy enters at four redshifts."""
    rng = np.random.default_rng([C.RANDOM_SEED, 62])
    d, m = real(), moved()
    d = d[d.good & ~d.quiescent.astype(bool) & d.z.between(z_lo, z_hi)]
    m = m[~m.quiescent.astype(bool)]
    ids = m[m["size"] == "home"].id.to_numpy()
    targets = np.array([1.25, *P.Z_TARGETS])
    rows = []
    for size in ("same", "shrunk"):
        t = m[m["size"].isin(("home", size))].assign(z2=lambda v: v.z2.where(v["size"] != "home", 1.25))
        for k in STATS:
            f = np.nanmean if k in ("merger", "disturbed") else np.nanmedian
            grid = t[t.good].pivot(index="id", columns="z2", values=k).reindex(index=ids, columns=targets).to_numpy()
            x = np.log(1 + d.z.to_numpy())
            now, ctl = f(d[k]), np.interp(x, np.log(1 + targets), f(grid, axis=0)).mean()
            i, j = rng.integers(0, len(d), (n_boot, len(d))), rng.integers(0, len(ids), (n_boot, len(ids)))
            v = d[k].to_numpy(float)
            q = np.array([f(v[a]) / np.interp(x[a], np.log(1 + targets), f(grid[b], axis=0)).mean() for a, b in zip(i, j)])
            rows.append({"stat": k, "size": size, "n": len(d), "real": float(now), "control": float(ctl), "ratio": float(now / ctl),
                         "err": float(q.std()), "sigma": float((now / ctl - 1) / q.std())})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    t, c = tables()
    pd.set_option("display.width", 250)
    print(t.round(3).to_string())
    print(c.round(3).to_string())
    print(comparison().round(3).to_string())
    for lims in ((2.0, 7.0), (2.0, 3.0), (3.0, 7.0)):
        print("z = %g-%g together" % lims)
        print(together(*lims).round(3).to_string())
