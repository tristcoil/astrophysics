"""One size per galaxy at one rest-frame wavelength.

Galaxies are smaller in red light than in blue: their centres are older and dustier. If
every galaxy were measured in the same filter, that would turn into fake evolution, because
the filter sees bluer light in more distant galaxies. So each size is taken at 0.5 micron in
the galaxy's own frame, interpolated (log R_e against log wavelength) between the two
filters on either side of 0.5 (1 + z) micron.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import catalogs as K  # noqa: E402
import psf as P  # noqa: E402

REST_UM = 0.5
BANDS = ("F115W", "F150W", "F200W", "F277W", "F356W", "F444W")
LAM = np.array([P.PIVOT_UM[b] for b in BANDS])
# Faintest magnitudes at which sizes are trusted (McGrath et al. 2026; our injections agree)
MAG_LIMIT = {"F115W": 26.5, "F150W": 26.25, "F200W": 26.5, "F277W": 26.75, "F356W": 27.0, "F444W": 26.4}
ERR_SCALE = 3.2                 # formal errors are too small by this factor (injection tests: 3.0-3.6)
ERR_FLOOR = 0.01                # dex
BAD = 1 | 2 | 4                 # flags that disqualify a fit
MAG_TOL = 0.75                  # a fit that is brighter or fainter than the catalogue's total by more
                                # than this (after the median 0.1 mag) has latched on to something else
TOUCH_MAX = 4.0                 # neighbours may outshine the target by this factor: beyond it
                                # our sizes scatter against McGrath et al.'s (0.07 dex, not 0.035)


def ours(band: str) -> pd.DataFrame:
    """Our fits of one band, indexed by catalogue id."""
    d = pd.read_csv(C.DERIVED_DIR / f"fits_{band}.csv", float_precision="round_trip").set_index("id")
    ok = (d.status == "ok") & ((d.flag.fillna(99).astype(int) & BAD) == 0) & (d.touch < TOUCH_MAX)
    out = pd.DataFrame(index=d.index)
    with np.errstate(all="ignore"):
        out["lre"] = np.log10(d.re)
        out["err"] = np.hypot(np.minimum(ERR_SCALE * d.re_err / d.re / np.log(10), 1.0), ERR_FLOOR)
    for c in ("n", "q", "mag", "snr", "rff", "chi2nu", "pa_sky"):
        out[c] = d[c]
    off = d.mag - K.ceers().set_index("id")[f"mag_{band.lower()}"].reindex(d.index)
    same = ~((off + 0.1).abs() > MAG_TOL)
    out["good"] = ok & same & (d.mag < MAG_LIMIT[band])
    return out


def galfit(band: str, s: pd.DataFrame) -> pd.DataFrame:
    """The same columns from the CEERS team's GALFIT catalogue (McGrath et al. 2026)."""
    g = K.literature_sizes(s, band)
    out = pd.DataFrame(index=pd.Index(s.id, name="id"))
    with np.errstate(all="ignore"):
        out["lre"] = np.log10(np.where(g.re > 0, g.re, np.nan))
        out["err"] = np.hypot(np.minimum((g.re_err / g.re).to_numpy() / np.log(10), 1.0), 0.03)
    out["n"], out["q"], out["mag"] = g.n.to_numpy(), g.q.to_numpy(), g.mag.to_numpy()
    out["good"] = ((g.flag < 2) & (g.re > 0) & (g.mag < MAG_LIMIT[band])).to_numpy()
    return out


def cube(s: pd.DataFrame, source: str = "ours"):
    """Arrays (galaxy, band) of size, error, n, q, magnitude and quality."""
    t = [ours(b).reindex(s.id) if source == "ours" else galfit(b, s) for b in BANDS]
    get = lambda c: np.column_stack([x[c].to_numpy(float) for x in t])                  # noqa: E731
    out = {c: get(c) for c in ("lre", "err", "n", "q", "mag")}
    out["good"] = np.column_stack([x.good.fillna(False).to_numpy(bool) for x in t])
    return out


def gradients(s: pd.DataFrame, c: dict) -> pd.DataFrame:
    """d log R_e / d log lambda of every galaxy with three or more good bands between 0.35
    and 1.3 micron in its own frame."""
    lam = np.log10(LAM[None, :] / (1 + s.z.to_numpy()[:, None]))
    use = c["good"] & (lam > np.log10(0.35)) & (lam < np.log10(1.3)) & np.isfinite(c["lre"])
    w = np.where(use, 1.0 / np.hypot(c["err"], 0.02) ** 2, 0.0)
    y = np.where(use, c["lre"], 0.0)
    sw = np.maximum(w.sum(1), 1e-9)
    mx, my = (w * lam).sum(1) / sw, (w * y).sum(1) / sw
    sxx = (w * (lam - mx[:, None]) ** 2).sum(1)
    with np.errstate(all="ignore"):
        slope = (w * (lam - mx[:, None]) * (y - my[:, None])).sum(1) / sxx
        err = 1 / np.sqrt(sxx)
    n = use.sum(1)
    return pd.DataFrame({"id": s.id.to_numpy(), "slope": np.where(n >= 3, slope, np.nan),
                         "slope_err": np.where(n >= 3, err, np.nan), "n_bands": n})


def mean_gradient(s: pd.DataFrame, c: dict):
    """Median slope as a function of mass for the two classes (z < 2.5); returns a function
    (logm, quiescent) -> slope and the table behind it."""
    g = gradients(s, c)
    rows = []
    for q in (False, True):
        for lo, hi in ((9.0, 9.5), (9.5, 10.0), (10.0, 10.5), (10.5, 11.5)):
            k = ((s.quiescent == q) & (s.logm >= lo) & (s.logm < hi) & (s.z < 2.5)).to_numpy() & g.slope.notna().to_numpy()
            v = g.slope.to_numpy()[k]
            if v.size >= 8:
                rows.append({"quiescent": q, "logm": s.logm.to_numpy()[k].mean(), "slope": np.median(v),
                             "err": 1.253 * np.std(np.clip(v, *np.percentile(v, [2, 98]))) / np.sqrt(v.size),
                             "n": v.size})
    t = pd.DataFrame(rows, columns=["quiescent", "logm", "slope", "err", "n"])

    def f(logm, quiescent):
        out = np.zeros(np.shape(logm))
        for q in (False, True):
            k = t[t.quiescent == q]
            m = np.asarray(quiescent) == q
            if m.any():
                out[m] = np.interp(np.asarray(logm)[m], k.logm, k.slope) if len(k) else -0.25
        return out
    return f, t


def rest_sizes(s: pd.DataFrame, source: str = "ours", rest: float = REST_UM, c: dict | None = None) -> pd.DataFrame:
    """Size (log10 arcsec) at ``rest`` micron for every row of ``s``, with n, q and the
    magnitude from the nearest band.

    how = 2: interpolated between two good bands; 1: one good band, moved with the average
    gradient; 0: no usable size."""
    c = c or cube(s, source)
    grad, _ = mean_gradient(s, c)
    slope = grad(s.logm.to_numpy(), s.quiescent.to_numpy())
    x = np.log10(LAM)
    t = np.log10(rest * (1 + s.z.to_numpy()))
    n = len(s)
    lre, err, how = np.full(n, np.nan), np.full(n, np.nan), np.zeros(n, int)
    near = np.abs(x[None, :] - t[:, None]).argmin(1)
    i = np.clip(np.searchsorted(x, t) - 1, 0, len(x) - 2)
    r = np.arange(n)
    ga, gb = c["good"][r, i], c["good"][r, i + 1]
    inside = (t >= x[0]) & (t <= x[-1])
    w = (t - x[i]) / (x[i + 1] - x[i])
    two = ga & gb & inside
    lre[two] = ((1 - w) * c["lre"][r, i] + w * c["lre"][r, i + 1])[two]
    err[two] = np.hypot((1 - w) * c["err"][r, i], w * c["err"][r, i + 1])[two]
    how[two] = 2
    for k, use in ((i, ga & ~two & (~gb | (w < 0.5))), (i + 1, gb & ~two & (how == 0) & (~ga | (w >= 0.5)))):
        use = use & (np.abs(t - x[k]) < np.log10(1.9))
        lre[use] = (c["lre"][r, k] + slope * (t - x[k]))[use]
        err[use] = np.hypot(c["err"][r, k], 0.35 * np.abs(t - x[k]))[use]
        how[use] = 1
    out = pd.DataFrame({"id": s.id.to_numpy(), "lre": lre, "err": err, "how": how,
                        "band": np.array(BANDS)[near]})
    for k in ("n", "q", "mag"):
        out[k] = c[k][r, near]
    out["good_band"] = c["good"][r, near]
    return out


def complete_mass(s: pd.DataFrame, r: pd.DataFrame, lo: float, hi: float, quiescent: bool, frac: float = 0.9):
    """Mass above which ``frac`` of the galaxies between redshifts lo and hi are brighter
    than the size limit of their rest-frame band (from the galaxies' own magnitudes)."""
    k = ((s.z >= lo) & (s.z < hi) & (s.quiescent == quiescent)).to_numpy()
    lim = np.array([MAG_LIMIT[b] for b in r.band])[k]
    mags = np.column_stack([s[f"mag_{b.lower()}"].to_numpy(float) for b in BANDS])
    idx = np.array([BANDS.index(b) for b in r.band])
    m = mags[np.arange(len(s)), idx][k]
    lm = s.logm.to_numpy()[k]
    v = np.isfinite(m)
    # mass each galaxy would have if it were scaled to exactly the magnitude limit
    lim_mass = lm[v] + 0.4 * (m[v] - lim[v])
    near = m[v] > lim[v] - 2.0                     # the fainter part of the sample
    use = lim_mass[near] if near.sum() >= 15 else lim_mass
    return float(np.percentile(use, 100 * frac)) if use.size else np.nan
