"""The 4000 A break as a clock: what a population of stars born together looks like.

An isochrone lists every kind of star that is alive at a given age. We dress each of its
points in the spectrum of real MaStar stars of the same temperature, gravity and metal
content, weight by how many such stars are born (Kroupa 2001) and how bright they are, and
add up. The result is the spectrum of a "simple stellar population" of known age -- from
which we read D4000 exactly as from a galaxy.

A MODEL built from real spectra: the isochrones (MIST v1.2, Choi et al. 2016) are theory.
"""

from __future__ import annotations

import gzip
import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402
import library as L  # noqa: E402
import spectra as S  # noqa: E402
import stars as St  # noqa: E402

LAM = St.LAM


def isochrones(feh: float) -> np.ndarray:
    """All MIST isochrone points of one composition, as a record array."""
    from fetch_data import isochrone_path
    names, rows = None, []
    with gzip.open(isochrone_path(feh), "rt") as f:
        for ln in f:
            if ln.startswith("#"):
                if "EEP" in ln:
                    names = ln[1:].split()
                continue
            v = ln.split()
            if len(v) == len(names or v) and v:
                rows.append(v)
    a = np.array(rows, float)
    return {n: a[:, k] for k, n in enumerate(names)}


def kroupa(m):
    """Kroupa (2001) initial mass function, dN/dm (unnormalised)."""
    m = np.asarray(m, float)
    return np.where(m < 0.5, m**-1.3, 0.5 * m**-2.3)


@lru_cache(maxsize=1)
def g_filter():
    w, t = np.loadtxt(C.RAW_DIR / "reference" / "sdss_g_filter.dat", unpack=True)
    return np.interp(LAM, w, t, left=0.0, right=0.0)          # photon-counting response


@lru_cache(maxsize=1)
def dressing_room():
    """Dust-corrected MaStar spectra scaled to M_g(AB) = 0, with their parameters."""
    t = St.line_table()
    _, flux, _ = L.load()
    teff = St.corrected_temperature(t)
    ok = St.clean(t, dwarfs=False, min_s2n=40.0) & np.isfinite(teff) & np.isfinite(t.feh).to_numpy()
    ok &= (np.nan_to_num(t.av.to_numpy(), nan=0.0) < 1.5) | (teff > 12_000)
    ok &= ~((t.logg > 4.7) & (t.teff > 9000)).to_numpy()
    ok |= t.index.isin(St.o_stars(t).index)
    k = np.where(ok)[0]
    spec = St.dereddened(np.asarray(flux[k]), t.av.to_numpy()[k])
    bad = ~np.isfinite(spec)
    if bad.any():                                               # mend single missing pixels
        x = np.arange(len(LAM))
        for i in np.flatnonzero(bad.any(axis=1)):
            b = bad[i]
            spec[i, b] = np.interp(x[b], x[~b], spec[i, ~b])
    r = g_filter()
    # AB magnitude: <f_nu> = int f_lam R lam dlam / (c int R dlam / lam); dlam ~ lam on this grid
    fnu = (spec * r * LAM**2).sum(axis=1) / (2.99792458e18 * r.sum())
    spec = spec / fnu[:, None] * 10 ** (-0.4 * 48.60)
    p = np.stack([np.log10(teff[k]), t.logg.to_numpy()[k], t.feh.to_numpy()[k]], axis=1)
    return p, spec.astype(np.float32)


#: Distances in parameter space are counted in these units: 2.5% in T, 0.35 dex, 0.25 dex.
SCALE = np.array([0.011, 0.35, 0.25])


def dress(log_t, logg, feh, n_near: int = 12):
    """Mean spectrum of the nearest MaStar stars, for each isochrone point (M_g = 0 units)."""
    p, spec = dressing_room()
    out = np.zeros((len(log_t), len(LAM)), np.float32)
    far = np.zeros(len(log_t))
    for i, (a, g) in enumerate(zip(log_t, logg)):
        sc = SCALE.copy()
        if a > 3.9:                                            # hot stars: metals leave few lines
            sc[2] = 1.0
            sc[0] = 0.03
        d = np.sqrt((((p - np.array([a, g, feh])) / sc) ** 2).sum(axis=1))
        k = np.argpartition(d, n_near)[:n_near]
        w = np.exp(-0.5 * (d[k] / max(d[k].min(), 0.6)) ** 2)
        out[i] = (w[:, None] * spec[k]).sum(axis=0) / w.sum()
        far[i] = d[k].min()
    return out, far


def population(feh: float, log_age: float, iso: dict | None = None):
    """Spectrum (arbitrary units) of stars born together with one composition, and D4000."""
    iso = iso or isochrones(feh)
    ages = np.unique(iso["log10_isochrone_age_yr"])
    age = ages[np.argmin(np.abs(ages - log_age))]
    m = iso["log10_isochrone_age_yr"] == age
    m &= iso["phase"] < 6                                       # leave out the hot cinders
    order = np.argsort(iso["initial_mass"][m], kind="stable")
    q = {k: v[m][order] for k, v in iso.items()}
    mass = q["initial_mass"]
    edges = np.concatenate([[max(mass[0], 0.1)], 0.5 * (mass[1:] + mass[:-1]), [mass[-1]]])
    x, wts = np.polynomial.legendre.leggauss(4)
    dn = np.array([np.sum(wts * kroupa(0.5 * (b - a) * x + 0.5 * (a + b))) * 0.5 * (b - a) if b > a else 0.0
                   for a, b in zip(edges[:-1], edges[1:])])
    lum = dn * 10 ** (-0.4 * q["SDSS_g"])
    keep = lum > 1e-6 * lum.sum()
    spec, far = dress(q["log_Teff"][keep], q["log_g"][keep], feh)
    total = (lum[keep][:, None] * spec).sum(axis=0)
    return {"log_age": float(age), "flux": total, "D4000n": float(S.d4000n(L.LOGLAM, total)),
            "Hdelta_A": float(S.equivalent_width(L.LOGLAM, total, "Hdelta")),
            "mismatch": float(np.average(far, weights=lum[keep]))}


def ageing(feh: float, log_ages=None) -> list:
    iso = isochrones(feh)
    log_ages = np.arange(7.0, 10.16, 0.15) if log_ages is None else log_ages
    return [population(feh, a, iso) for a in log_ages]


if __name__ == "__main__":
    for z in (-0.5, 0.0, 0.25):
        for p in ageing(z, np.arange(7.0, 10.2, 0.3)):
            print(f"[Fe/H] {z:+.2f}  log age {p['log_age']:5.2f}  D4000n {p['D4000n']:.3f}  "
                  f"Hdelta {p['Hdelta_A']:5.2f}  mismatch {p['mismatch']:.2f}")
