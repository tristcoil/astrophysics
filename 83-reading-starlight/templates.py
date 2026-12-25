"""The template spectra of the redshift engine and of the galaxy fits, from real data only.

* star stacks: medians of MaStar spectra in cells of temperature, gravity and metallicity;
* the old and young stars a galaxy may be made of (8 of those stacks, velocity-broadened);
* the composite quasar of Vanden Berk et al. (2001).

All on one rest-frame grid in log10(vacuum wavelength), step 1e-4.
"""

from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402
import library as L  # noqa: E402
import redshift as Z  # noqa: E402
import spectra as S  # noqa: E402
import stars as St  # noqa: E402

CACHE = C.CACHE_DIR / "templates.npz"

#: Single-star templates: (label, T low, T high, log g low, high, [Fe/H] low, high).
DWARF_T = (2900, 3150, 3300, 3450, 3600, 3750, 3900, 4100, 4400, 4700, 5000, 5300, 5600, 5900, 6200, 6600,
           7100, 7700, 8400, 9200, 10200, 11500, 13500, 17000, 23000, 32000)
GIANT_T = (3300, 3600, 3900, 4200, 4500, 4800, 5100, 5500)
POOR_T = (4600, 5000, 5400, 5800, 6200, 6700, 7300, 8200)

#: What galaxies are made of: label -> (T low, high, log g low, high, [Fe/H] low, high).
GALAXY_STARS = {
    "B": (13_000, 24_000, 3.3, 4.6, -3, 1), "A0": (9_000, 10_800, 3.3, 4.6, -3, 1),
    "A7": (7_400, 8_200, 3.8, 4.6, -0.5, 1), "F6": (6_200, 6_600, 3.8, 4.6, -0.4, 1),
    "G2": (5_600, 5_900, 3.9, 4.7, -0.3, 1), "K giant": (4_500, 4_800, 2.0, 3.0, -0.3, 1),
    "K giant, metal-poor": (4_600, 5_000, 1.5, 2.8, -1.8, -0.9), "M giant": (3_600, 3_900, 0.3, 1.8, -0.6, 1),
}


def _stack(flux, t, k, max_stars: int = 60):
    """Median of dust-corrected spectra scaled to F(5500 A) = 1; the least dusty stars first."""
    av = np.nan_to_num(t.av.to_numpy()[k], nan=0.0)
    k = np.sort(k[np.argsort(av, kind="stable")][:max_stars])
    return St.nanmedian(St.normalise(St.dereddened(np.asarray(flux[k]), t.av.to_numpy()[k]))), len(k)


def build(force: bool = False) -> None:
    if CACHE.exists() and not force:
        return
    t = St.line_table()
    _, flux, _ = L.load()
    teff = St.corrected_temperature(t)
    ok = St.clean(t, dwarfs=False, min_s2n=40.0)
    ok |= t.index.isin(St.o_stars(t).index)
    logg, feh = t.logg.to_numpy(), np.nan_to_num(t.feh.to_numpy(), nan=0.0)
    singles, names, meta = [], [], []

    def add(name, m):
        k = np.where(m & ok)[0]
        if len(k) < 3:
            return
        y, n = _stack(flux, t, k)
        singles.append(y), names.append(name)
        meta.append((float(np.median(teff[k])), float(np.median(logg[k])), float(np.median(feh[k])), n))

    for lo, hi in zip(DWARF_T[:-1], DWARF_T[1:]):
        m = (teff >= lo) & (teff < hi) & (logg > (3.3 if lo > 9000 else 3.8)) & (logg < 4.95)
        if 3900 < lo < 7000:
            m &= feh > -0.6
        add(f"dwarf {0.5 * (lo + hi):.0f} K", m)
    for lo, hi in zip(GIANT_T[:-1], GIANT_T[1:]):
        for tag, z0, z1 in (("", -0.6, 1.0), ("metal-poor ", -2.0, -0.9)):
            add(f"{tag}giant {0.5 * (lo + hi):.0f} K",
                (teff >= lo) & (teff < hi) & (logg < 3.3) & (feh > z0) & (feh < z1))
    for lo, hi in zip(POOR_T[:-1], POOR_T[1:]):
        add(f"metal-poor dwarf {0.5 * (lo + hi):.0f} K",
            (teff >= lo) & (teff < hi) & (logg > 3.5) & (feh > -2.6) & (feh < -1.0))
    sub = ((t.logg > 4.9) & (t.teff > 14_000)).to_numpy()          # hot subdwarfs and the like
    keep = ok.copy()
    ok = sub & ((t.qual & St.BAD_QUAL) == 0).to_numpy() & (t.s2n > 40).to_numpy()
    add("hot subdwarf", np.ones(len(t), bool))
    ok = keep
    gal, gnames = [], []
    for name, (t0, t1, g0, g1, z0, z1) in GALAXY_STARS.items():
        k = np.where(ok & (teff > t0) & (teff < t1) & (logg > g0) & (logg < g1) & (feh > z0) & (feh < z1))[0]
        y, n = _stack(flux, t, k)
        gal.append(y), gnames.append(f"{name} ({n})")
    # interpolate over the odd missing pixel; keep where at least most templates exist
    x = np.arange(len(L.LOGLAM))

    def mend(a):
        out = []
        for y in a:
            g = np.isfinite(y)
            out.append(np.interp(x, x[g], y[g]))
        return np.array(out)

    np.savez(CACHE, singles=mend(singles), names=np.array(names), meta=np.array(meta), gal=mend(gal),
             gal_names=np.array(gnames))


@lru_cache(maxsize=1)
def _cache():
    build()
    with np.load(CACHE) as z:
        return {k: z[k] for k in z.files}


def composite_quasar():
    """Vanden Berk et al. (2001), Table 1, resampled: (log10 wavelength, flux)."""
    path = C.RAW_DIR / "reference" / "vandenberk2001_table1.dat"
    rows = [ln.split() for ln in path.read_text().splitlines()]
    rows = [r for r in rows if len(r) == 3 and r[0][0].isdigit() and "-" not in r[0]]
    w, f, _ = np.array(rows, float).T
    x = np.arange(np.ceil(np.log10(w[0]) / S.DLOG), np.floor(np.log10(w[-1]) / S.DLOG) + 1) * S.DLOG
    return x, np.interp(10.0**x, w, f)


@lru_cache(maxsize=1)
def galaxy() -> Z.Templates:
    c = _cache()
    stars = S.gaussian_smooth(c["gal"], Z.GAL_SIGMA_PIX)
    lines, names = Z.gas_line_groups(L.LOGLAM)
    T = np.vstack([stars, lines])
    cover = ((10.0**L.LOGLAM > 3626) & (10.0**L.LOGLAM < 10_300)).astype(float)
    return Z.Templates("GALAXY", float(L.LOGLAM[0]), T, cover, list(c["gal_names"]) + names, 0.0017, 0.85)


@lru_cache(maxsize=1)
def quasar() -> Z.Templates:
    x, q = composite_quasar()
    c = _cache()
    k = int(np.where(np.char.startswith(c["gal_names"], "K giant ("))[0][0])
    old = np.interp(x, L.LOGLAM, S.gaussian_smooth(c["gal"][k], Z.GAL_SIGMA_PIX), left=0.0, right=0.0)
    lines, names = Z.gas_line_groups(x)
    narrow = lines[names.index("[O III]")]
    cover = np.ones(len(x))
    return Z.Templates("QSO", float(x[0]), np.vstack([q, narrow, old]), cover,
                       ["composite quasar", "[O III]", "old galaxy"], 0.03, 5.3)


@lru_cache(maxsize=1)
def stars() -> Z.Templates:
    c = _cache()
    # extend past both ends by a flat margin so that +-1,200 km/s shifts stay inside
    pad = 40
    T = np.pad(c["singles"], ((0, 0), (pad, pad)), mode="edge")
    return Z.Templates("STAR", float(L.LOGLAM[0] - pad * S.DLOG), T, np.ones(T.shape[1]),
                       [str(n) for n in c["names"]], -0.004, 0.004)


if __name__ == "__main__":
    build(force="--force" in sys.argv)
    c = _cache()
    for n, m in zip(c["names"], c["meta"]):
        print(f"{n:32s} T {m[0]:6.0f}  log g {m[1]:.2f}  [Fe/H] {m[2]:+.2f}  n {m[3]:.0f}")
    print(list(c["gal_names"]))
