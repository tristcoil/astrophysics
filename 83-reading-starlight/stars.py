"""The stellar sequence: what changes in a star's spectrum when only its temperature changes.

Input: MaStar's 10,252 spectra (library.py) and, for sheer numbers, the line strengths that
SEGUE's parameter pipeline measured for 297,000 SDSS stars. Everything is measured here on
the spectra themselves; temperatures come from the MaStar team's catalogue, except for the
O stars, whose temperatures that catalogue cannot give (its model grids stop near 30,000 K)
and which we type ourselves from their helium lines.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import config as C  # noqa: E402
import library as L  # noqa: E402
import spectra as S  # noqa: E402

LAM = 10.0**L.LOGLAM

#: Main-sequence temperature of each spectral type (E. Mamajek's table, version 2022.04.16;
#: Pecaut & Mamajek 2013).
MAIN_SEQUENCE = {"O5": 41400, "O5.5": 40500, "O6": 39500, "O6.5": 38300, "O7": 37100, "O7.5": 36100,
                 "O8": 35100, "O8.5": 34300, "O9": 33300, "O9.5": 31900, "O9.7": 31650, "B0": 31400,
                 "B2": 20600, "B5": 15700, "B8": 12300, "A0": 9700, "A1": 9300, "A2": 8800,
                 "A5": 8100, "F0": 7220, "F5": 6550, "G0": 5930, "G2": 5770, "G5": 5660, "K0": 5270,
                 "K5": 4440, "M0": 3850, "M2": 3560, "M3": 3430, "M4": 3210, "M5": 3060, "M6": 2810}

#: The stacks of the poster: label, lowest and highest temperature that count as this class.
CLASSES = (("O7-O9", 32500, 42000), ("B2", 18500, 23500), ("B5", 14300, 17200), ("B8", 11500, 13200),
           ("A0", 9450, 10000), ("A5", 7950, 8250), ("F0", 7080, 7360), ("F5", 6460, 6640),
           ("G2", 5700, 5840), ("K0", 5190, 5350), ("K5", 4340, 4540), ("M0", 3800, 3849),
           ("M3", 3370, 3490), ("M5", 2920, 3150))

#: O subtypes from log10 [EW(He I 4471) / EW(He II 4542)]: Conti & Alschuler (1971) as
#: tabulated and extended by Mathys (1988). Upper edge of each type.
O_TYPES = ((-0.60, "O4"), (-0.45, "O5"), (-0.30, "O5.5"), (-0.20, "O6"), (-0.10, "O6.5"), (0.00, "O7"),
           (0.10, "O7.5"), (0.20, "O8"), (0.30, "O8.5"), (0.45, "O9"), (0.65, "O9.5"), (1.00, "O9.7"))

#: Narrow windows for the helium lines of O stars (air wavelengths, Angstrom).
HELIUM_AIR = {"HeII 4542": ((4520, 4530), (4536, 4547), (4556, 4562)),
              "HeI 4471": ((4455, 4462), (4465, 4477), (4490, 4502)),
              "HeII 4200": ((4178, 4188), (4194, 4206), (4210, 4220)),
              "HeII 4686*": ((4668, 4677), (4680, 4692), (4694, 4704))}
#: Diffuse interstellar bands: absorption by something between the stars. More than 500 are
#: known, and what makes nearly all of them is not (ionised buckminsterfullerene, C60+, makes
#: a few in the near infrared: Campbell et al. 2015). Windows in air, ours.
DIB_AIR = {"DIB 4430": ((4395, 4405), (4412, 4448), (4455, 4462)), "DIB 5780": ((5765, 5774), (5776, 5786), (5800, 5812)),
           "DIB 6284": ((6255, 6268), (6273, 6295), (6305, 6320)), "DIB 6614": ((6595, 6606), (6609, 6619), (6622, 6640))}
for _k, _v in {**HELIUM_AIR, **DIB_AIR}.items():
    S.INDEX[_k] = S._vac(*_v)

BAD_QUAL = 256 | 2048                       #: emission lines; "blowtorch" detector artefact


def line_table(force: bool = False) -> pd.DataFrame:
    """Every index of every MaStar star, with the catalogue columns."""
    path = C.CACHE_DIR / "mastar_lines.pkl"
    if path.exists() and not force and path.stat().st_mtime > L.TABLE.stat().st_mtime:
        return pd.read_pickle(path)
    d, flux, ivar = L.load()
    flux, ivar = np.asarray(flux), np.asarray(ivar)
    out = d.copy()
    for name in S.INDEX:
        ew, err = [], []
        for k in range(0, len(d), 2000):
            w, e = S.equivalent_width(L.LOGLAM, flux[k:k + 2000], name, ivar[k:k + 2000])
            ew.append(w), err.append(e)
        out[name], out[f"{name}_err"] = np.concatenate(ew), np.concatenate(err)
    out["TiO5"] = S.tio5(L.LOGLAM, flux)
    out["D4000n"] = S.d4000n(L.LOGLAM, flux)
    out.to_pickle(path)
    return out


def o_stars(t: pd.DataFrame) -> pd.DataFrame:
    """Stars with ionised helium in absorption (He II 4542 at > 5 sigma), typed by He I / He II."""
    m = ((t.teff > 14_000) & (t.s2n > 100) & (t["HeII 4542"] > 5 * t["HeII 4542_err"])
         & (t["HeII 4542"] > 0.15) & (t["HeII 4200"] > 3 * t["HeII 4200_err"]) & (t["HeI 4471"] > 0)
         & (t.logg < 4.95))
    o = t[m].copy()
    o["log_ratio"] = np.log10(o["HeI 4471"] / o["HeII 4542"])
    rel = np.hypot(o["HeI 4471_err"] / o["HeI 4471"], o["HeII 4542_err"] / o["HeII 4542"])
    o["log_ratio_err"] = rel / np.log(10)
    o["subtype"] = [next((n for top, n in O_TYPES if r < top), "B0") for r in o.log_ratio]
    o["teff_type"] = [MAIN_SEQUENCE.get(s, np.nan) for s in o.subtype]
    return o.sort_values("log_ratio")


def horizontal_branch(t: pd.DataFrame) -> np.ndarray:
    """Hot stars that are poor in metals and low in gravity: old stars of the halo, not the main sequence.

    They burn helium and only pass for A stars. Their places in the sky agree: a median 46 degrees
    from the plane of the Galaxy between 9,000 and 10,000 K, against 7 degrees for the other stars.
    """
    return ((t.teff > 7300) & (t.teff < 12_500) & (t.logg < 3.95) & (t.feh < -0.5)).to_numpy()


def clean(t: pd.DataFrame, *, dwarfs: bool = True, halo: bool = False, min_s2n: float = 40.0) -> np.ndarray:
    """Stars fit for stacking: good quality, a real temperature, no grid-edge subdwarfs.

    ``dwarfs``: the main sequence only; with ``halo`` its look-alikes of the horizontal branch stay in.
    """
    m = (np.isfinite(t.teff) & ((t.qual & BAD_QUAL) == 0) & (t.s2n > min_s2n)
         & ((t.n_methods >= 2) | (t.teff < 3500)) & (t.good_frac > 0.93))
    if dwarfs:
        m &= (t.logg > np.where(t.teff > 9000, 3.3, 3.8)) & ~((t.logg > 4.7) & (t.teff > 9000))
        if not halo:
            m &= ~horizontal_branch(t)
    return m.to_numpy()


def m_dwarf_type(t: pd.DataFrame) -> np.ndarray:
    """M subtype (0-6) of dwarfs from the TiO band at 7100 A (Reid, Hawley & Gizis 1995)."""
    sub = 8.2 - 10.775 * t.TiO5.to_numpy()
    dwarf = ((t.teff < 4000) & (t.logg > 4.2)).to_numpy()
    return np.where(dwarf & (sub > -0.5) & (sub < 6.6), sub, np.nan)


def corrected_temperature(t: pd.DataFrame) -> np.ndarray:
    """MaStar's temperature, except at the two ends where its model grids run out.

    O stars and M dwarfs get the main-sequence temperature of the spectral type that we read
    from their own spectra (He I / He II, and TiO).
    """
    teff = t.teff.to_numpy(float).copy()
    o = o_stars(t)
    teff[o.index.to_numpy()] = o.teff_type.to_numpy()
    sub = m_dwarf_type(t)
    m = np.isfinite(sub)
    nodes = np.array([0, 2, 3, 4, 5, 6])
    teff[m] = np.interp(np.clip(sub[m], 0, 6), nodes, [MAIN_SEQUENCE[f"M{n}"] for n in nodes])
    return teff


# --- Stacks -----------------------------------------------------------------------------------

def dereddened(flux, av):
    """Undo interstellar dust with the catalogue's A_V (not negative; zero where unknown)."""
    a = np.clip(np.nan_to_num(np.asarray(av, float)), 0.0, None)
    return flux * 10.0 ** (0.4 * a[:, None] * L.dust_curve(LAM)[None, :])


def normalise(flux, lo: float = 5450.0, hi: float = 5550.0):
    """Divide each spectrum by its median flux between lo and hi."""
    w = (LAM > lo) & (LAM < hi)
    return flux / np.nanmedian(flux[:, w], axis=1)[:, None]


def nanmedian(a):
    """Median over the first axis, NaN (silently) where nothing is left."""
    out = np.full(a.shape[1], np.nan)
    ok = np.isfinite(a).any(axis=0)
    out[ok] = np.nanmedian(a[:, ok], axis=0)
    return out


def upper_envelope(y, width_pix: int = 301, percentile: float = 90.0):
    """Pseudo-continuum: a running high percentile, smoothed. For pictures, not for measuring."""
    from scipy.ndimage import percentile_filter, uniform_filter1d
    y = np.asarray(y, float)
    ok = np.isfinite(y)
    if ok.sum() < width_pix:
        return np.full_like(y, np.nan)
    z = np.interp(np.arange(len(y)), np.flatnonzero(ok), y[ok])
    c = percentile_filter(z, percentile, size=width_pix, mode="nearest")
    return uniform_filter1d(c, width_pix, mode="nearest")


def shape_and_lines(spec, width_pix: int = 301):
    """Median spectrum of a group for pictures: median of the lines times median of the slopes.

    A plain median jumps wherever a star has a gap and the others have a different overall
    slope. So each spectrum is divided by its own running mean first.
    """
    from scipy.ndimage import uniform_filter1d
    good = np.isfinite(spec)
    y = np.where(good, spec, 0.0)
    num, den = y, good.astype(float)
    for _ in range(2):
        num = uniform_filter1d(num, width_pix, axis=1, mode="nearest")
        den = uniform_filter1d(den, width_pix, axis=1, mode="nearest")
    with np.errstate(invalid="ignore", divide="ignore"):
        shape = np.where(den > 0.05, num / den, np.nan)
        return nanmedian(np.where(good, spec / shape, np.nan)) * nanmedian(shape)


def class_stacks(t: pd.DataFrame, flux, max_stars: int = 80) -> dict:
    """Median spectrum of each class of the poster: dwarfs, dust-corrected, F(5500 A) = 1."""
    teff = corrected_temperature(t)
    ok = clean(t)
    o = set(o_stars(t).index)
    out = {}
    for name, lo, hi in CLASSES:
        if name.startswith("O"):
            k = np.array([i for i in o if (t.qual[i] & BAD_QUAL) == 0 and t.s2n[i] > 200
                          and lo <= teff[i] <= hi and t.av[i] < 3.5])
        else:
            m = ok & (teff >= lo) & (teff <= hi) & ~t.index.isin(o)
            if 3700 < hi < 7500:               # cool stars: keep near-solar composition
                m &= (np.abs(t.feh + 0.05) < 0.3).to_numpy()
            k = np.where(m)[0]
            dust = np.nan_to_num(t.av.to_numpy()[k], nan=0.0)
            k = k[np.argsort(dust, kind="stable")][:max_stars]   # the least dusty ones
        spec = normalise(dereddened(np.asarray(flux[np.sort(k)]), t.av.to_numpy()[np.sort(k)]))
        out[name] = {"n": len(k), "teff": float(np.median(teff[k])), "flux": shape_and_lines(spec),
                     "logg": float(np.median(t.logg.to_numpy()[k])), "index": np.sort(k),
                     "feh": float(np.median(t.feh.to_numpy()[k]))}
    return out


def temperature_image(t: pd.DataFrame, flux, n_rows: int = 360, t_hot: float = 40_000.0,
                      t_cool: float = 3_000.0, min_stars: int = 3):
    """Mean normalised spectrum in rows of constant step in log T: the sequence as an image."""
    teff = corrected_temperature(t)
    ok = clean(t, min_s2n=30.0)
    ok |= t.index.isin(o_stars(t).index)
    k = np.where(ok)[0]
    x = np.log(teff[k])
    order = np.argsort(x)
    k, x = k[order], x[order]
    centres = np.linspace(np.log(t_hot), np.log(t_cool), n_rows)
    half = 0.5 * abs(centres[1] - centres[0])
    rows = np.full((n_rows, flux.shape[1]), np.nan)
    width = np.zeros(n_rows)
    for r, c in enumerate(centres):
        w = max(1.5 * half, 0.006)
        while True:
            a, b = np.searchsorted(x, [c - w, c + w])
            if b - a >= min_stars or w > 0.2:
                break
            w *= 1.25
        sel = k[a:b]
        if len(sel) == 0:
            continue
        if len(sel) > 40:
            sel = sel[np.linspace(0, len(sel) - 1, 40).astype(int)]
        s = np.sort(sel)
        spec = normalise(dereddened(np.asarray(flux[s]), t.av.to_numpy()[s]))
        rows[r] = shape_and_lines(spec)
        width[r] = w
    return np.exp(centres), rows, width


# --- Line strength against temperature -------------------------------------------------------------

def running_median(x, y, centres, half_width: float, min_n: int = 5):
    """Median and 16-84% range of y in windows of +-half_width in x."""
    o = np.argsort(x)
    x, y = np.asarray(x)[o], np.asarray(y)[o]
    out = np.full((len(centres), 4), np.nan)
    for k, c in enumerate(centres):
        a, b = np.searchsorted(x, [c - half_width, c + half_width])
        v = y[a:b][np.isfinite(y[a:b])]
        if len(v) >= min_n:
            out[k] = [*np.percentile(v, [50, 16, 84]), len(v)]
    return out


def _smooth_peak(x, y, w, h: float, grid):
    """Maximum of a locally weighted quadratic regression of y on x (kernel width h)."""
    best, at = -np.inf, np.nan
    for g in grid:
        u = x - g
        k = w * np.exp(-0.5 * (u / h) ** 2)
        s0, s1, s2, s3, s4 = (np.sum(k * u**p) for p in range(5))
        b = np.array([np.sum(k * y * u**p) for p in range(3)])
        a = np.array([[s0, s1, s2], [s1, s2, s3], [s2, s3, s4]])
        try:
            v = np.linalg.solve(a, b)[0]
        except np.linalg.LinAlgError:
            continue
        if v > best:
            best, at = v, g
    return at, best


def balmer_peak(t: pd.DataFrame, line: str, teff=None, n_boot: int = 300, h: float = 0.05, seed: int = 9):
    """Temperature at which a Balmer line of main-sequence stars is strongest."""
    teff = corrected_temperature(t) if teff is None else np.asarray(teff, float)
    ok = clean(t, min_s2n=30.0) & np.isfinite(teff) & np.isfinite(t[line].to_numpy())
    ok &= (teff > 6800) & (teff < 14_000)
    x, y = np.log(teff[ok]), t[line].to_numpy()[ok]
    # outliers (binaries, emission, wrong parameters): 4-sigma clip about a running median
    med = running_median(x, y, x, 0.05)
    good = np.abs(y - med[:, 0]) < 4 * np.maximum((med[:, 2] - med[:, 1]) / 2, 0.3)
    x, y = x[good], y[good]
    # weight each star by the inverse density of temperatures, so that the crowded cool side
    # does not outvote the sparse hot side inside the kernel
    dens = np.array([np.sum(np.abs(x - a) < 0.05) for a in x], float)
    w = 1.0 / dens
    grid = np.linspace(np.log(7500), np.log(11_500), 215)         # steps of 17 K
    at, best = _smooth_peak(x, y, w, h, grid)
    rng = np.random.default_rng(seed)
    boot = []
    for _ in range(n_boot):
        k = rng.integers(0, len(x), len(x))
        boot.append(_smooth_peak(x[k], y[k], w[k], h, grid)[0])
    lo, hi = np.percentile(np.exp(boot), [16, 84])
    return {"teff": float(np.exp(at)), "lo": float(lo), "hi": float(hi), "ew": float(best), "n": int(len(x))}


# --- Payne's claim ----------------------------------------------------------------------------------

def _spline_basis(x, knots):
    """Cubic B-spline design matrix."""
    from scipy.interpolate import BSpline
    k = 3
    t = np.r_[[knots[0]] * k, knots, [knots[-1]] * k]
    return BSpline.design_matrix(np.clip(x, knots[0], knots[-1] - 1e-9), t, k).toarray()


def variance_explained(t: pd.DataFrame, flux, *, t_min: float, t_max: float, per_bin: int = 60,
                       n_bins: int = 24, seed: int = 25) -> dict:
    """Share of the star-to-star variance of line spectra explained by T, then log g, then [Fe/H].

    Spectra (3900-6800 A) are divided by a smooth continuum, so colours (and dust) do not
    count, only lines and bands. Stars are drawn evenly in log T so that no type dominates.
    The share is cross-validated (fit on half the stars, scored on the other half).
    """
    ok = clean(t, dwarfs=False, min_s2n=60.0) & np.isfinite(t.feh).to_numpy()
    teff = t.teff.to_numpy(float)
    ok &= (teff > t_min) & (teff < t_max) & ~((t.logg > 4.7) & (t.teff > 9000)).to_numpy()
    rng = np.random.default_rng(seed)
    x = np.log(teff)
    edges = np.linspace(np.log(t_min), np.log(t_max), n_bins + 1)
    pick = []
    for a, b in zip(edges[:-1], edges[1:]):
        k = np.where(ok & (x >= a) & (x < b))[0]
        pick.append(rng.permutation(k)[:per_bin])
    k = np.sort(np.concatenate(pick))
    m = (LAM > 3900) & (LAM < 6800)
    y = np.array([_line_spectrum(np.asarray(flux[i])[m], L.LOGLAM[m]) for i in k])
    y = y.reshape(len(k), -1)
    xk, g, z = x[k], t.logg.to_numpy(float)[k], t.feh.to_numpy(float)[k]
    base = _spline_basis(xk, np.linspace(xk.min(), xk.max() + 1e-6, 10))
    coarse = _spline_basis(xk, np.linspace(xk.min(), xk.max() + 1e-6, 4))
    designs = {"T": base,
               "T + [Fe/H]": np.hstack([base, coarse * z[:, None], coarse * z[:, None] ** 2]),
               "T + log g": np.hstack([base, coarse * g[:, None], coarse * g[:, None] ** 2]),
               "T + log g + [Fe/H]": np.hstack([base, coarse * g[:, None], coarse * g[:, None] ** 2,
                                                coarse * z[:, None], coarse * z[:, None] ** 2]),
               "[Fe/H] alone": np.stack([z**p for p in range(5)], axis=1)}
    fold = rng.permutation(len(k)) % 2
    total = resid = None
    out = {"n": int(len(k)), "feh_range": [float(v) for v in np.percentile(z, [5, 95])]}
    for name, a in designs.items():
        total = resid = 0.0
        for f in (0, 1):
            tr, te = fold != f, fold == f
            u = a[tr]
            coef = np.linalg.solve(u.T @ u + 1e-3 * np.eye(u.shape[1]), u.T @ y[tr])
            resid += np.sum((y[te] - a[te] @ coef) ** 2)
            total += np.sum((y[te] - y[tr].mean(axis=0)) ** 2)
        out[name] = float(1.0 - resid / total)
    return out


def _line_spectrum(f, loglam, bin_pix: int = 6):
    """Spectrum divided by its smooth shape (running mean, 300 pixels), rebinned."""
    from scipy.ndimage import uniform_filter1d
    f = f.astype(float)
    bad = ~np.isfinite(f)
    if bad.any():
        f[bad] = np.interp(np.flatnonzero(bad), np.flatnonzero(~bad), f[~bad])
    c = uniform_filter1d(uniform_filter1d(f, 301, mode="nearest"), 301, mode="nearest")
    r = f / c
    n = len(r) // bin_pix * bin_pix
    return r[:n].reshape(-1, bin_pix).mean(axis=1)


# --- Interstellar lines in hot stars -------------------------------------------------------------------

INTERSTELLAR = ("Na D", *DIB_AIR)


def interstellar_lines(t: pd.DataFrame) -> dict:
    """Na D and the diffuse bands in stars above 11,000 K: do they follow the star or the dust?"""
    from scipy.stats import spearmanr
    m = (clean(t, halo=True, min_s2n=60.0) & (t.teff > 11_000) & np.isfinite(t.av) & np.isfinite(t["Na D"])).to_numpy()
    k = np.where(m)[0]
    x, teff = t.av.to_numpy()[k], t.teff.to_numpy()[k]
    out = {"n": len(k), "n_low": int((x < 0.3).sum()), "n_high": int((x > 1.5).sum()), "index": k}
    for name in INTERSTELLAR:
        y = t[name].to_numpy()[k]
        g = np.isfinite(y)
        r, p = spearmanr(x[g], y[g])
        rt, pt = spearmanr(teff[g], y[g])
        out[name] = {"n": int(g.sum()), "rho_dust": float(r), "p_dust": float(p), "rho_teff": float(rt),
                     "p_teff": float(pt), "ew_low_dust": float(np.median(y[g & (x < 0.3)])),
                     "ew_high_dust": float(np.median(y[g & (x > 1.5)]))}
    return out


def sodium_velocity(t: pd.DataFrame, flux, control: bool = False) -> pd.DataFrame:
    """Velocity of the Na D doublet in the star's own rest frame, for stars above 11,000 K.

    A stellar line sits at zero whatever the star does. A cloud between the stars keeps its
    own (small) velocity, so in the frame of a star moving at v its line appears near -v.
    ``control``: the same for 150 fast-moving stars of 5,000-5,600 K, which do have sodium.
    """
    if control:
        m = clean(t, min_s2n=80.0) & ((t.teff > 5000) & (t.teff < 5600) & (np.abs(t.heliov) > 40)).to_numpy()
        m &= np.cumsum(m) <= 150
    else:
        m = clean(t, halo=True, min_s2n=80.0) & ((t.teff > 11_000) & (t["Na D"] > 0.35) & (t.logg < 4.7)).to_numpy()
    side = ((LAM > 5865) & (LAM < 5878)) | ((LAM > 5908) & (LAM < 5922))
    core = (LAM > 5880) & (LAM < 5908)
    grid = [(v, s, np.array([np.exp(-0.5 * (S.C_KMS * np.log(LAM[core] / (w * (1 + v / S.C_KMS))) / s) ** 2)
                             for w in (5891.58, 5897.56)]))
            for v in np.arange(-400.0, 401.0, 5.0) for s in (75.0, 95.0, 120.0)]
    rows = []
    for i in np.where(m)[0]:
        y = np.asarray(flux[i], float)
        c = side & np.isfinite(y)
        if c.sum() < 20 or not np.isfinite(y[core]).all():
            continue
        r = 1 - y[core] / np.polyval(np.polyfit(LAM[c] - 5890, y[c], 1), LAM[core] - 5890)
        best = (np.inf, 0.0)
        for v, _, a in grid:
            q = np.linalg.solve(a @ a.T, a @ r)
            if q.min() > 0:
                e = float(np.sum((r - q @ a) ** 2))
                if e < best[0]:
                    best = (e, v)
        rows.append((i, float(t.heliov[i]), best[1], float(t.teff[i]), float(t["Na D"][i]), float(t.av[i])))
    return pd.DataFrame(rows, columns=["index", "v_star", "v_line", "teff", "ew", "av"])


# --- SEGUE's 297,000 stars ------------------------------------------------------------------------------

def sspp() -> pd.DataFrame:
    """SSPP parameters and line strengths (S/N > 20), all plates."""
    path = C.CACHE_DIR / "sspp.pkl"
    files = [C.RAW_DIR / "skyserver" / f"sspp-{lo:04d}.csv.gz" for lo in C.SSPP_PLATE_EDGES[:-1]]
    if path.exists() and path.stat().st_mtime > max(f.stat().st_mtime for f in files):
        return pd.read_pickle(path)
    parts = [pd.read_csv(f, skiprows=1, float_precision="round_trip") for f in files]
    d = pd.concat([p for p in parts if len(p)], ignore_index=True)
    d = d.replace(-9.999, np.nan).drop_duplicates("SPECOBJID").reset_index(drop=True)
    d.to_pickle(path)
    return d


if __name__ == "__main__":
    tab = line_table(force="--force" in sys.argv)
    print(o_stars(tab)[["mangaid", "teff", "teff_err", "HeI 4471", "HeII 4542", "log_ratio",
                        "log_ratio_err", "subtype", "teff_type", "s2n", "qual"]].to_string())
    for ln in ("Hdelta", "Hgamma", "Hbeta", "Halpha"):
        print(ln, balmer_peak(tab, ln, n_boot=100))
    for meth in ("teff_ji", "teff_dl", "teff_lh", "teff_yc"):
        print(meth, balmer_peak(tab, "Hbeta", teff=tab[meth], n_boot=100))
    s = interstellar_lines(tab)
    print({k: v for k, v in s.items() if k != "index"})
