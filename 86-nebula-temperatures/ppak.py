"""The whole bright part of the Orion Nebula in 8,281 fibre spectra (PPAK, Calar Alto).

Sanchez et al. (2007, A&A 465, 207) covered 5' x 6' with 2.7" fibres in 1.5 hours, through thin
cloud. The spectra run from 3700 to 7090 A, so unlike MUSE they hold [O III] 4363 as well as
[N II] 5755: two thermometers, one for the inner and one for the outer gas.

The night was not photometric, so no thermometer here trusts the flux scale over a long stretch
of wavelength. Each faint line is measured against a hydrogen or helium line next to it, each
bright line likewise, and atomic theory links the two neighbours. Dust drops out the same way.
"""

from __future__ import annotations

import math
import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import atoms as A  # noqa: E402
import config as C  # noqa: E402
import gas as G  # noqa: E402
import linefit as L  # noqa: E402
import numpy as np  # noqa: E402

FOLDER = C.RAW_DIR / "orion_ppak"
CHANNELS, WAVE0, DWAVE = 2120, 3700.0, 1.6
WAVE = WAVE0 + DWAVE * np.arange(CHANNELS)
T_GAS, DENS, R_V = 8700.0, 4000.0, 5.5        #: for hydrogen, and Orion's large dust grains
#: The crowd of faint lines around H gamma, (wavelength, strength with H gamma = 1), from the
#: echelle spectrum of Esteban et al. (2004). Our spectra blur them into a false continuum, and
#: under [O III] 4363 into the line itself. Each is far too weak to fit; together they make up 2.0%
#: of H gamma, and 4363 only 2.5%. So they are fitted as companions of H gamma.
COMPANIONS = tuple((wave, flux / 38.720) for wave, flux in (
    (4287.39, 0.065), (4294.85, 0.015), (4300.66, 0.055), (4303.82, 0.014), (4307.23, 0.006),
    (4317.14, 0.038), (4319.63, 0.022), (4325.76, 0.014), (4326.32, 0.026), (4332.69, 0.018),
    (4336.79, 0.019), (4344.35, 0.005), (4345.55, 0.055), (4346.85, 0.013), (4349.43, 0.056),
    (4351.26, 0.007), (4352.78, 0.010), (4359.34, 0.050), (4361.54, 0.014), (4364.61, 0.005),
    (4366.89, 0.042), (4368.22, 0.063), (4375.72, 0.008), (4391.94, 0.012), (4409.30, 0.008),
    (4413.78, 0.036), (4414.90, 0.032), (4416.27, 0.040), (4416.97, 0.024), (4422.36, 0.005),
    (4428.54, 0.008)))
#: Windows: (low, high, polynomial terms, lines). Shift and width come from the window's own
#: strong lines, fibre by fibre; the shape of a line is set by the instrument (8-10 A wide).
WINDOWS = {
    "oii": (3703.0, 3765.0, 1, {"[O II] 3727": 3727.4, "H12": 3750.15}),
    "hd": (4045.0, 4135.0, 2, {"[S II] 4069": 4068.60, "[S II] 4076": 4076.35, "Hd": 4101.74,
                               "4120": 4120.8}),
    "hg": (4285.0, 4430.0, 1, {"Hg": ((4340.47, 1.0), *COMPANIONS), "Hg I 4358": 4358.33,
                               "[O III] 4363": 4363.21, "He I 4388": 4387.93}),
    "4471": (4440.0, 4505.0, 2, {"He I 4471": 4471.50}),
    "hb": (4820.0, 5060.0, 2, {"Hb": 4861.33, "4881": 4881.0, "He I 4922": 4921.93,
                               "[O III] 4959": 4958.91, "[O III] 5007": 5006.84,
                               "He I 5016": 5015.68}),
    "5461": (5430.0, 5490.0, 1, {"Hg I 5461": 5460.74}),
    "cliii": (5495.0, 5605.0, 1, {"[Cl III] 5518": 5517.72, "[Cl III] 5538": 5537.88,
                                  "[O I] 5577": 5577.34}),
    "5755": (5715.0, 5800.0, 1, {"[N II] 5755": 5754.64, "Si III 5740": 5739.73}),
    "5876": (5835.0, 5925.0, 1, {"He I 5876": 5875.62, "Na": 5893.0}),
    "6312": (6270.0, 6395.0, 1, {"[O I] 6300": 6300.30, "[S III] 6312": 6312.08, "Si II": 6347.1,
                                 "[O I] 6364": 6363.78, "Si II 6371": 6371.4}),
    "ha": (6505.0, 6640.0, 2, {"[N II] 6548": 6548.05, "Ha": 6562.80, "[N II] 6584": 6583.45}),
    "sii": (6645.0, 6780.0, 1, {"He I 6678": 6678.15, "[S II] 6716": 6716.44,
                                "[S II] 6731": 6730.82}),
}


#: The survey is a spiral of 27 exposures. Its position table holds the steps the telescope was
#: told to make, 60" each, and the real steps were a little different, so the error grows from 3"
#: at the start to 15" at the end. For each exposure: fibres in the file, and the error east and
#: north in arcseconds. Exposures 1-20 and 24 were slid over the MUSE image of the same light
#: (4595-4844 A, itself within 0.1" of Gaia), 21-23 over Gaia's stars; both ways agree to 0.7".
#: Exposures 13 and 25-27, taken through cloud, follow the trend of the others.
EXPOSURES = (
    (331, 1.4, 2.6), (320, 1.9, 1.2), (310, 0.9, 1.8), (310, 3.3, 2.3), (310, 4.0, 2.7),
    (310, 4.4, 2.5), (300, 5.5, 1.8), (310, 5.8, 3.4), (310, 6.8, 3.3), (300, 6.5, 3.5),
    (310, 5.2, 2.1), (300, 6.0, 2.7), (310, 7.5, 4.0), (300, 9.2, 5.0), (310, 8.3, 5.8),
    (300, 9.4, 6.0), (310, 10.1, 6.1), (300, 10.7, 6.7), (300, 10.7, 6.0), (310, 10.7, 6.1),
    (300, 12.6, 6.3), (310, 12.6, 7.6), (300, 13.6, 6.4), (300, 13.7, 8.1), (310, 13.6, 7.4),
    (300, 14.1, 7.7), (300, 14.6, 8.0))
#: Stars of Gaia DR3 to check that with: arcsec east and north of theta1 Ori C, G magnitude.
STARS = ((96.1, -94.9, 5.0), (63.6, 98.5, 9.5), (7.7, 97.5, 10.3), (22.2, 37.4, 11.4),
         (-85.6, -21.8, 11.5), (33.0, 169.1, 11.7), (68.5, -26.2, 11.7), (-7.7, -27.2, 12.0),
         (40.0, 164.1, 12.1), (11.3, 111.1, 12.1), (-57.7, -21.3, 12.2), (28.5, 45.4, 12.4),
         (56.1, 145.9, 12.4))


#: The last three exposures, far west, went through thick cloud: what they hold is mostly night sky
#: scaled up, and their colours are wrong (H alpha over H beta below what hydrogen can do). They
#: count in the sum over the whole survey, but not in the maps.
CLOUDED = 3


@lru_cache(maxsize=1)
def spectra(corrected: bool = True) -> tuple:
    """Spectra [fibre, channel] and arcseconds east and north of theta1 Ori C."""
    data = np.fromfile(FOLDER / "ORION_new_clean_cor.fits", dtype=">f8", offset=2880)
    data = data[:len(data) // CHANNELS * CHANNELS].reshape(-1, CHANNELS).astype(float)
    _, east, north, _ = np.loadtxt(FOLDER / "ORION_new_clean.txt", skiprows=1).T
    if corrected:
        size, off_east, off_north = np.array(EXPOSURES).T
        east = east - np.repeat(off_east, size.astype(int))
        north = north - np.repeat(off_north, size.astype(int))
    return data, east, north


def star_offsets(corrected: bool = True) -> np.ndarray:
    """Where the stars of ``STARS`` appear in the survey minus where Gaia has them [star, 2]: the
    centre of the red light that stands out from the nebula around, for each star that does."""
    data, east, north = spectra(corrected)
    red = np.nanmedian(data[:, (WAVE > 6050) & (WAVE < 6270)], axis=1)
    out = []
    for e, n, _ in STARS:
        reach = 4.5 if corrected else 18.0
        d = np.hypot(east - e, north - n)
        near, ring = d < reach, (d > reach) & (d < reach + 7)
        extra = np.clip(red[near] / np.median(red[ring]) - 1.12, 0, None)
        if extra.sum() > 0.3:
            out.append((np.sum(extra * east[near]) / extra.sum() - e,
                        np.sum(extra * north[near]) / extra.sum() - n))
    return np.array(out)


# --- Lines ------------------------------------------------------------------------------------------

#: The shape of a line: the image of a round fibre (a disc) blurred by the optics, plus wide wings
#: that fall as (1 + (x/half)^2)^-1.25. In units of the width "sigma" that a plain Gaussian fit
#: finds: the blur, the radius of the disc, the share of light in the wings, their half width.
#: Fitted to 4959, 5007, H beta, 5876 and 4471, added up over 1,556 bright fibres. It matters:
#: 4363 stands 23 A from H gamma, 40 times brighter, and Gaussian wings made it 25% too strong.
SHAPE, STEEP = (0.622, 1.330, 0.131, 1.092), 1.25


@lru_cache(maxsize=1)
def _shape_table() -> tuple:
    """The line shape as a table over (wavelength - centre) / sigma, averaged over a channel."""
    blur, radius, share, half = SHAPE
    x = np.linspace(-60, 60, 12001)
    angle = np.linspace(0, np.pi, 42)[1:-1]
    column = np.sin(angle) ** 2 / np.sum(np.sin(angle) ** 2)          # of the disc, seen edge-on
    core = sum(c * np.exp(-0.5 * ((x - radius * np.cos(a)) / blur) ** 2)
               for a, c in zip(angle, column)) / (np.sqrt(2 * np.pi) * blur)
    wings = math.gamma(STEEP) / (math.sqrt(math.pi) * math.gamma(STEEP - 0.5) * half) \
        * (1 + (x / half) ** 2) ** -STEEP
    n = int(round(DWAVE / 4.2 / (x[1] - x[0])))
    return x, np.convolve((1 - share) * core + share * wings, np.full(n, 1 / n), mode="same")


def _profile(wave, mu, sigma) -> np.ndarray:
    """Unit-flux line profile [fibre, channel] for centres and widths [fibre]."""
    x, y = _shape_table()
    return np.interp((wave[None, :] - mu[:, None]) / sigma[:, None], x, y) / sigma[:, None]


#: How well the profile above describes a real line (share of its height). Under a bright line this
#: error is larger than the noise, so for the sake of its faint neighbours channels there count less.
PROFILE_ERROR = 0.04


def _solve(wave, data, lines: dict, n_poly: int, velocity, sigma, fixed=None) -> dict:
    """Least-squares fluxes of all lines plus a polynomial, fibre by fibre.

    Solved twice: with equal weights, for the lines that dominate the window; and with channels
    under those lines counting less, for the faint ones beside them. A line may bring companions of
    known relative strength: ((wavelength, share), ...). ``fixed`` = {line: flux}: known
    contributions, taken out beforehand.
    """
    u = (wave - 0.5 * (wave[0] + wave[-1])) / (0.5 * (wave[-1] - wave[0]))
    shift = 1 + velocity / L.C_KMS
    columns = [np.broadcast_to(u ** k, data.shape) for k in range(n_poly + 1)]
    free = []
    for name, lam in lines.items():
        parts = lam if isinstance(lam, tuple) else ((lam, 1.0),)
        p = sum(share * _profile(wave, w * shift, sigma) for w, share in parts)
        if fixed and name in fixed:
            data = data - fixed[name][:, None] * p
        else:
            columns.append(p)
            free.append(name)
    x = np.stack(columns, 2)                                       # [fibre, channel, term]
    weight = np.ones_like(data)
    for step in range(4):
        inv = np.linalg.inv(np.einsum("fct,fc,fcs->fts", x, weight, x))
        coef = np.einsum("fts,fcs,fc,fc->ft", inv, x, weight, data)
        res = data - np.einsum("fct,ft->fc", x, coef)
        if step < 3:
            bright = np.einsum("fct,ft->fc", x[:, :, n_poly + 1:],
                               np.clip(coef[:, n_poly + 1:], 0, None))
            quiet = bright <= np.percentile(bright, 40, axis=1, keepdims=True)
            noise = 1.4826 * np.array([np.median(np.abs(r[q])) for r, q in zip(res, quiet)])
            noise = np.maximum(noise, 1e-3 * np.abs(coef[:, 0]))[:, None]
            weight = 1.0 / (noise ** 2 + (PROFILE_ERROR * bright) ** 2)
        if step == 0:
            equal = coef
    out = {"cont": coef[:, 0]}
    top = np.median(equal[:, n_poly + 1:].max(1))
    for k, name in enumerate(free, start=n_poly + 1):
        dominant = np.median(equal[:, k]) > 0.25 * top
        out[name] = equal[:, k] if dominant else coef[:, k]
        out[name + "_err"] = np.sqrt(inv[:, k, k])
    return out


def _shape(data) -> dict:
    """Shift (km/s) and core width (A) of every fibre, measured on strong lines and drawn as a
    smooth curve of wavelength through them."""
    points = {"hd": (4101.74, 14), "hg": (4340.47, 12), "hb": (4861.33, 13), "5007": (5006.84, 9),
              "5876": (5875.62, 12), "ha": (6562.80, 7)}
    lam, vel, sig = [], [], []
    for centre, half in points.values():
        k = np.abs(WAVE - centre) < half
        r = L.fit(WAVE[k], data[:, k], {"l": centre}, velocity=0.0, sigma=4.1, free=True,
                  n_poly=1, sigma_range=(2.8, 6.5))
        lam.append(centre)
        vel.append(r["velocity"])
        sig.append(r["sigma"])
    lam, vel, sig = np.array(lam), np.array(vel), np.array(sig)
    good = np.isfinite(vel) & np.isfinite(sig) & (np.abs(vel) < 200)
    out = {}
    for key, (lo, hi, _, _) in WINDOWS.items():
        x0 = 0.5 * (lo + hi)
        w = good * np.exp(-0.5 * ((lam[:, None] - x0) / 350.0) ** 2) + 1e-9 * good
        out[key] = tuple(np.where(good, w * q, 0).sum(0) / w.sum(0) for q in (vel, sig))
    return out


def lines(force: bool = False) -> dict:
    """Flux and error of every line in every fibre."""
    path = C.CACHE_DIR / "ppak_lines.npz"
    if path.exists() and not force:
        with np.load(path) as z:
            return {k: z[k] for k in z.files}
    data, east, north = spectra()
    shape = _shape(data)
    out = {"east": east, "north": north}
    for key, (lo, hi, n_poly, names) in WINDOWS.items():
        k = (WAVE >= lo) & (WAVE <= hi)
        r = _solve(WAVE[k], data[:, k], names, n_poly, *shape[key])
        out.update({n: v for n, v in r.items() if n != "rms"} | {key + "_cont": r["cont"]})
    out.pop("cont", None)
    # The street lamps' mercury line at 4358 A leans on [O III] 4363. The sky is equally bright
    # over one pointing (a few hundred neighbouring rows), so its other line, 5461 A, tells how
    # much to take away.
    lamp = _running(out["Hg I 5461"])
    ratio, wing = _mercury(out, lamp)
    lo, hi, n_poly, names = WINDOWS["hg"]
    k = (WAVE >= lo) & (WAVE <= hi)
    r = _solve(WAVE[k], data[:, k], names, n_poly, *shape["hg"],
               fixed={"Hg I 4358": ratio * lamp + wing * out["Hg"]})
    out["[O III] 4363 free"] = out["[O III] 4363"]
    for n in ("[O III] 4363", "[O III] 4363_err", "Hg", "Hg_err"):
        out[n] = r[n]
    out["lamp"], out["mercury ratio"] = lamp, np.array(ratio)
    out["airglow"] = _running(out["[O I] 5577"])
    np.savez_compressed(path, **{k: np.asarray(v, "f4") for k, v in out.items()})
    return out


def _running(q, width: int = 160) -> np.ndarray:
    """Running median along the rows, clear of outliers (stars)."""
    from scipy.ndimage import median_filter
    return median_filter(np.where(np.isfinite(q), q, 0.0), size=width, mode="nearest")


def _mercury(m: dict, lamp) -> tuple:
    """What the fitted 4358 A line consists of: the lamps (their 4358/5461 ratio, the same
    everywhere) and a small error of the line profile under the wing of H gamma (a fixed share of
    H gamma)."""
    ok = (m["Hg"] > 100) & (m["hb_cont"] < 3 * np.median(m["hb_cont"] / m["Hb"]) * m["Hb"])
    x = np.stack([lamp[ok], m["Hg"][ok]], 1) / np.sqrt(m["Hg"][ok])[:, None]
    y = m["Hg I 4358"][ok] / np.sqrt(m["Hg"][ok])
    for _ in range(4):                                             # outliers count less
        a = np.linalg.lstsq(x, y, rcond=None)[0]
        res = y - x @ a
        w = np.minimum(1.0, 2.5 * 1.4826 * np.median(np.abs(res)) / np.maximum(np.abs(res), 1e-9))
        x, y = x * np.sqrt(w)[:, None], y * np.sqrt(w)
    return float(a[0]), float(a[1])


# --- Gas ---------------------------------------------------------------------------------------------

#: Four O II lines at 4070-4079 that melt into the [S II] lines there, over H delta (same source).
HIDDEN = {"[S II] 4072": ("Hd", 0.243 / 25.09)}
#: The survey's colours are off: it makes blue lines too strong and red lines too weak. In the same
#: places MUSE finds H alpha / H beta larger by this factor (``orion.against_fibres``; median of 5,800
#: fibres), and the echelle spectrum of Esteban et al. (2004) sides with MUSE. [O III] / H beta agrees.
COLOUR = 1.152


def _average(m: dict, width: float, at: tuple | None, enough: float = 0.6) -> dict:
    """Every line averaged over the fibres around each position, with a Gaussian weight (sigma
    ``width`` arcsec); ``at`` = (east, north), or None for the fibres themselves. ``enough``: the
    sum of weights below which a place counts as not observed."""
    from scipy.spatial import cKDTree
    fibres = np.stack([m["east"], m["north"]], 1)
    target = fibres if at is None else np.stack([np.ravel(at[0]), np.ravel(at[1])], 1)
    if width == 0:
        return dict(m)
    near = cKDTree(target).sparse_distance_matrix(cKDTree(fibres), 3 * width,
                                                  output_type="coo_matrix").tocsr()
    near.data = np.exp(-0.5 * (near.data / width) ** 2) * ~m["star"][near.indices]
    total = np.asarray(near.sum(1)).ravel()
    square = near.multiply(near).tocsr()
    out = {"east": target[:, 0], "north": target[:, 1], "weight": total}
    with np.errstate(invalid="ignore", divide="ignore"):
        for k, v in m.items():
            if k in ("star", "east", "north"):
                continue
            if k.endswith("_err"):
                out[k] = np.sqrt(square @ np.nan_to_num(v) ** 2) / total
            else:
                out[k] = np.where(total > enough, (near @ np.nan_to_num(v)) / total, np.nan)
    return out


def _measured() -> dict:
    """The line list with a flag ("star") for fibres to leave out: those through thick cloud, and
    those that a star spoils, with more continuum per H beta than the 18 fibres around have. A
    star's own spectrum is not smooth, and 4363 and 5755 are so faint that starlight 1.5 times the
    nebula's own continuum already shifts a temperature by 100 K. The halo of theta2 Ori A, the
    brightest star beside the Bar, is wider than that and is cut out as a circle of 23"."""
    from scipy.spatial import cKDTree
    m = {k: v.astype(float) for k, v in lines().items() if v.ndim}
    ratio = m["hb_cont"] / np.where(m["Hb"] > 0, m["Hb"], np.nan)
    place = np.stack([m["east"], m["north"]], 1)
    _, near = cKDTree(place).query(place, k=19)
    around = np.nanmedian(ratio[near[:, 1:]], axis=1)
    m["star"] = ~((ratio < 1.4 * around) & (ratio < 3 * np.nanmedian(ratio)))
    m["star"] |= np.hypot(m["east"] - STARS[0][0], m["north"] - STARS[0][1]) < 23.0
    m["star"][-sum(size for size, _, _ in EXPOSURES[-CLOUDED:]):] = True
    return m


def physics(width: float = 2.5, at: tuple | None = None) -> dict:
    """Dust, density and both temperatures, at every fibre or at the positions ``at`` = (east,
    north), from line strengths averaged over neighbouring fibres."""
    return _gas(_average(_measured(), width, at))


def _gas(m: dict) -> dict:
    """What the line strengths ``m`` (any number of places) say about the gas."""
    e = lambda a, b: np.hypot(m[a + "_err"] / m[a], m[b + "_err"] / m[b])       # noqa: E731
    th = lambda a, b: float(A.hydrogen(a, T_GAS, DENS) / A.hydrogen(b, T_GAS, DENS))  # noqa: E731
    out = {k: m[k] for k in ("east", "north", "Hb", "Ha")}
    out["c"] = A.c_hbeta(COLOUR * m["Ha"] / m["Hb"], th("Ha", "Hb"), R_V)
    dust = lambda wave, ref: 10 ** (out["c"] * (A.reddening(wave, R_V)          # noqa: E731
                                                - A.reddening(ref, R_V)))
    out["Hb clean"] = m["Hb"] * 10 ** out["c"]
    out["[O III]/Hb"] = m["[O III] 5007"] / m["Hb"] * dust(5006.8, 4861.3)
    out["[N II]/Ha"] = m["[N II] 6584"] / m["Ha"]
    out["[S II]/Ha"] = (m["[S II] 6716"] + m["[S II] 6731"]) / m["Ha"]
    out["[O I]/Ha"] = m["[O I] 6364"] / m["Ha"] * dust(6363.8, 6562.8)
    diag = A.diagnostic("n[S II]")
    out["n[S II]"] = diag.density(m["[S II] 6731"] / m["[S II] 6716"], 9000.0)
    out["n[S II]_err"] = e("[S II] 6731", "[S II] 6716") / np.abs(
        diag.slope(9000.0, np.where(np.isfinite(out["n[S II]"]), out["n[S II]"], 3000.0), axis=1))
    dens = np.where(np.isfinite(out["n[S II]"]), out["n[S II]"], np.nanmedian(out["n[S II]"]))
    out["T[O III]"] = G.hot_oxygen(m, dust, th("Hg", "Hb"), dens)
    out["T[O III]_err"] = (m["[O III] 4363_err"] / m["[O III] 4363"]
                           / A.diagnostic("T[O III]").slope(9000.0, 4000.0))
    # [N II]: 5755 against He I 5876, 6584 against He I 6678
    he = float(A.helium("He I 5876", 9000.0, DENS) / A.helium("He I 6678", 9000.0, DENS))
    low = m["[N II] 6584"] * (1 + G.NII_PAIR)
    level = _calibration(th("Ha", "Hb"), he)
    diag = A.diagnostic("T[N II]")
    out["T[N II]"] = diag.temperature(m["[N II] 5755"] / low * dust(5754.6, 6583.5) / level, dens)
    out["T[N II]_err"] = m["[N II] 5755_err"] / m["[N II] 5755"] / diag.slope(9000.0, 4000.0)
    out["red-yellow scale"] = np.array(level)
    # Some pointings were taken through cloud and scaled up, their night sky with them
    out["sky"] = m["airglow"] / m["Hg"]
    return out


@lru_cache(maxsize=1)
def _calibration(balmer: float, theory: float) -> float:
    """Error of the flux scale between 5800 and 6600 A, from two helium lines whose ratio is
    known: observed over expected, one number for the whole survey."""
    m = _measured()
    c = A.c_hbeta(COLOUR * m["Ha"] / m["Hb"], balmer, R_V)
    dust = 10 ** (c * (A.reddening(5875.6, R_V) - A.reddening(6678.2, R_V)))
    good = ~m["star"] & (m["He I 6678"] > 20 * m["He I 6678_err"])
    return float(np.median((m["He I 5876"] / m["He I 6678"] * dust)[good]) / theory)


# --- Maps ------------------------------------------------------------------------------------------

FIELD = (-152.0, 134.0, -156.0, 212.0)    #: arcsec: west and east edge, south and north edge


def sky(pixel: float) -> tuple:
    """East and north of the pixels of a map, and its extent for drawing (east to the left)."""
    west, east, south, north = FIELD
    x = np.arange(east - pixel / 2, west, -pixel)
    y = np.arange(south + pixel / 2, north, pixel)
    return np.meshgrid(x, y), (east, x[-1] - pixel / 2, south, y[-1] + pixel / 2)


#: Airglow (5577 A) over H gamma beyond which the night sky's own features spoil a faint line.
SKY_LIMIT = 0.07


def maps(width: float = 2.0, pixel: float = 1.5, at: tuple | None = None) -> dict:
    """``physics`` on a regular sky grid, or on a grid of your own ``at`` = (east, north); "extent"
    is for drawing. Temperatures only where the sky is faint compared with the nebula and the
    noise below 6%."""
    (east, north), extent = sky(pixel) if at is None else (at, None)
    out = physics(width, (east, north))
    for key in ("T[N II]", "T[O III]"):
        out[key] = np.where((out["sky"] < SKY_LIMIT) & (out[key + "_err"] < 0.06), out[key], np.nan)
    return {k: v.reshape(east.shape) if np.size(v) == east.size else v
            for k, v in out.items()} | {"extent": extent}


# --- The Bright Bar --------------------------------------------------------------------------------

#: The Bar is an ionization front seen edge-on: a point on it (arcsec east, north; where [S II] over
#: H alpha peaks, which is sharpest when the strip is laid at this angle), the direction of
#: its normal pointing away from the star (position angle), and the half length of the strip used.
BAR = {"point": (53.0, -97.8), "normal": 150.0, "half": 40.0}


def bar_coordinates(east, north) -> tuple:
    """Distance across the Bar (away from the star is positive) and along it, in arcsec."""
    a = np.radians(BAR["normal"])
    de, dn = east - BAR["point"][0], north - BAR["point"][1]
    return de * np.sin(a) + dn * np.cos(a), de * np.cos(a) - dn * np.sin(a)


def bar(step: float = 3.0, reach: tuple = (-66.0, 42.0)) -> dict:
    """The gas along a cut across the Bar: all fibres of the strip added up in steps."""
    m = _measured()
    across, along = bar_coordinates(m["east"], m["north"])
    inside = (np.abs(along) < BAR["half"]) & ~m["star"]
    edges = np.arange(reach[0], reach[1] + step / 2, step)
    k = np.where(inside, np.digitize(across, edges) - 1, -1)
    n = len(edges) - 1
    k = np.where(k >= n, -1, k)
    count = np.bincount(k[k >= 0], minlength=n).astype(float)
    total = {}
    with np.errstate(invalid="ignore", divide="ignore"):
        for key, v in m.items():
            if key == "star":
                continue
            v = np.nan_to_num(v[k >= 0])
            if key.endswith("_err"):
                total[key] = np.sqrt(np.bincount(k[k >= 0], v ** 2, n)) / count
            else:
                total[key] = np.bincount(k[k >= 0], v, n) / count
    return _gas(total) | {"across": 0.5 * (edges[1:] + edges[:-1]), "fibres": count}


# --- Checks and statistics ---------------------------------------------------------------------------

def added(inside: np.ndarray) -> dict:
    """The gas behind the summed light of some fibres; those on stars are left out."""
    m = _measured()
    inside = inside & ~m["star"]
    total = {k: (np.array([np.sqrt(np.sum(v[inside] ** 2))]) if k.endswith("_err")
                 else np.array([np.sum(v[inside])])) for k, v in m.items() if k != "star"}
    return {k: float(np.ravel(v)[0]) for k, v in _gas(total).items()} | {
        "fibres": int(inside.sum()), "lines": {k: float(v[0]) for k, v in total.items()}}


def slit(offset: tuple, size: tuple, margin: float = 1.35) -> dict:
    """The gas in a slit (arcsec east/north of the star; width east-west, north-south): all fibres
    that touch it, added up."""
    m = _measured()
    return added((np.abs(m["east"] - offset[0]) < size[0] / 2 + margin)
                 & (np.abs(m["north"] - offset[1]) < size[1] / 2 + margin))


def esteban_slit() -> dict:
    """The gas in the slit of Esteban et al. (2004), and the line strengths there as observed
    (H beta = 100, dust left in): {line: (wavelength, strength)}"""
    import literature as Lit
    q = slit(Lit.ESTEBAN_OFFSET, Lit.ESTEBAN_SIZE)
    raw = q["lines"]
    waves = {k: w[0][0] if isinstance(w, tuple) else w
             for win in WINDOWS.values() for k, w in win[3].items()}
    q["strength"] = {k: (w, 100 * raw[k] / raw["Hb"]) for k, w in waves.items()}
    return q


def whole() -> dict:
    """The whole survey added up, stars included, as a distant observer would see it."""
    m = _measured()
    total = {k: (np.array([np.sqrt(np.nansum(v ** 2))]) if k.endswith("_err")
                 else np.array([np.nansum(v)])) for k, v in m.items() if k != "star"}
    return {k: float(np.ravel(v)[0]) for k, v in _gas(total).items()}


def rings(edges=(0, 15, 30, 45, 60, 80, 100, 130, 170)) -> dict:
    """Medians of the gas in rings around theta1 Ori C, from single fibres (sky faint)."""
    g = physics(2.0)
    r = np.hypot(g["east"], g["north"])
    ok = ~_measured()["star"] & (g["sky"] < SKY_LIMIT)
    return {"edges": np.array(edges, float)} | {
        k: np.array([np.nanmedian(g[k][ok & (r >= lo) & (r < hi)])
                     for lo, hi in zip(edges[:-1], edges[1:])])
        for k in ("T[N II]", "T[O III]", "n[S II]", "c", "[O III]/Hb")}


def structure(key: str = "T[O III]", lags: tuple = (2.0, 4.5), faintest: float = 0.5) -> dict:
    """How much the temperature really varies over the sky. One fibre's reading is mostly noise,
    but noise is not shared by neighbours: the average product of the deviations of two fibres
    ``lags`` arcsec apart keeps only structure larger than that."""
    from scipy.spatial import cKDTree
    m, gas = _measured(), physics(0.0)
    ok = (~m["star"] & np.isfinite(gas[key]) & (gas[key] > 5000) & (gas[key] < 16000)
          & (m["Hb"] > faintest * np.median(m["Hb"])))
    t, w = gas[key][ok], m["Hb"][ok]
    t0 = np.sum(w * t) / np.sum(w)
    d = t / t0 - 1
    tree = cKDTree(np.stack([m["east"][ok], m["north"][ok]], 1))
    i, j = tree.query_pairs(lags[1], output_type="ndarray").T
    far = np.hypot(*(tree.data[i] - tree.data[j]).T) > lags[0]
    i, j = i[far], j[far]
    ww = np.sqrt(w[i] * w[j])
    return {"fibres": int(ok.sum()), "pairs": len(i), "mean": float(t0),
            "t2 one map": float(np.sum(w * d ** 2) / np.sum(w)),
            "t2": float(np.sum(ww * d[i] * d[j]) / np.sum(ww))}
