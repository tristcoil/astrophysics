"""NGC 6720, the Ring Nebula: warm molecules beside hot ionized gas, with JWST and Hubble.

* ``jwst_lines()``  line fluxes from JWST spectra (0.9-28 micron) in one aperture at two places:
                    one on the bright ring, one nearer the centre;
* ``h2_ladder()``   temperature of the molecular hydrogen from its rotational lines;
* ``sulphur()``     temperature of the ionized gas from [S III] 0.91 + 0.95 micron over 18.7;
* ``hubble()``      maps of T[O III], T[N II], density and dust from Hubble filters.
"""

from __future__ import annotations

import sys
import warnings
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import atoms as A  # noqa: E402
import config as C  # noqa: E402
import linefit as L  # noqa: E402
import numpy as np  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.wcs import WCS  # noqa: E402
from scipy import ndimage  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

RING = C.RAW_DIR / "ring"
CENTRAL_STAR = (283.396204, 33.029125)        # J2000 degrees (Gaia)
VELOCITY = -19.0                              # km/s, heliocentric; JWST cubes are barycentric
C_UM = 2.99792458e14                          # speed of light in micron/s

#: Vacuum wavelengths (micron). H2 0-0 S(J): (wavelength, J_upper, E_upper/k in K, A in 1/s).
H2_ROTATION = {
    "S(1)": (17.03483, 3, 1015.1, 4.761e-10), "S(2)": (12.27861, 4, 1681.6, 2.755e-9),
    "S(3)": (9.66491, 5, 2503.7, 9.836e-9), "S(4)": (8.02504, 6, 3474.5, 2.643e-8),
    "S(5)": (6.90951, 7, 4586.1, 5.879e-8), "S(6)": (6.10856, 8, 5829.8, 1.142e-7),
    "S(7)": (5.51116, 9, 7196.7, 2.001e-7), "S(8)": (5.05303, 10, 8677.1, 3.236e-7),
}
IONIC = {
    "[S III] 0.907": 0.90711, "[S III] 0.953": 0.95332, "He I 1.083": 1.08333,
    "Pd 1.005": 1.00521, "Pg 1.094": 1.09411, "[Ar II] 6.99": 6.98527, "[Ar III] 8.99": 8.99138,
    "[S IV] 10.51": 10.5105, "Hu a 12.37": 12.3719, "[Ne II] 12.81": 12.8135,
    "[Cl II] 14.37": 14.3678, "[Ne III] 15.56": 15.5551, "[S III] 18.71": 18.7130,
    "[Ar III] 21.83": 21.8302, "[Ne V] 24.32": 24.3175, "[O IV] 25.89": 25.8903,
    "Pa b 1.282": 1.28216, "Pa a 1.875": 1.87561, "Br g 2.166": 2.16612,
    "H2 1-0 S(1) 2.122": 2.12183, "Br a 4.052": 4.05226, "Pf a 7.46": 7.45986,
}


def cube(position: int, band: str) -> tuple:
    """Wavelength (micron), surface brightness and error (MJy/sr) and the sky coordinates."""
    path = RING / f"pos{position}" / f"{band}.fits"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(path) as h:
            hd = h["SCI"].header
            data, err = h["SCI"].data.astype(float), h["ERR"].data.astype(float)
            wcs = WCS(hd).celestial
    wave = hd["CRVAL3"] + hd["CDELT3"] * (np.arange(hd["NAXIS3"]) + 1 - hd["CRPIX3"])
    bad = ~np.isfinite(data) | (data == 0) & (err == 0)
    return wave, np.where(bad, np.nan, data), np.where(bad, np.nan, err), wcs


@lru_cache(maxsize=None)
def aperture(position: int) -> tuple:
    """Centre (degrees) of the circle covered by every band at this position."""
    band = "g140m-f070lp"
    _, data, _, wcs = cube(position, band)
    y, x = np.nonzero(np.isfinite(data).mean(0) > 0.8)
    ra, dec = wcs.pixel_to_world_values(x.mean(), y.mean())
    return float(ra), float(dec)


def spectrum(position: int, band: str, radius: float = 1.2, centre=None) -> tuple:
    """Mean spectrum (MJy/sr) in a circle of the given radius (arcsec), and its error."""
    wave, data, err, wcs = cube(position, band)
    ra0, dec0 = centre or aperture(position)
    ny, nx = data.shape[1:]
    y, x = np.mgrid[0:ny, 0:nx]
    ra, dec = wcs.pixel_to_world_values(x, y)
    r = np.hypot((ra - ra0) * np.cos(np.radians(dec0)), dec - dec0) * 3600
    inside = (r < radius) & (np.isfinite(data).mean(0) > 0.7)
    n = np.isfinite(data[:, inside]).sum(1)
    n = np.where(n > 0.5 * inside.sum(), n, np.nan)
    return (wave, np.nansum(data[:, inside], 1) / n, np.sqrt(np.nansum(err[:, inside] ** 2, 1)) / n,
            int(inside.sum()))


def line_flux(wave, spec, err, line: float, *, half_kms=400.0, cont_kms=(600.0, 1500.0)) -> tuple:
    """Surface brightness (erg/s/cm2/sr) of a line: the light above a straight continuum."""
    v = (wave / line - 1) * 2.99792458e5 - VELOCITY
    inside, side = np.abs(v) < half_kms, (np.abs(v) > cont_kms[0]) & (np.abs(v) < cont_kms[1])
    ok = np.isfinite(spec)
    if (inside & ok).sum() < 3 or (side & ok).sum() < 6:
        return np.nan, np.nan
    x = v / 1000.0
    keep = side & ok
    for _ in range(4):                                       # neighbouring lines out
        p = np.polyfit(x[keep], spec[keep], 1)
        res = spec - np.polyval(p, x)
        s = 1.4826 * np.median(np.abs(res[keep]))
        keep = side & ok & (np.abs(res) < 3 * s + 1e-30)
    to_cgs = 1e-17 * C_UM / wave ** 2 * np.gradient(wave)    # MJy/sr per channel -> erg/s/cm2/sr
    flux = np.sum((res * to_cgs)[inside & ok])
    return flux, np.sqrt(np.sum((s * to_cgs)[inside & ok] ** 2))


#: Lines that lean on each other in NIRSpec's coarser spectra (resolving power ~1000): fitted
#: together as Gaussians. (low, high) micron and the lines, vacuum wavelengths.
BLENDS = {
    "g140m-f070lp": (((0.9035, 0.9112), ("[S III] 0.907",)),
                     ((0.9475, 0.9600), ("[S III] 0.953", ("P8", 0.95486))),
                     ((1.0005, 1.0100), ("Pd 1.005", ("He II 1.0126", 1.01264))),
                     ((1.0800, 1.0985), ("He I 1.083", "Pg 1.094", ("He I 1.0917", 1.09160)))),
    "g140m-f100lp": (((1.2760, 1.2885), ("Pa b 1.282", ("He I 1.2789", 1.27885))),),
    "g235m-f170lp": (((1.8650, 1.8860), ("Pa a 1.875", ("He I 1.8691", 1.86940))),),
}


def _blend(wave, spec, window, names) -> dict:
    """Gaussian fit of a few neighbouring lines: {name: (flux, error)} in erg/s/cm2/sr."""
    lo, hi = window
    k = (wave > lo) & (wave < hi) & np.isfinite(spec)
    w = wave[k] * 1e4                                        # Angstrom
    f = spec[k] * 1e-17 * C_UM / wave[k] ** 2 * 1e-4         # erg/s/cm2/sr per Angstrom
    lines = {(n if isinstance(n, str) else n[0]): (IONIC[n] if isinstance(n, str) else n[1]) * 1e4
             for n in names}
    r = L.fit(w, f[None], lines, velocity=VELOCITY, sigma=1.1 * (w[1] - w[0]), free=True,
              sigma_range=(0.5 * (w[1] - w[0]), 2.5 * (w[1] - w[0])))
    return {n: (float(r["flux"][n][0]), float(r["err"][n][0])) for n in lines}


#: Lines with a neighbour close by, added up over a narrower range (km/s): H I 11-8 lies 370 km/s
#: beside Humphreys alpha, and MIRI separates them.
NARROW = {"Hu a 12.37": 190.0}


def jwst_lines(position: int, radius: float = 1.2) -> dict:
    """Every line of the lists above, measured in the same circle: (flux, error)."""
    bands = {b: spectrum(position, b, radius) for b in C.MRS_BANDS + C.NIRSPEC_BANDS
             if (RING / f"pos{position}" / f"{b}.fits").exists()}
    out = {}
    wanted = {**{f"H2 {k}": v[0] for k, v in H2_ROTATION.items()}, **IONIC}
    for name, lam in wanted.items():
        best = None
        for band, (wave, spec, err, _) in bands.items():
            if not wave[0] + 0.004 * lam < lam < wave[-1] - 0.004 * lam:
                continue
            if name.startswith("H2 S(") and band not in C.MRS_BANDS:
                continue                       # the whole ladder from one instrument
            f, e = line_flux(wave, spec, err, lam, half_kms=NARROW.get(name, 400.0))
            if np.isfinite(f) and (best is None or e < best[1]):
                best = (f, e)
        if best:
            out[name] = best
    for band, windows in BLENDS.items():
        if band in bands:
            for window, names in windows:
                out.update(_blend(bands[band][0], bands[band][1], window, names))
    return out


def hydrogen_check(lines: dict, t: float, dens: float) -> dict:
    """Observed over expected strength of H I lines relative to Paschen alpha: a test of the
    flux scales of NIRSpec and MIRI against each other."""
    names = {"Pd 1.005": "P7", "Pg 1.094": "P6", "Pa b 1.282": "P5", "Br g 2.166": "Brg",
             "Br a 4.052": "Bra", "Pf a 7.46": "Pfa", "Hu a 12.37": "Hua"}
    ref = lines["Pa a 1.875"][0] / A.hydrogen("P4", t, dens)
    return {n: float(lines[n][0] / A.hydrogen(k, t, dens) / ref) for n, k in names.items()
            if n in lines}


def h2_partition(t: float) -> float:
    """Sum over the rotational states of H2 (rigid rotor with stretching), odd ones weighing 3."""
    j = np.arange(0, 30)
    e = 85.35 * j * (j + 1) - 0.068 * (j * (j + 1)) ** 2
    return float(np.sum((2 * j + 1) * np.where(j % 2, 3, 1) * np.exp(-e / t)))


def h2_ladder(lines: dict) -> dict:
    """Column densities per state against energy, and the temperatures they imply.

    ln(N/g) falls on a straight line of slope -1/T for gas at one temperature. Real gas shows a
    curve, so the sum of two temperatures is fitted (8% per line, the calibration limit). The
    ratio of odd to even states is left free as well: it is 3 for gas that has settled.
    """
    energy, lng, names, odd = [], [], [], []
    for k, (lam, j, e, a) in H2_ROTATION.items():
        f = lines.get(f"H2 {k}", (np.nan, np.nan))[0]
        if not f > 0:
            continue
        g = (2 * j + 1) * (3 if j % 2 else 1)
        n_up = 4 * np.pi * f / (A.H_PLANCK * A.C_LIGHT / (lam * 1e-4) * a)
        energy.append(e)
        lng.append(np.log(n_up / g))
        names.append(k)
        odd.append(j % 2 == 1)
    energy, lng, odd = np.array(energy), np.array(lng), np.array(odd)

    def model(p):
        return np.logaddexp(p[0] - energy / p[1], p[2] - energy / p[3]) + np.where(odd, p[4], 0)

    start = (lng[0] + 2, 600.0, lng[0] - 2, 1700.0, 0.0)
    fit = least_squares(lambda p: (model(p) - lng) / 0.08, start, x_scale=(1, 500, 1, 1500, 0.3),
                        bounds=([0, 150, 0, 900, -1], [70, 1200, 70, 5000, 1]))
    p = fit.x
    cov = np.linalg.pinv(fit.jac.T @ fit.jac)
    warm, hot = np.exp(p[0]) * h2_partition(p[1]), np.exp(p[2]) * h2_partition(p[3])
    return {"line": names, "energy": energy, "ln_n_g": lng, "params": p,
            "T_one": -1 / np.polyfit(energy, lng, 1)[0],
            "T_warm": p[1], "T_warm_err": np.sqrt(cov[1, 1]), "T_hot": p[3],
            "T_hot_err": np.sqrt(cov[3, 3]), "odd/even": 3 * np.exp(p[4]),
            "hot share": hot / (hot + warm), "column": hot + warm,
            "rms": float(np.sqrt(np.mean((model(p) - lng) ** 2)))}


def sulphur(lines: dict, dens: float) -> dict:
    """Temperature from the near-infrared over the mid-infrared [S III] lines.

    The two come from different instruments and are dimmed differently by dust. Both effects
    drop out when each line is measured against a hydrogen line of its own instrument:
    Paschen delta (1.005 micron) and Pfund alpha (7.46 micron), whose ratio theory knows.
    """
    nir = lines["[S III] 0.907"][0] + lines["[S III] 0.953"][0]
    ratio = nir / lines["[S III] 18.71"][0]
    diag = A.diagnostic("T[S III] ir")
    out = {"ratio": ratio, "pair": lines["[S III] 0.953"][0] / lines["[S III] 0.907"][0],
           "T uncorrected": float(diag.temperature(ratio, dens))}
    t = 1e4
    for _ in range(8):
        theory = A.hydrogen("P7", t, dens) / A.hydrogen("Pfa", t, dens)
        fix = float(theory / (lines["Pd 1.005"][0] / lines["Pf a 7.46"][0]))
        t = float(diag.temperature(ratio * fix, dens))
    spread = [float(diag.temperature(ratio * fix * f, dens)) for f in (0.92, 1.08)]
    return {**out, "hydrogen correction": fix, "T": t, "T_err": (spread[1] - spread[0]) / 2}


# --- Hubble: temperature from filter images -----------------------------------------------------

#: Conversion of WFC3 count rates (electrons/s per 0.04" pixel) to photons/s/cm2/sr, in units of
#: 1e-10, and the share of unwanted light r = a + b * (reference filter / this filter): continuum
#: (F547M) or a neighbouring line. O'Dell et al. (2013, AJ 145, 92), their Table 4, calibrated
#: with ground-based spectra of this very nebula.
HST_K = {"FQ437N": 3.75, "F487N": 4.08, "F502N": 3.59, "FQ575N": 4.28, "F656N": 3.79,
         "F658N": 3.95, "FQ672N": 3.86, "FQ674N": 3.00}
HST_R = {"FQ437N": (0.983, 0.040541, "F547M"), "F487N": (1.070, 0.0, "F547M"),
         "F502N": (1.0, 0.0, "F547M"), "FQ575N": (0.970, 0.029512, "F547M"),
         "F656N": (1.003, 0.046488, "F658N"), "F658N": (1.0, 0.0, "F547M"),
         "FQ672N": (1.038, 0.015220, "F547M"), "FQ674N": (1.074, 0.023674, "F547M")}
HST_LINE = {"FQ437N": 4363.2, "F487N": 4861.3, "F502N": 5006.8, "FQ575N": 5754.6,
            "F656N": 6562.8, "F658N": 6583.5, "FQ672N": 6716.4, "FQ674N": 6730.8}
HALF_FIELD = 48.0                             # arcsec

#: A quad filter covers one quarter of the detector. Within about 16" of the neighbouring quarter
#: its image is vignetted, or mixed with the neighbour's light: measured from FQ672N/FQ674N, which
#: falls from 1.37 to 0.33 there. So each one is used only inside these limits, in arcseconds from
#: the star along the detector's two axes (position angles 64.8 and 334.8 degrees).
DETECTOR_PA = 25.2
CLEAN = {"FQ436N": (9.0, -99.0), "FQ437N": (99.0, -21.0), "FQ575N": (99.0, -99.0),
         "FQ672N": (9.0, -99.0), "FQ674N": (9.0, -21.0)}        # x below, y above


def clean(name: str, east, north) -> np.ndarray:
    """True where a filter image shows that filter's light alone, at full strength."""
    if name not in CLEAN:
        return np.ones(np.shape(east), bool)
    a = np.radians(DETECTOR_PA)
    return ((east * np.cos(a) + north * np.sin(a) < CLEAN[name][0])
            & (-east * np.sin(a) + north * np.cos(a) > CLEAN[name][1]))


def sky_mean(name: str, pixel: float, telescope: str = "hst") -> tuple:
    """A filter image averaged into square sky pixels centred on the star: mean and count."""
    n = int(round(2 * HALF_FIELD / pixel))
    total, count = np.zeros(n * n), np.zeros(n * n)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(RING / "images" / f"{telescope}_{name}.fits") as h:
            ext = next(e for e in h if e.data is not None and e.data.ndim == 2)
            wcs, data = WCS(ext.header).celestial, ext.data
    ny, nx = data.shape
    ra0, dec0 = CENTRAL_STAR
    for y0 in range(0, ny, 512):
        block = data[y0:y0 + 512].astype(float)
        y, x = np.mgrid[y0:y0 + block.shape[0], 0:nx]
        ra, dec = wcs.pixel_to_world_values(x, y)
        i = np.floor(((ra - ra0) * np.cos(np.radians(dec0)) * 3600 + HALF_FIELD) / pixel)
        j = np.floor(((dec - dec0) * 3600 + HALF_FIELD) / pixel)
        ok = np.isfinite(block) & (block != 0) & (i >= 0) & (i < n) & (j >= 0) & (j < n)
        k = (j[ok] * n + i[ok]).astype(int)
        total += np.bincount(k, block[ok], n * n)
        count += np.bincount(k, minlength=n * n)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(count > 0.25 * np.median(count[count > 0]), total / count, np.nan)
    return mean.reshape(n, n), count.reshape(n, n)


def hubble(pixel: float = 0.4, force: bool = False) -> dict:
    """Line brightness (erg/s/cm2/sr) in every sky pixel, and what follows from the ratios.

    East is towards larger column numbers here (``east`` and ``north`` give arcseconds).
    """
    path = C.CACHE_DIR / f"ring_hst_{pixel:g}.npz"
    if path.exists() and not force:
        with np.load(path) as z:
            return {k: z[k] for k in z.files}
    rate = {f: sky_mean(f, pixel)[0] for f in (*HST_K, "F547M")}
    out = {}
    grid = (np.arange(rate["F547M"].shape[0]) + 0.5) * pixel - HALF_FIELD
    out["east"], out["north"] = np.meshgrid(grid, grid)
    for f, k in HST_K.items():
        a, b, other = HST_R[f]
        with np.errstate(invalid="ignore", divide="ignore"):
            photons = rate[f] / (k * 1e-10) / (a + b * rate[other] / rate[f])
        photons = np.where(clean(f, out["east"], out["north"]), photons, np.nan)
        out[f] = photons * A.H_PLANCK * A.C_LIGHT / (HST_LINE[f] * 1e-8)
    out["continuum"] = rate["F547M"]
    out.update(hubble_gas(out))
    np.savez_compressed(path, **{k: np.asarray(v, "f4") for k, v in out.items()})
    return out


def hubble_gas(m: dict) -> dict:
    """Dust, density and the two temperatures from the calibrated line brightnesses."""
    theory = float(A.hydrogen("Ha", 1e4, 450.0) / A.hydrogen("Hb", 1e4, 450.0))
    c = A.c_hbeta(m["F656N"] / m["F487N"], theory, 3.1)
    level = np.where(np.isfinite(c), c, np.nanmedian(c))
    clean = lambda f: m[f] * 10.0 ** (level * (1 + A.reddening(HST_LINE[f], 3.1)))  # noqa: E731
    dens = A.diagnostic("n[S II]").density(m["FQ674N"] / m["FQ672N"], 1e4)
    use = np.where(np.isfinite(dens), np.clip(dens, 100, 2000), 450.0)
    o3 = clean("FQ437N") / (clean("F502N") * (1 + 1 / 2.98))
    n2 = clean("FQ575N") / (clean("F658N") * (1 + 1 / 2.94))
    return {"c": c, "n[S II]": dens, "T[O III]": A.diagnostic("T[O III]").temperature(o3, use),
            "T[N II]": A.diagnostic("T[N II]").temperature(n2, use)}


def usable(m: dict) -> np.ndarray:
    """Pixels without a star, and not on the central one."""
    from scipy.ndimage import median_filter
    cont = np.where(np.isfinite(m["continuum"]), m["continuum"], np.nanmedian(m["continuum"]))
    return (cont < 1.5 * median_filter(cont, 9)) & (np.hypot(m["east"], m["north"]) > 1.2)


def odell(r) -> np.ndarray:
    """T[O III] against distance from the star, as fitted by O'Dell et al. (2013), their eq. 1."""
    import literature as Lit
    o = Lit.ODELL
    return (0.5 * (o["T_in"] + o["T_out"])
            + 0.5 * (o["T_out"] - o["T_in"]) * np.tanh((np.asarray(r) - o["R0"]) / o["dR"]))


def rings(edges=(2, 5, 8, 11, 14, 17, 20, 23, 26, 29, 32, 36)) -> dict:
    """Medians and 16-84% ranges of the Hubble maps in rings around the star."""
    m = hubble()
    r, ok = np.hypot(m["east"], m["north"]), usable(m)
    out = {"r": 0.5 * (np.array(edges[1:]) + np.array(edges[:-1]))}
    for key in ("T[O III]", "T[N II]", "n[S II]", "c"):
        out[key] = np.array([np.nanpercentile(m[key][ok & (r >= a) & (r < b)], [50, 16, 84])
                             for a, b in zip(edges[:-1], edges[1:])]).T
    return out


def box(m: dict, width: float, height: float, angle: float) -> np.ndarray:
    """Pixels inside a rectangle on the star; ``angle`` = position angle of its long side."""
    a = np.radians(angle)
    along = m["east"] * np.sin(a) + m["north"] * np.cos(a)
    across = -m["east"] * np.cos(a) + m["north"] * np.sin(a)
    return (np.abs(along) < width / 2) & (np.abs(across) < height / 2)


# --- Is there temperature structure on small scales? -------------------------------------------------

def exposure(name: str, file: str, pixel: float) -> np.ndarray:
    """One single Hubble exposure averaged into the same sky pixels as ``sky_mean`` (electrons/s
    per detector pixel), cosmic rays and bad pixels left out."""
    n = int(round(2 * HALF_FIELD / pixel))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(RING / "single" / f"{name}_{file}.fits") as h:
            sci = next(e for e in h if e.name == "SCI")
            flag = next(e for e in h if e.name == "DQ").data
            head = sci.header.copy()
            for key in list(head):                       # refinements that need other extensions
                if key.startswith(("CPDIS", "DP1", "DP2", "CQDIS", "D2IM", "AXISCORR")):
                    del head[key]
            wcs, data = WCS(head).celestial, sci.data.astype(float)
            seconds = h[0].header["EXPTIME"]
    y, x = np.mgrid[0:data.shape[0], 0:data.shape[1]]
    ra, dec = wcs.all_pix2world(x.ravel(), y.ravel(), 0)
    ra0, dec0 = CENTRAL_STAR
    i = np.floor(((ra - ra0) * np.cos(np.radians(dec0)) * 3600 + HALF_FIELD) / pixel)
    j = np.floor(((dec - dec0) * 3600 + HALF_FIELD) / pixel)
    ok = (flag.ravel() == 0) & (i >= 0) & (i < n) & (j >= 0) & (j < n)
    k = (j[ok] * n + i[ok]).astype(int)
    total = np.bincount(k, data.ravel()[ok] / seconds, n * n)
    count = np.bincount(k, minlength=n * n)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(count > 0.4 * np.median(count[count > 0]), total / count, np.nan)
    return mean.reshape(n, n)


def _rebin(image: np.ndarray, factor: int) -> np.ndarray:
    """Sums over ``factor`` x ``factor`` pixels."""
    n = image.shape[0] // factor
    return image[:n * factor, :n * factor].reshape(n, factor, n, factor).sum((1, 3))


def h_gamma_share(zone=(4.0, 28.0)) -> tuple:
    """How FQ436N splits into [O III] 4363, H-gamma and starlight-like continuum.

    Fitted over 0.4 arcsec pixels: rate(FQ436N) = a x line(FQ437N) + h x rate(F487N) + c x
    rate(F547M), outliers left out step by step. Returns (a, h, c, share of 4363 in the filter).
    """
    rate = {f: sky_mean(f, 0.4)[0] for f in ("FQ436N", "FQ437N", "F487N", "F547M")}
    grid = (np.arange(rate["F487N"].shape[0]) + 0.5) * 0.4 - HALF_FIELD
    east, north = np.meshgrid(grid, grid)
    r = np.hypot(east, north)
    k, b, _ = HST_R["FQ437N"]
    line = (rate["FQ437N"] - b * rate["F547M"]) / k
    ok = ((r > zone[0]) & (r < zone[1]) & clean("FQ436N", east, north)
          & clean("FQ437N", east, north) & np.isfinite(rate["FQ436N"]) & np.isfinite(line))
    x = np.c_[line[ok], rate["F487N"][ok], rate["F547M"][ok]]
    y = rate["FQ436N"][ok]
    w = 1 / np.sqrt(np.maximum(rate["F487N"][ok], 1e-3))
    use = np.ones(y.size, bool)
    for _ in range(8):
        fit = np.linalg.lstsq(x[use] * w[use, None], y[use] * w[use], rcond=None)[0]
        off = (y - x @ fit) * w
        use = np.abs(off - np.median(off[use])) < 3.5 * 1.4826 * np.median(np.abs(off[use]))
    return (*(float(v) for v in fit), float(np.median(fit[0] * line[ok][use] / y[use])))


FINE = 0.08                                   # arcsec: two detector pixels


@lru_cache(maxsize=1)
def _fine(name: str, outer: float) -> dict:
    """The faint line in every single exposure (and in FQ436N), on one grid of 0.08" sky pixels."""
    from scipy.ndimage import gaussian_filter
    strong = {"FQ437N": "F502N", "FQ575N": "F658N"}[name]
    a, b, other = HST_R[name]
    rate = {f: sky_mean(f, FINE)[0] for f in (strong, other, "F487N", "F656N")}
    grid = (np.arange(rate[strong].shape[0]) + 0.5) * FINE - HALF_FIELD
    east, north = np.meshgrid(grid, grid)
    r = np.hypot(east, north)
    ok = (r > 4) & (r < outer) & clean(name, east, north)
    counts = [exposure(name, file, FINE) for file in C.HST_SINGLE[name][0]]
    faint = [(s - b * rate[other]) / a for s in counts]
    if name == "FQ437N":
        k, h, c, _ = h_gamma_share()
        rate["FQ436N"] = sky_mean("FQ436N", FINE)[0]
        faint.append((rate["FQ436N"] - h * rate["F487N"] - c * rate["F547M"]) / k)
        ok &= clean("FQ436N", east, north)
    for q in (*faint, *rate.values()):
        ok &= np.isfinite(q)
    soft = lambda q, w, size: (gaussian_filter(np.where(ok, q * w, 0.0), size / FINE)  # noqa: E731
                               / np.maximum(gaussian_filter(np.where(ok, w, 0.0), size / FINE),
                                            1e-12))
    ok &= soft(rate[strong], 1.0, 1.0) > 0.25 * np.percentile(rate[strong][ok], 98)
    level = soft(rate[other], 1.0, 1.0)
    ok &= np.abs(rate[other] - level) < 0.5 * level                            # stars
    # the dust of every spot, relative to its surroundings, from H-alpha over H-beta
    balmer = rate["F656N"] / np.maximum(rate["F487N"], 1e-9)
    dust = np.clip(balmer / soft(balmer, 1.0, 3.0), 0.7, 1.4)
    power = ((A.reddening(HST_LINE[name], 3.1) - A.reddening(HST_LINE[strong], 3.1))
             / (0.0 - A.reddening(HST_LINE["F656N"], 3.1)))
    return {"faint": faint, "strong": rate[strong], "ok": ok, "total": np.mean(counts, axis=0),
            "dust": dust ** power}


def small_scales(name: str = "FQ437N", *, outer=None, inject=None, shift=(0, 0),
                 dust=False) -> dict:
    """The spread of temperature over the sky at several scales, with and without the noise.

    ``name``: FQ437N ([O III] 4363) or FQ575N ([N II] 5755). Everything smooth (a blur of 3
    arcsec) is taken out first. Three estimates of t^2 are made from the same pixels of sky:

    * "with noise": the ordinary spread of the map made from all exposures;
    * "same pixels": the average product of the deviations in two different exposures. Photon and
      read-out noise drop out, but the telescope did not move between the exposures, so anything
      that is wrong with a detector pixel stays in;
    * "other pixels" (4363 only): the product of FQ437N with FQ436N, which saw the same sky with
      another part of the detector in another visit. Only the sky is common to both.

    "rise" is the difference between the smallest scale and 0.64 arcsec, with its own error.
    For tests: change the ``outer`` radius (28 arcsec for oxygen, 34 for nitrogen), ``inject`` a
    map of relative temperature changes, ``shift`` FQ436N by whole pixels, or take out the
    ``dust`` seen in H-alpha/H-beta.
    """
    from scipy.ndimage import gaussian_filter
    plain = outer is None and inject is None and shift == (0, 0) and not dust
    path = C.CACHE_DIR / f"ring_small_{name}.npz"
    if plain and path.exists():
        with np.load(path) as z:
            return {k: z[k] for k in z.files}
    m = _fine(name, outer or {"FQ437N": 28.0, "FQ575N": 34.0}[name])
    diag = {"FQ437N": "T[O III]", "FQ575N": "T[N II]"}[name]
    slope = float(A.diagnostic(diag).slope(9800.0, 450.0))
    strong, ok, faint = m["strong"], m["ok"], list(m["faint"])
    if inject is not None:
        smooth = gaussian_filter(np.where(ok, np.mean(faint, axis=0), 0.0), 3 / FINE) \
            / np.maximum(gaussian_filter(np.where(ok, strong, 0.0), 3 / FINE), 1e-12)
        faint = [q + smooth * strong * slope * inject for q in faint]
    if shift != (0, 0):
        faint[-1] = np.roll(faint[-1], shift, (0, 1))
        ok = ok & np.roll(ok, shift, (0, 1))
    if dust:
        faint = [q * m["dust"] for q in faint]

    def background(q, good):                      # brightness-weighted mean ratio, 3" blur
        w = gaussian_filter(np.where(good, strong, 0.0), 3 / FINE)
        return gaussian_filter(np.where(good, q, 0.0), 3 / FINE) / np.maximum(w, 1e-12)

    for _ in range(3):                            # leave out what cosmic rays did
        smooth = [background(q, ok) for q in faint]
        off = [q - s * strong for q, s in zip(faint, smooth)]
        ok = ok & np.logical_and.reduce(
            [np.abs(d) < 5 * 1.4826 * np.median(np.abs(d[ok])) for d in off])
    n_same = len(C.HST_SINGLE[name][0])
    keys = ["with noise", "same pixels"] + (["other pixels"] if name == "FQ437N" else [])
    factors, side = (1, 2, 4, 8, 16, 32), 12                  # blocks of 8" x 8" for the errors
    value, left = {k: [] for k in keys}, {k: [] for k in keys}
    for f in factors:
        good = _rebin(ok.astype(float), f)
        light = _rebin(np.where(ok, strong, 0.0), f)
        use = good > 0.5 * f * f
        w = light[use] / light[use].sum()
        dev = []
        for q, s in zip(faint, smooth):
            expected = _rebin(np.where(ok, s * strong, 0.0), f)[use]
            d = (_rebin(np.where(ok, q, 0.0), f)[use] / expected - 1) / slope
            dev.append(d - np.sum(w * d))
        mean = np.mean(dev[:n_same], axis=0)
        products = {"with noise": mean ** 2, "other pixels": mean * dev[-1],
                    "same pixels": np.mean([dev[i] * dev[j] for i in range(n_same)
                                            for j in range(i)], axis=0)}
        ny, nx = np.nonzero(use)
        block = ((ny + 0.5) * f * FINE // 8).astype(int) * side \
            + ((nx + 0.5) * f * FINE // 8).astype(int)
        share = np.bincount(block, w, side * side)
        for k in keys:
            part = np.bincount(block, w * products[k], side * side)
            value[k].append(part.sum())
            left[k].append((part.sum() - part) / (share.sum() - share))
    out = {"scale": np.array(factors) * FINE}
    n = int((np.bincount(block, minlength=side * side) > 0).sum())
    error = lambda q: np.sqrt((n - 1) / n * np.sum((q - q[share > 0].mean()) ** 2  # noqa: E731
                                                    * (share > 0)))
    for k in keys:
        out[k] = np.array(value[k])
        out[k + " err"] = np.array([error(q) for q in left[k]])
        out[k + " rise"] = np.array([value[k][0] - value[k][3], error(left[k][0] - left[k][3])])
    # what the noise should be at the smallest scale (2 x 2 detector pixels), from the electrons
    # collected: photons alone, and with the read-out noise of 3.1 electrons per exposure
    seconds = {"FQ437N": 880.0, "FQ575N": 660.0}[name] * n_same
    line = np.mean(smooth[:n_same], axis=0)[ok] * strong[ok] * seconds
    every = gaussian_filter(np.where(ok, m["total"], 0.0), 3 / FINE)[ok] \
        / gaussian_filter(ok.astype(float), 3 / FINE)[ok] * seconds
    w = strong[ok] / strong[ok].sum()
    out["area"] = np.array(ok.sum() * FINE ** 2)
    out["electrons"] = np.array([np.sum(w * line), np.sum(w * every)])
    out["photon noise"] = np.array(np.sum(w * every / line ** 2) / slope ** 2 / 4)
    out["photon and read-out noise"] = np.array(
        np.sum(w * (every + n_same * 3.1 ** 2) / line ** 2) / slope ** 2 / 4)
    if plain:
        out["first look"], out["second look"] = [
            np.where(ok, q / np.maximum(s * strong, 1e-12) - 1, np.nan).astype("f4") / slope
            for q, s in ((np.mean(faint[:n_same], axis=0), np.mean(smooth[:n_same], axis=0)),
                         (faint[-1], smooth[-1]))]
        out["strong"] = np.where(ok, strong, np.nan).astype("f4")
        np.savez_compressed(path, **out)
    return out


def agreement() -> dict:
    """How well two looks at the same sky agree (weighted correlation, 1 = perfectly) when both are
    averaged over patches of growing size. The looks used different parts of the detector."""
    q = small_scales()
    a, b, w = q["first look"], q["second look"], np.nan_to_num(q["strong"])
    ok, out = np.isfinite(a) & np.isfinite(b), []
    for f in (1, 2, 4, 8, 16, 32):
        light = _rebin(np.where(ok, w, 0.0), f)
        use = _rebin(ok.astype(float), f) > 0.5 * f * f
        x, y = (_rebin(np.where(ok, v * w, 0.0), f)[use] / light[use] for v in (a, b))
        mean = lambda v: np.average(v, weights=light[use])                      # noqa: E731, B023
        x, y = x - mean(x), y - mean(y)
        out.append(float(mean(x * y) / np.sqrt(mean(x * x) * mean(y * y))))
    return {"scale": q["scale"], "correlation": np.array(out)}


def published_texture(seed: int = 5) -> np.ndarray:
    """A made-up map of relative temperature changes whose spread falls with scale as in O'Dell et
    al. (2013): patches of 1, 2, 4 and 8 fine pixels, each drawn at random."""
    import literature as Lit
    spread = 1e-3 * np.array([t2 for _, t2 in Lit.ODELL_FINE[:4]]) - 1e-3 * Lit.ODELL_FINE[-1][1]
    sizes = np.array([1, 2, 4, 8])
    # seen in bins of size b, patches of size p <= b average down by (p/b)^2
    share = np.minimum(1.0, sizes[None, :] / sizes[:, None]) ** 2
    variance = np.clip(np.linalg.solve(share, spread), 0, None)
    rng, n = np.random.default_rng(seed), int(round(2 * HALF_FIELD / FINE))
    field = np.zeros((n, n))
    for size, v in zip(sizes, variance):
        patch = rng.normal(size=(n // size + 1, n // size + 1)) * np.sqrt(v)
        field += np.kron(patch, np.ones((size, size)))[:n, :n]
    return field


def small_checks(force: bool = False) -> dict:
    """Would ``small_scales`` have seen the published structure, and is it the sky it sees? Values
    and errors: the "rise" with a made-up texture added; the plain signal, and the signal with the
    second look moved by 2 pixels (0.16"); the rise with dust taken out and with the rim included."""
    path = C.CACHE_DIR / "ring_small_checks.npz"
    if path.exists() and not force:
        with np.load(path) as z:
            return {k: z[k] for k in z.files}
    key = "other pixels"
    first = lambda q: np.array([q[key][0], q[key + " err"][0]])                 # noqa: E731
    plain = small_scales()
    out = {"plain rise": plain[key + " rise"], "plain": first(plain),
           "injected": small_scales(inject=published_texture())[key + " rise"],
           "shifted": first(small_scales(shift=(2, 0))),
           "without dust": small_scales(dust=True)[key + " rise"],
           "with the rim": small_scales(outer=34.0)[key + " rise"]}
    np.savez_compressed(path, **out)
    return out


# --- JWST images: the knots of molecular hydrogen --------------------------------------------------

def cutout(name: str, half: float = 48.0) -> tuple:
    """Part of a JWST image around the star: data (MJy/sr), arcsec east and north, pixel scale."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(RING / "images" / f"jwst_{name}.fits") as h:
            ext = next(e for e in h if e.data is not None and e.data.ndim == 2)
            wcs, data = WCS(ext.header).celestial, ext.data
            scale = float(np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix)))) * 3600
            x0, y0 = wcs.world_to_pixel_values(*CENTRAL_STAR)
            r = int(half * 1.5 / scale)
            a, b = max(int(y0) - r, 0), max(int(x0) - r, 0)
            img = np.asarray(data[a:int(y0) + r, b:int(x0) + r], float)
    y, x = np.mgrid[0:img.shape[0], 0:img.shape[1]]
    ra, dec = wcs.pixel_to_world_values(x + b, y + a)
    east = (ra - CENTRAL_STAR[0]) * np.cos(np.radians(CENTRAL_STAR[1])) * 3600
    return np.where(img == 0, np.nan, img), east, (dec - CENTRAL_STAR[1]) * 3600, scale


#: What each filter was chosen for here. How much of its light that is: ``filter_light``.
LAYERS = {"F1000W": "S$^{3+}$ (10.5 µm)", "F1500W": "Ne$^{++}$ (15.6 µm)", "F212N": "H$_2$ (2.12 µm)",
          "F1130W": "dust and PAH (11.3 µm)"}
#: Wavelengths at which each filter passes half its light (micron; JWST User Documentation), and the
#: spectra and line that show how pure its picture is. PAH is a broad band, not a line.
FILTERS = {"F1000W": (9.023, 10.891, "ch2-long", "[S IV] 10.51"),
           "F1500W": (13.527, 16.640, "ch3-long", "[Ne III] 15.56"),
           "F212N": (2.109, 2.134, "g235m-f170lp", "H2 1-0 S(1) 2.122"),
           "F1130W": (10.953, 11.667, "ch2-long", None)}
WEDGE = (343.0, 12.0)                     #: position angle and half width of the cut, degrees


def _soot(wave, spec) -> float:
    """Light of the PAH band at 11.3 micron above a straight line under it (erg/s/cm2/sr), without
    the narrow lines that stand in it."""
    near = (wave > 10.85) & (wave < 11.70) & np.isfinite(spec)
    under = near & ((wave < 11.02) | (wave > 11.62))
    band = near & ~under
    level = np.polyval(np.polyfit(wave[under], spec[under], 1), wave)
    above = spec - level
    narrow = np.abs(above - ndimage.median_filter(np.where(near, above, 0.0), 41)) > 6.0
    above = np.interp(wave, wave[band & ~narrow], above[band & ~narrow])
    return float(np.sum((above * 1e-17 * C_UM / wave ** 2 * np.gradient(wave))[band]))


def filter_light(position: int) -> dict:
    """How much of the nebula's light in each filter comes from the ion or molecule for which the
    picture is used here. All of it is measured on the spectra at this position, with the glow of
    the sky taken from the picture, beyond the Ring."""
    ra, dec = aperture(position)
    pa = np.arctan2((ra - CENTRAL_STAR[0]) * np.cos(np.radians(CENTRAL_STAR[1])),
                    dec - CENTRAL_STAR[1])
    bands = [p.stem for p in sorted((RING / f"pos{position}").glob("*.fits"))]
    out = {}
    for name, (low, high, band, line) in FILTERS.items():
        grid = np.linspace(low, high, 4000)
        seen = []
        for b in bands:
            wave, spec, _, _ = spectrum(position, b)
            ok = np.isfinite(spec)
            if ok.sum() > 10 and wave[ok].min() < high and wave[ok].max() > low:
                seen.append(np.interp(grid, wave[ok], spec[ok], left=np.nan, right=np.nan))
        everything = np.average(np.nanmean(seen, 0), weights=grid ** -2.0)
        image, east, north, _ = cutout(name)
        off = np.angle(np.exp(1j * (np.arctan2(east, north) - pa)))
        r = np.hypot(east, north)
        sky = np.nanmedian(image[(np.abs(off) < 0.2) & (r > 42) & (r < 47)])
        wave, spec, err, _ = spectrum(position, band)
        light = line_flux(wave, spec, err, IONIC[line])[0] if line else _soot(wave, spec)
        out[name] = float(light / (C_UM / low - C_UM / high) * 1e17 / (everything - sky))
    return out


def layers(pixel: float = 0.3) -> dict:
    """JWST images on a common sky grid, and their brightness along a wedge from the star."""
    maps = {k: sky_mean(k, pixel, "jwst")[0] for k in LAYERS}
    n = next(iter(maps.values())).shape[0]
    grid = (np.arange(n) + 0.5) * pixel - HALF_FIELD
    east, north = np.meshgrid(grid, grid)
    r, pa = np.hypot(east, north), np.degrees(np.arctan2(east, north)) % 360
    wedge = np.abs((pa - WEDGE[0] + 180) % 360 - 180) < WEDGE[1]
    edges = np.arange(3.0, 47.0, 0.75)
    out = {"maps": maps, "east": east, "north": north, "r": 0.5 * (edges[1:] + edges[:-1])}
    for k, m in maps.items():
        q = np.array([np.nanmedian(m[wedge & (r >= lo) & (r < hi)])
                      for lo, hi in zip(edges[:-1], edges[1:])])
        q = q - np.median(q[-6:])                                 # sky from beyond the ring
        out[k] = q / np.nanmax(q)
    return out


def _texture(image, width: float) -> np.ndarray:
    """The image minus everything smooth: blurred by ``width`` pixels, less four times that."""
    from scipy.ndimage import gaussian_filter
    good = np.isfinite(image)
    filled, share = np.where(good, image, 0.0), good.astype(float)
    blur = lambda w: gaussian_filter(filled, w) / np.maximum(gaussian_filter(share, w), 1e-3)  # noqa: E731
    return blur(width) - blur(4 * width)


def _tops(texture, width: float, mask) -> tuple:
    """Pixels higher than every neighbour within 1.5 widths."""
    from scipy.ndimage import maximum_filter
    size = 2 * int(np.ceil(1.5 * width)) + 1
    return np.nonzero((texture == maximum_filter(texture, size=size)) & mask)


def knot_test(width: float = 1.5, force: bool = False) -> dict:
    """Count bright knots of H2 (F212N), and ask what the count means.

    Three controls: the same count on the image upside down (dips), on an image with the same
    texture but scrambled phases, and in the empty cavity around the star (noise). Foreground
    stars, found as points that are as bright at 3.0 micron as at 2.12, are masked.
    """
    path = C.CACHE_DIR / "ring_knots.npz"
    if path.exists() and not force:
        with np.load(path) as z:
            return {k: z[k] for k in z.files}
    from scipy.ndimage import binary_dilation, gaussian_filter
    image, east, north, scale = cutout("F212N", 40.0)
    r, good = np.hypot(east, north), np.isfinite(image)
    filled = np.where(good, image, 0.0)
    smooth = gaussian_filter(filled, 1 / scale) / np.maximum(gaussian_filter(good * 1.0, 1 / scale),
                                                             1e-3)
    level = np.median(smooth[(r < 4) & good])
    # stars: compact sources in the 3.0 micron image
    other, e2, n2, s2 = cutout("F300M", 40.0)
    t2 = _texture(other, 1.0)
    y2, x2 = _tops(t2, 1.5, np.isfinite(other) & (t2 > 25 * 1.4826 * np.nanmedian(np.abs(t2))))
    star = np.zeros_like(good)
    e0, n0 = east[0, 0], north[0, 0]
    col = np.round((e2[y2, x2] - e0) / ((east[0, -1] - e0) / (east.shape[1] - 1))
                   ).astype(int) if abs(east[-1, 0] - e0) < 0.5 else None
    if col is None:                                               # image not aligned with north
        from scipy.spatial import cKDTree
        step = 4
        tree = cKDTree(np.stack([east[::step, ::step].ravel(), north[::step, ::step].ravel()], 1))
        _, k = tree.query(np.stack([e2[y2, x2], n2[y2, x2]], 1))
        row, col = np.unravel_index(k, east[::step, ::step].shape)
        row, col = row * step, col * step
    else:
        row = np.round((n2[y2, x2] - n0) / ((north[-1, 0] - n0) / (north.shape[0] - 1))).astype(int)
    keep = (row >= 0) & (row < star.shape[0]) & (col >= 0) & (col < star.shape[1])
    star[row[keep], col[keep]] = True
    star = binary_dilation(star, iterations=int(0.45 / scale))
    ring = (smooth - level > 3) & good & (r < 52) & ~star
    texture = _texture(image, width)
    cavity = (r < 8) & good & ~star
    noise = 1.4826 * np.median(np.abs(texture[cavity] - np.median(texture[cavity])))
    # the same texture with scrambled phases, dressed in the same large-scale contrast
    local = np.sqrt(gaussian_filter(np.where(ring, texture ** 2, 0.0), 1 / scale)
                    / np.maximum(gaussian_filter(ring * 1.0, 1 / scale), 1e-2))
    flat = np.where(ring, texture / np.maximum(local, 1e-9), 0.0)
    rng = np.random.default_rng(6720)
    phase = np.fft.rfft2(rng.standard_normal(flat.shape))
    fake = np.fft.irfft2(np.abs(np.fft.rfft2(flat)) * phase / np.abs(phase), s=flat.shape)
    fake *= np.std(flat[ring]) / np.std(fake[ring]) * local
    sigma = np.array([3.0, 4, 5, 6, 7, 8, 10, 12, 15])
    count = lambda q, where: np.array([(q[_tops(q, width, where)] > s * noise).sum()   # noqa: E731
                                       for s in sigma])
    y, x = _tops(texture, width, ring)
    height = texture[y, x] / noise
    out = {"threshold": sigma, "peaks": count(texture, ring), "dips": count(-texture, ring),
           "scrambled": count(fake, ring), "noise": count(texture, cavity) * ring.sum() / cavity.sum(),
           "area": ring.sum() * scale ** 2, "scale": scale, "stars": keep.sum(),
           "skewness": np.mean(flat[ring] ** 3) / np.mean(flat[ring] ** 2) ** 1.5,
           "east": east[y, x][height > 3], "north": north[y, x][height > 3],
           "height": height[height > 3]}
    np.savez_compressed(path, **out)
    return out
