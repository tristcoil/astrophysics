"""Spectra: wavelengths, line lists, readers, equivalent widths and the 4000 A break.

Every spectrum in this project lives on SDSS's logarithmic wavelength grid,
log10(lambda) in steps of 0.0001. On such a grid a redshift is a plain shift: 1 pixel is
c ln(10) 10^-4 = 69.0 km/s everywhere, whatever the wavelength. SDSS and MaStar both give
vacuum wavelengths in the frame of the solar system's barycentre or the Sun
(heliocentric); laboratory wavelengths in books are usually quoted in air.
"""

from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402

C_KMS = 299_792.458
DLOG = 1e-4                                #: grid step in log10(lambda)
PIX_KMS = C_KMS * np.log(10.0) * DLOG      #: 69.03 km/s


# --- Air and vacuum ------------------------------------------------------------------------

def air_to_vacuum(wave_air):
    """Vacuum wavelength from the wavelength in standard air (Morton 1991, eq. 3 / IAU)."""
    w = np.asarray(wave_air, float)
    vac = w.copy()
    for _ in range(3):                     # n is defined at the vacuum wavelength: iterate
        s2 = (1e4 / vac) ** 2
        n = 1 + 6.4328e-5 + 2.94981e-2 / (146 - s2) + 2.5540e-4 / (41 - s2)
        vac = np.where(w > 2000, w * n, w)
    return vac


#: Emission lines, vacuum wavelengths in Angstrom (NIST; the values SDSS's pipelines use).
EMISSION = {
    "Lya": 1215.67, "N V": 1240.14, "Si IV": 1396.76, "C IV": 1549.06, "He II 1640": 1640.42,
    "C III]": 1908.73, "Mg II": 2798.75,
    "[O II] 3726": 3727.092, "[O II] 3729": 3729.875, "[Ne III] 3869": 3869.86,
    "Hdelta": 4102.892, "Hgamma": 4341.684, "[O III] 4363": 4364.435, "He II 4686": 4687.02,
    "Hbeta": 4862.683, "[O III] 4959": 4960.295, "[O III] 5007": 5008.240,
    "He I 5876": 5877.249, "[O I] 6300": 6302.046, "[O I] 6364": 6365.536,
    "[N II] 6548": 6549.859, "Halpha": 6564.614, "[N II] 6584": 6585.268,
    "[S II] 6717": 6718.294, "[S II] 6731": 6732.674,
}


# --- Line strengths --------------------------------------------------------------------------
#
# Equivalent width (EW): the width, in Angstrom, of a completely black strip that would
# remove as much light as the line does. Positive = absorption. The continuum is a straight
# line between two side bands, as in the Lick system. All windows are VACUUM wavelengths.

def _vac(*pairs):
    return tuple(tuple(float(air_to_vacuum(v)) for v in p) for p in pairs)


#: name: (blue side band, line window, red side band).
#: Balmer lines: windows wide enough for the pressure-broadened wings of A stars, which
#: reach +-35 A at Hbeta; side bands sit just outside them. He II, He I and Mg II windows are
#: narrow because their neighbours are close. Mg b and Na D are the Lick bands (Trager 1998).
INDEX_AIR = {
    "Hbeta":   ((4785.0, 4805.0), (4826.0, 4896.0), (4937.0, 4957.0)),
    "Hgamma":  ((4243.0, 4263.0), (4306.0, 4374.0), (4405.0, 4425.0)),
    "Hdelta":  ((4030.0, 4050.0), (4068.0, 4136.0), (4150.0, 4170.0)),
    "Halpha":  ((6490.0, 6515.0), (6533.0, 6593.0), (6605.0, 6630.0)),
    "Ca II K": ((3905.0, 3922.0), (3924.0, 3944.0), (3944.0, 3954.0)),
    "He I 4471": ((4445.0, 4460.0), (4463.0, 4477.5), (4490.0, 4505.0)),
    "He II 4686": ((4658.0, 4672.0), (4678.0, 4694.0), (4726.0, 4742.0)),
    "He II 4542": ((4522.0, 4532.0), (4534.0, 4549.0), (4590.0, 4605.0)),
    "Mg II 4481": ((4445.0, 4460.0), (4477.5, 4486.0), (4490.0, 4505.0)),
    "Mg b":    ((5117.625, 5142.625), (5160.125, 5192.625), (5191.375, 5206.375)),
    "Na D":    ((5860.625, 5875.625), (5876.875, 5909.375), (5922.125, 5948.125)),
    "Ca I 4227": ((4205.0, 4216.0), (4221.0, 4233.0), (4242.0, 4252.0)),
    "Fe 5270": ((5233.150, 5248.150), (5245.650, 5285.650), (5285.650, 5318.150)),
    "Fe 5335": ((5304.625, 5317.375), (5312.125, 5352.125), (5353.375, 5363.375)),
}
INDEX = {k: _vac(*v) for k, v in INDEX_AIR.items()}

#: TiO5 of Reid, Hawley & Gizis (1995): the flux at 7126-7135 A, inside a titanium-oxide band,
#: over the flux at 7042-7046 A, just before the band begins. 1 means no band.
TIO5 = _vac((7042.0, 7046.0), (7126.0, 7135.0))
#: 4000 A break, the narrow definition of Balogh et al. (1999).
D4000N = _vac((3850.0, 3950.0), (4000.0, 4100.0))


def band_weights(loglam, lo: float, hi: float):
    """Fraction of each log-lambda pixel that lies inside [lo, hi] times its width in A."""
    edges = 10.0 ** (loglam[0] + DLOG * (np.arange(len(loglam) + 1) - 0.5))
    left, right = edges[:-1], edges[1:]
    return np.clip(np.minimum(right, hi) - np.maximum(left, lo), 0.0, None)


@lru_cache(maxsize=None)
def _index_weights(name: str, l0: float, n: int):
    loglam = l0 + DLOG * np.arange(n)
    return tuple(band_weights(loglam, *w) for w in INDEX[name])


def equivalent_width(loglam, flux, name: str, ivar=None):
    """Pseudo-equivalent width of an index in A (positive = absorption), for rest-frame flux.

    ``flux`` may be one spectrum or a stack (n, npix). Returns (EW, sigma) with ``ivar``,
    else EW alone. NaN where a band is not covered.
    """
    f = np.atleast_2d(flux)
    lam = 10.0 ** np.asarray(loglam)
    wb, wl, wr = _index_weights(name, float(loglam[0]), f.shape[1])
    lo, hi = 10.0 ** (loglam[0] - DLOG / 2), 10.0 ** (loglam[-1] + DLOG / 2)
    (b0, b1), _, (r0, r1) = INDEX[name]
    if lo > b0 or hi < r1:
        ew = np.full(f.shape[0], np.nan)
        return (ew, ew.copy()) if ivar is not None else (ew if np.ndim(flux) > 1 else ew[0])
    good = np.isfinite(f)
    iv = None
    if ivar is not None:
        iv = np.atleast_2d(ivar)
        good &= iv > 0
    f0 = np.where(good, f, 0.0)

    def mean(w):
        s = good @ w
        return (f0 @ w) / np.where(s > 0, s, np.nan), s / w.sum()

    fb, cb = mean(wb)
    fr, cr = mean(wr)
    xb, xr = (wb @ lam) / wb.sum(), (wr @ lam) / wr.sum()
    cont = fb[:, None] + (fr - fb)[:, None] * (lam - xb)[None, :] / (xr - xb)
    use = wl > 0
    cover = (good[:, use] @ wl[use]) / wl.sum()
    with np.errstate(invalid="ignore", divide="ignore"):
        depth = np.where(good[:, use], 1.0 - f[:, use] / cont[:, use], 0.0)
        ew = (depth @ wl[use]) / cover
    ew = np.where((cb > 0.6) & (cr > 0.6) & (cover > 0.8) & (fb > 0) & (fr > 0), ew, np.nan)
    if iv is None:
        return ew if np.ndim(flux) > 1 else ew[0]
    var = np.where(good, 1.0 / np.where(good, iv, 1.0), 0.0)
    c0 = cont[:, use].mean(axis=1)
    v_line = (var[:, use] @ wl[use] ** 2) / c0**2
    v_side = ((var @ wb**2) / wb.sum() ** 2 + (var @ wr**2) / wr.sum() ** 2) / 4 / c0**2 * wl.sum() ** 2
    err = np.sqrt(v_line + v_side)
    return (ew, err) if np.ndim(flux) > 1 else (ew[0], err[0])


def band_ratio(loglam, flux, bands, *, per_frequency: bool, ivar=None):
    """Mean flux in the second band over the mean in the first; optionally of F_nu.

    The 4000 A break is defined with F_nu = F_lambda lambda^2 / c averaged over wavelength.
    """
    f = np.atleast_2d(flux)
    lam = 10.0 ** np.asarray(loglam)
    scale = lam**2 if per_frequency else np.ones_like(lam)
    good = np.isfinite(f)
    iv = None if ivar is None else np.atleast_2d(ivar)
    if iv is not None:
        good &= iv > 0
    f0 = np.where(good, f * scale, 0.0)
    out, rel = [], []
    lo, hi = lam[0], lam[-1]
    for a, b in bands:
        w = band_weights(loglam, a, b)
        s = good @ w
        m = (f0 @ w) / np.where(s > 0.6 * w.sum(), s, np.nan)
        if a < lo or b > hi:
            m = np.full_like(m, np.nan)
        out.append(m)
        if iv is not None:
            var = np.where(good, scale**2 / np.where(good, iv, 1.0), 0.0)
            rel.append((var @ w**2) / np.where(s > 0, s, np.nan) ** 2 / m**2)
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.where(out[0] > 0, out[1] / out[0], np.nan)
    if iv is None:
        return r if np.ndim(flux) > 1 else r[0]
    e = r * np.sqrt(rel[0] + rel[1])
    return (r, e) if np.ndim(flux) > 1 else (r[0], e[0])


def d4000n(loglam, flux, ivar=None):
    """The narrow 4000 A break (Balogh et al. 1999): F_nu(4000-4100) / F_nu(3850-3950)."""
    return band_ratio(loglam, flux, D4000N, per_frequency=True, ivar=ivar)


def tio5(loglam, flux):
    """TiO5 (Reid et al. 1995): flux at 7126-7135 A over 7042-7046 A. 1 = no TiO."""
    return band_ratio(loglam, flux, TIO5, per_frequency=False)


# --- Smoothing and shifting --------------------------------------------------------------------

def gaussian_smooth(y, sigma_pix):
    """Convolve the last axis with a Gaussian of ``sigma_pix`` pixels (edges held constant)."""
    if sigma_pix <= 0:
        return np.array(y, float)
    from scipy.ndimage import gaussian_filter1d
    return gaussian_filter1d(np.asarray(y, float), sigma_pix, axis=-1, mode="nearest", truncate=5.0)


# --- Reading SDSS plates ---------------------------------------------------------------------

#: Pixel-mask bits (SDSS's SPPIXMASK) that disqualify a pixel when set in every exposure:
#: the sky was too bright to subtract, or no data. SDSS already gives most of them ivar = 0.
BRIGHTSKY = 1 << 23
NODATA = 1 << 24


def plate_file(plate: int, mjd: int) -> Path:
    return C.RAW_DIR / "plates" / f"spPlate-{plate:04d}-{mjd}.fits"


def read_plate(plate: int, mjd: int) -> dict:
    """One spPlate file: 640 spectra on a common grid, flux in 1e-17 erg/s/cm2/A."""
    from astropy.io import fits
    with fits.open(plate_file(plate, mjd), memmap=False) as h:
        hdr = h[0].header
        n = hdr["NAXIS1"]
        out = {
            "plate": plate, "mjd": mjd,
            "loglam": hdr["COEFF0"] + hdr["COEFF1"] * np.arange(n),
            "flux": h[0].data.astype(np.float32), "ivar": h[1].data.astype(np.float32),
            "and_mask": h[2].data.astype(np.int64), "disp": h[4].data.astype(np.float32),
            "sky": h[6].data.astype(np.float32),
            "objtype": np.char.strip(h[5].data["OBJTYPE"].astype(str)),
            "fiber": h[5].data["FIBERID"].astype(int),
            "ra": h[5].data["RA"].astype(float), "dec": h[5].data["DEC"].astype(float),
            "ebv": h[5].data["SFD_EBV"].astype(float),
        }
    if abs(hdr["COEFF1"] - DLOG) > 1e-12:
        raise ValueError("unexpected wavelength step")
    bad = (out["and_mask"] & (BRIGHTSKY | NODATA)) != 0
    out["ivar"][bad | ~np.isfinite(out["flux"])] = 0.0
    out["flux"] = np.where(np.isfinite(out["flux"]), out["flux"], 0.0).astype(np.float32)
    return out
