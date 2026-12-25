"""Filter curves (SVO Filter Profile Service) and synthetic photometry.

NIRCam and HST curves are photon-counting system throughputs, so the band-
averaged flux density of a spectrum f_nu(lambda) is

    <f_nu> = integral f_nu T dlambda/lambda / integral T dlambda/lambda,

the AB convention (Fukugita et al. 1996; Bessell & Murphy 2012), and the pivot
wavelength sqrt(integral T lambda dlambda / integral T dlambda/lambda) is where
f_nu and f_lambda convert exactly.
"""

from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402

AB_ZP_NJY = 3631e9      # AB magnitude zero point in nJy


def _svo_path(band: str) -> Path:
    from fetch_data import SVO_IDS
    return C.RAW_DIR / "filters" / f"{SVO_IDS[band].replace('/', '_')}.xml"


@lru_cache(maxsize=None)
def curve(band: str) -> tuple[np.ndarray, np.ndarray]:
    """(wavelength in micron, throughput) of a band."""
    from astropy.io.votable import parse_single_table
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t = parse_single_table(str(_svo_path(band))).array
    lam = np.asarray(t["Wavelength"], float) / 1e4          # Angstrom -> micron
    thr = np.clip(np.asarray(t["Transmission"], float), 0.0, None)
    o = np.argsort(lam)
    return lam[o], thr[o]


@lru_cache(maxsize=None)
def pivot_um(band: str) -> float:
    lam, t = curve(band)
    return float(np.sqrt(np.trapezoid(t * lam, lam) / np.trapezoid(t / lam, lam)))


@lru_cache(maxsize=None)
def edges_um(band: str, frac: float = 0.5) -> tuple[float, float]:
    """Wavelengths where the throughput first/last reaches frac of its peak."""
    lam, t = curve(band)
    on = np.where(t >= frac * t.max())[0]
    return float(lam[on[0]]), float(lam[on[-1]])


def band_flux(lam_um: np.ndarray, fnu: np.ndarray, band: str) -> np.ndarray:
    """Band-averaged f_nu (same units as fnu). fnu may be 2-D (n_spectra, n_lam)."""
    lam_f, t = curve(band)
    tt = np.interp(lam_um, lam_f, t, left=0.0, right=0.0)
    w = tt / lam_um
    norm = np.trapezoid(w, lam_um)
    if norm <= 0:
        raise ValueError(f"{band} does not overlap the spectrum's wavelength range")
    return np.trapezoid(np.asarray(fnu) * w, lam_um, axis=-1) / norm


def coverage(lam_um: np.ndarray, band: str) -> float:
    """Fraction of a band's (photon-weighted) throughput inside a wavelength grid."""
    lam_f, t = curve(band)
    inside = (lam_f >= lam_um.min()) & (lam_f <= lam_um.max())
    return float(np.trapezoid(t[inside] / lam_f[inside], lam_f[inside])
                 / np.trapezoid(t / lam_f, lam_f))


def njy_to_ab(f_njy):
    f = np.asarray(f_njy, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(f > 0, -2.5 * np.log10(f / AB_ZP_NJY), np.nan)


def ab_to_njy(m):
    return AB_ZP_NJY * 10.0 ** (-0.4 * np.asarray(m, float))
