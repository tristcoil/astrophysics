"""The common sky grid: 1000 x 1000 pixels of 0.02 arcsec, north up and east left, travelling with the LMC."""

from __future__ import annotations

import numpy as np
from astropy.io import fits

import config as C

MID = (C.NPIX - 1) / 2


def tangent(ra, dec):
    """RA, Dec (deg) -> offsets on the tangent plane, arcsec east and north of the field centre."""
    a, d = np.radians(np.asarray(ra) - C.RA0), np.radians(np.asarray(dec))
    d0 = np.radians(C.DEC0)
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a)
    xi = np.cos(d) * np.sin(a) / c
    eta = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a)) / c
    return np.degrees(xi) * 3600, np.degrees(eta) * 3600


def sky_to_grid(ra, dec):
    """RA, Dec -> 0-based pixel coordinates X (to the right = west) and Y (up = north)."""
    e, n = tangent(ra, dec)
    return MID - e / C.SCALE, MID + n / C.SCALE


def grid_to_sky(X, Y):
    xi, eta = -(np.asarray(X) - MID) * C.SCALE, (np.asarray(Y) - MID) * C.SCALE
    xi, eta = np.radians(xi / 3600), np.radians(eta / 3600)
    d0 = np.radians(C.DEC0)
    den = np.cos(d0) - eta * np.sin(d0)
    ra = C.RA0 + np.degrees(np.arctan2(xi, den))
    dec = np.degrees(np.arctan2(np.sin(d0) + eta * np.cos(d0), np.hypot(xi, den)))
    return ra, dec


def offsets(shape: tuple[int, int] | None = None, scale: float = C.SCALE) -> tuple[np.ndarray, np.ndarray]:
    """East and north offset (arcsec) of every pixel of a grid image, or of one cut from its centre."""
    ny, nx = shape or (C.NPIX, C.NPIX)
    y, x = np.mgrid[:ny, :nx].astype(float)
    return -(x - (nx - 1) / 2) * scale, (y - (ny - 1) / 2) * scale


def header(**cards) -> fits.Header:
    """A FITS header that tells any viewer where our images lie on the sky."""
    s = C.SCALE / 3600
    h = fits.Header()
    h["CTYPE1"], h["CTYPE2"] = "RA---TAN", "DEC--TAN"
    h["CUNIT1"], h["CUNIT2"] = "deg", "deg"
    h["CRPIX1"], h["CRPIX2"] = MID + 1, MID + 1
    h["CRVAL1"], h["CRVAL2"] = C.RA0, C.DEC0
    h["CDELT1"], h["CDELT2"] = -s, s
    h["RADESYS"] = "ICRS"
    for k, v in cards.items():
        h[k.upper()] = v
    return h
