"""The common sky grid: 4000 x 4000 pixels of 0.04 arcsec, turned so that the pillars stand upright."""

from __future__ import annotations

import numpy as np
from astropy.io import fits

import config as C

P = np.radians(C.PA_UP)
MID = (C.NPIX - 1) / 2


def tangent(ra, dec):
    """RA, Dec (deg) -> offsets on the tangent plane, arcsec east and north of the field centre."""
    a, d = np.radians(np.asarray(ra) - C.RA0), np.radians(np.asarray(dec))
    d0 = np.radians(C.DEC0)
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a)
    xi = np.cos(d) * np.sin(a) / c
    eta = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a)) / c
    return np.degrees(xi) * 3600, np.degrees(eta) * 3600


def rotate(east, north):
    """East/north offsets (or motions) -> right/up on our images."""
    return -east * np.cos(P) + north * np.sin(P), east * np.sin(P) + north * np.cos(P)


def unrotate(right, up):
    return -right * np.cos(P) + up * np.sin(P), right * np.sin(P) + up * np.cos(P)


def sky_to_grid(ra, dec):
    """RA, Dec -> 0-based pixel coordinates X (right), Y (up) on the grid."""
    x, y = rotate(*tangent(ra, dec))
    return MID + x / C.SCALE, MID + y / C.SCALE


def grid_to_sky(X, Y):
    xi, eta = unrotate((np.asarray(X) - MID) * C.SCALE, (np.asarray(Y) - MID) * C.SCALE)
    xi, eta = np.radians(xi / 3600), np.radians(eta / 3600)
    d0 = np.radians(C.DEC0)
    den = np.cos(d0) - eta * np.sin(d0)
    ra = C.RA0 + np.degrees(np.arctan2(xi, den))
    dec = np.degrees(np.arctan2(np.sin(d0) + eta * np.cos(d0), np.hypot(xi, den)))
    return ra, dec


def header(**cards) -> fits.Header:
    """A FITS header that tells any viewer where our images lie on the sky."""
    s = C.SCALE / 3600
    h = fits.Header()
    h["CTYPE1"], h["CTYPE2"] = "RA---TAN", "DEC--TAN"
    h["CUNIT1"], h["CUNIT2"] = "deg", "deg"
    h["CRPIX1"], h["CRPIX2"] = MID + 1, MID + 1
    h["CRVAL1"], h["CRVAL2"] = C.RA0, C.DEC0
    h["CD1_1"], h["CD1_2"] = -np.cos(P) * s, np.sin(P) * s
    h["CD2_1"], h["CD2_2"] = np.sin(P) * s, np.cos(P) * s
    h["RADESYS"] = "ICRS"
    for k, v in cards.items():
        h[k.upper()] = v
    return h
