"""Distances, K-corrections and accessible volumes for a flat universe (H0 = 70, Omega_m = 0.3).

These are the parameters Kauffmann et al. (2003) used, so that our comparison with their
AGN fractions is like for like. K-corrections: Chilingarian, Melchior & Zolotukhin (2010),
coefficients of Chilingarian & Zolotukhin (2012); copied from project J3 (24-galaxy-life-cycle).
"""

from __future__ import annotations

import numpy as np

C_KMS = 299_792.458
H0, OMEGA_M = 70.0, 0.3

_Z = np.linspace(0.0, 1.0, 20001)
_E = 1.0 / np.sqrt(OMEGA_M * (1 + _Z) ** 3 + 1 - OMEGA_M)
_DC = C_KMS / H0 * np.concatenate([[0.0], np.cumsum(0.5 * (_E[1:] + _E[:-1]) * np.diff(_Z))])

_KCOR_R_GR = [[0, 0, 0, 0], [1.83285, -2.71446, 4.97336, -3.66864], [-19.7595, 10.5033, 18.8196, 6.07785],
              [33.6059, -120.713, -49.299, 0], [144.371, 216.453, 0, 0], [-295.39, 0, 0, 0]]
_KCOR_G_GR = [[0, 0, 0, 0], [-2.45204, 4.10188, 10.5258, -13.5889], [56.7969, -140.913, 144.572, 57.2155],
              [-466.949, 222.789, -917.46, -78.0591], [2906.77, 1500.8, 1689.97, 30.889],
              [-10453.7, -4419.56, -1011.01, 0], [17568, 3236.68, 0, 0], [-10820.7, 0, 0, 0]]


def comoving_distance(z):
    """Mpc."""
    return np.interp(z, _Z, _DC)


def distance_modulus(z):
    return 5 * np.log10(np.maximum(comoving_distance(z) * (1 + np.asarray(z, float)), 1e-6) * 1e5)


def k_correction(band: str, z, g_minus_r):
    """Magnitudes to subtract so that M refers to the rest-frame band; from observed g - r."""
    z, c = np.asarray(z, float), np.clip(np.asarray(g_minus_r, float), -0.2, 2.0)
    k = np.zeros(np.broadcast(z, c).shape)
    for x, row in enumerate({"r": _KCOR_R_GR, "g": _KCOR_G_GR}[band]):
        for y, a in enumerate(row):
            if a:
                k = k + a * z**x * c**y
    return k


def z_at_magnitude(M, gr, m_lim: float, z_lo: float, z_hi: float):
    """Redshift at which a galaxy of absolute magnitude M would appear at m_lim (bisection)."""
    M, gr = np.asarray(M, float), np.asarray(gr, float)
    lo, hi = np.full_like(M, z_lo), np.full_like(M, z_hi)
    mag = lambda z: M + distance_modulus(z) + k_correction("r", z, gr)        # noqa: E731
    faint, bright = mag(lo) > m_lim, mag(hi) < m_lim
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        ok = mag(mid) < m_lim
        lo, hi = np.where(ok, mid, lo), np.where(ok, hi, mid)
    return np.where(faint, z_lo, np.where(bright, z_hi, 0.5 * (lo + hi)))


def vmax(M, gr, z_range, r_bright: float, r_faint: float):
    """Relative comoving volume in which each galaxy would have entered the sample."""
    z1 = z_at_magnitude(M, gr, r_faint, *z_range)
    z0 = z_at_magnitude(M, gr, r_bright, *z_range)
    return comoving_distance(z1) ** 3 - comoving_distance(z0) ** 3
