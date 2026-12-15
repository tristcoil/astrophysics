"""Dark-matter haloes: the NFW profile and the numbers the orbit code needs from it.

Each galaxy is a Navarro-Frenk-White halo, rho(r) = rho_s / [(r/r_s)(1 + r/r_s)^2], fixed by its
mass M200 (inside the radius r200 where the mean density is 200 times the critical density) and
its concentration c = r200 / r_s. From these follow the scale radius r_s, the peak circular
velocity V_max (at r = 2.16258 r_s), the velocity dispersion sigma(r) (Zentner & Bullock 2003
fitting formula) and the size of the satellite, epsilon, that sets the Coulomb logarithm of
dynamical friction (Jethwa et al. 2016).

Sawala et al. (2025) take r_s and V_max from the colossus package with its Planck 2018 cosmology;
we compute them directly with colossus' own constants, and test_physics.py checks the result
against colossus to 1e-12.
"""

from __future__ import annotations

import numpy as np

#: colossus' critical density today, Msun h^2 / kpc^3, and its G in kpc (km/s)^2 / Msun.
RHO_CRIT0_H2 = 2.77536627245708e2
G_COLOSSUS = 4.300917270038e-6
#: colossus' 'planck18' Hubble parameter
H_PLANCK18 = 0.6766
#: r_max / r_s of an NFW halo, to colossus' precision: the root of ln(1+x) = (2x^2 + x)/(1+x)^2.
XMAX_COLOSSUS = 2.16258


def mu(x):
    """ln(1+x) - x/(1+x): the NFW enclosed mass in units of 4 pi rho_s r_s^3."""
    x = np.asarray(x, dtype=float)
    return np.log1p(x) - x / (1.0 + x)


def mu_sawala(x):
    """The same with np.log(1 + x), as Sawala et al. write it (differs in the last bits)."""
    x = np.asarray(x, dtype=float)
    return np.log(1 + x) - x / (1.0 + x)


def nfw_parameters(m200_1e10, c, h: float = H_PLANCK18):
    """r_s (kpc), r200 (kpc) and V_max (km/s) for M200 in 1e10 Msun, as colossus computes them.

    Works in colossus' units: masses in Msun/h and radii in kpc/h."""
    m = np.asarray(m200_1e10, dtype=float) * 1.0e10 * h            # Msun/h
    c = np.asarray(c, dtype=float)
    r200_h = (m * 3.0 / 4.0 / np.pi / (200.0 * RHO_CRIT0_H2)) ** (1.0 / 3.0)   # kpc/h
    rs_h = r200_h / c
    rhos = m / (4.0 * np.pi * rs_h**3 * mu(c))
    rmax_h = XMAX_COLOSSUS * rs_h
    m_max = 4.0 * np.pi * rhos * rs_h**3 * mu(XMAX_COLOSSUS)
    vmax = np.sqrt(G_COLOSSUS * m_max / rmax_h)
    rs = rs_h / h
    return rs, rs * c, vmax


def density(r, m200, c, rs):
    """NFW density (1e10 Msun / kpc^3) at r for a halo of mass m200 (1e10 Msun), as in Sawala et al."""
    return m200 / (4.0 * np.pi * mu_sawala(c) * r * (r + rs) * (r + rs))


def enclosed_mass(r, m200, c, rs, truncate: bool = True):
    """Mass inside r (same units as m200); constant beyond r200 if ``truncate``."""
    x = np.asarray(r, dtype=float) / rs
    m = m200 * mu(x) / mu(c)
    if truncate:
        m = np.where(x >= c, m200, m)
    return m


def sigma_zb03(r, rs, vmax):
    """1-D velocity dispersion of an NFW halo, Zentner & Bullock (2003) eq. 6 fit (km/s)."""
    x = np.asarray(r, dtype=float) / rs
    return vmax * 1.4393 * x**0.354 / (1.0 + 1.1756 * x**0.725)


def jethwa_epsilon(rs):
    """Satellite size in the Coulomb logarithm ln(r/eps) (Jethwa et al. 2016, eq. 7; kpc)."""
    rs = np.asarray(rs, dtype=float)
    return np.where(rs > 8.0, 2.2 * rs - 14.0, 0.45 * rs)
