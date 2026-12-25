"""The ring as a clock: how a flash that lights a tilted ring looks from Earth.

The explosion's flash runs outward at the speed of light and reaches every point of the ring at the same moment, R/c
days after the explosion. But the ring is tilted: light from its near side has a head start on the way to us, light
from its far side comes last. A point at azimuth phi, counted from the near side, is seen to light up at

    t = (R/c) (1 - sin(i) cos(phi)),     from t0 = (R/c)(1 - sin i) to t1 = (R/c)(1 + sin i)

so t0 + t1 = 2R/c gives the ring's true radius in light-days, whatever the tilt. After it lights up, each point fades
exponentially. The observed light curve is the sum over the ring: nothing before t0, a rise while more and more of the
ring comes into view, a peak with a kink at t1, then a pure decay.
"""

from __future__ import annotations

import numpy as np

import config as C

FWHM_TO_SIGMA = 1 / 2.3548200450309493
PHI = (np.arange(180) + 0.5) / 180 * np.pi              # half a turn is enough: the ring is symmetric


def curve(t, R: float, inc: float, tau: float, width: float = 0.0, rise: float = 0.0) -> np.ndarray:
    """Light curve of a ring of radius R (light-days), inclination inc (deg) and fading time tau (days).

    width: full width at half maximum of the ring in units of R (Gaussian); rise: days a point needs to reach its
    full brightness after the flash hits it (linear). Normalised to 1 if every point shone at once.
    """
    t = np.atleast_1d(np.asarray(t, float))
    if width > 0:
        x, w = np.polynomial.hermite_e.hermegauss(15)
        r, w = R * (1 + width * FWHM_TO_SIGMA * x), w / w.sum()
    else:
        r, w = np.array([R]), np.array([1.0])
    d = r[:, None] * (1 - np.sin(np.radians(inc)) * np.cos(PHI)[None, :])                 # delay of each point
    a = t[:, None, None] - d[None]
    # average over one step of azimuth: points light up one after the other, not in jumps
    on = a > 0
    e = np.where(on, np.exp(-np.clip(a, 0, None) / tau), 0.0)
    if rise > 0:
        e *= np.clip(a / rise, 0, 1)
    return np.einsum("tij,i->t", e, w) / len(PHI)


def distance_kpc(R_days: float, theta_arcsec: float) -> float:
    """Distance at which a ring of radius R (light-days) spans theta (arcsec)."""
    return R_days * C.LIGHT_DAY_CM / np.radians(theta_arcsec / 3600) / C.KPC_CM
