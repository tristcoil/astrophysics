"""How bright are the ring, the debris and the centre, at every visit?

Apertures as in Rosu et al. (2024): the ring in a fixed elliptical annulus; the debris in an ellipse that grows with
time, so that it always holds the same material (everything slower than 3,000 km/s); the centre likewise (800 km/s).
Light outside the apertures' edges and light scattered inward from the ring are treated in scattered.py.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np

import config as C
import grid
import literature as L
import mosaics

RING = dict(q=0.73, pa=83.0, inner=0.605, outer=1.09)         # semi-major axes, arcsec
DEBRIS = dict(q=0.90, pa=15.0, speed=3000.0)                  # semi-major axis = speed x age
CENTRE_SPEED = 800.0
LAMBDA = {"F439W": 4300., "F435W": 4320., "F438W": 4326., "F675W": 6700., "F625W": 6250., "F502N": 5010., "F656N": 6564., "F657N": 6566., "F658N": 6590.}


def extinction(wave: float, ebv: float = L.E_BV, rv: float = L.R_V) -> float:
    """Magnitudes of dimming by dust at a wavelength (Angstrom), Cardelli, Clayton & Mathis 1989, optical part."""
    y = 1e4 / wave - 1.82
    a = np.polyval([0.32999, -0.77530, 0.01979, 0.72085, -0.02427, -0.50447, 0.17699, 1.0], y)
    b = np.polyval([-2.09002, 5.30260, -0.62251, -5.38434, 1.07233, 2.28305, 1.41338, 0.0], y)
    return float((a + b / rv) * rv * ebv)


def deredden(filt: str) -> float:
    return 10 ** (0.4 * extinction(LAMBDA[filt]))


def semi_major(speed: float, day: float) -> float:
    """Angle (arcsec) covered by material of this speed (km/s) since the explosion."""
    return speed * day / C.kms_per_mas_day() / 1e3


@lru_cache(maxsize=4)
def coordinates(over: int = 1):
    """East, north (arcsec) of the grid's pixels, each split into over x over parts."""
    k = (np.arange(C.NPIX * over) + 0.5) / over - 0.5
    e = -(k - grid.MID) * C.SCALE
    n = (k - grid.MID) * C.SCALE
    return e, n


def ellipse_cover(a: float, q: float, pa: float, e0: float = 0.0, n0: float = 0.0, box: int = 110, over: int = 5) -> tuple[tuple[slice, slice], np.ndarray]:
    """Fraction of each grid pixel inside an ellipse (semi-major axis a, position angle of the long axis pa)."""
    c = C.NPIX // 2
    s = np.s_[c - box:c + box, c - box:c + box]
    k = (np.arange(2 * box * over) + 0.5) / over - 0.5 + (c - box)
    E, N = np.meshgrid(-(k - grid.MID) * C.SCALE - e0, (k - grid.MID) * C.SCALE - n0)
    t = np.radians(pa)
    u, v = E * np.sin(t) + N * np.cos(t), (E * np.cos(t) - N * np.sin(t)) / q
    inside = (u * u + v * v < a * a).astype(float)
    return s, inside.reshape(2 * box, over, 2 * box, over).mean((1, 3))


def aperture_sum(img: np.ndarray, a: float, q: float, pa: float, **k) -> tuple[float, float]:
    """Sum of surface brightness over an ellipse -> flux, and the share of its area without data (which is filled in
    with the mean of the rest)."""
    s, w = ellipse_cover(a, q, pa, **k)
    d = img[s]
    ok = np.isfinite(d)
    return float((np.where(ok, d, 0) * w).sum() / (ok * w).sum() * w.sum()) * C.SCALE**2, float(1 - (ok * w).sum() / w.sum())


@lru_cache(maxsize=1)
def star_mask() -> np.ndarray:
    """Pixels near Gaia's stars, wider for bright ones."""
    g, motion = mosaics.stars_and_motion()
    from gaia import comoving
    e, n, _ = comoving(g, C.EPOCH0, motion[:2])
    ge, gn = coordinates()
    out = np.zeros((C.NPIX, C.NPIX), bool)
    for a, b, m in zip(e, n, g.g):
        if np.hypot(a, b) < 1.2 or not np.isfinite(m):
            continue
        r = float(np.clip(0.25 * 10 ** (0.13 * (20.5 - m)), 0.2, 1.8))
        i, j = np.abs(ge - a) < r, np.abs(gn - b) < r
        E, N = np.meshgrid(ge[i] - a, gn[j] - b)
        out[np.ix_(j, i)] |= np.hypot(E, N) < r
    return out


@lru_cache(maxsize=1)
def sky_zone() -> np.ndarray:
    """An annulus around the supernova, 2.3 to 4 arcsec, without stars: the local background."""
    e, n = coordinates()
    E, N = np.meshgrid(e, n)
    r = np.hypot(E, N)
    return (r > 2.3) & (r < 4.0) & ~star_mask()


def background(img: np.ndarray) -> tuple[float, float]:
    """Typical surface brightness around the supernova and its patch-to-patch scatter."""
    v = img[sky_zone()]
    v = v[np.isfinite(v)]
    for _ in range(6):
        m, s = np.median(v), 1.4826 * np.median(np.abs(v - np.median(v)))
        v = v[np.abs(v - m) < 3 * s]
    return float(np.median(v)), float(1.4826 * np.median(np.abs(v - np.median(v))))


def measure(img: np.ndarray, day: float) -> dict:
    """Fluxes (erg/s/cm^2/A, as observed) in the three apertures above the local background."""
    b, s = background(img)
    d = img - b
    outer, h1 = aperture_sum(d, RING["outer"], RING["q"], RING["pa"])
    inner, h2 = aperture_sum(d, RING["inner"], RING["q"], RING["pa"])
    debris, h3 = aperture_sum(d, semi_major(DEBRIS["speed"], day), DEBRIS["q"], DEBRIS["pa"])
    centre, h4 = aperture_sum(d, semi_major(CENTRE_SPEED, day), 1.0, 0.0)
    return dict(ring=outer - inner, debris=debris, centre=centre, inside=inner, sky=b, sky_sd=s, holes=[round(v, 4) for v in (h1, h3, h4)])
