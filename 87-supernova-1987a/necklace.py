"""The ring unrolled: how bright is it, and how far from the centre, at every angle and every visit?

Ring coordinates: `phi` is the position angle on the sky (north through east) in the plane of the ring, i.e. after
the ellipse has been stretched back into a circle; `rho` is the distance from the centre in that circle (arcsec).
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares

import config as C
import grid
import photometry as P

GEOMETRY = dict(e0=0.0, n0=0.0, q=0.73, pa=83.0)             # first guess and frame of the unrolled maps
STEP = 1.0                                                    # degrees of phi per column
RHO = np.arange(0.40, 1.6001, 0.01)                           # arcsec
PHI = np.arange(0, 360, STEP)


def filled(img: np.ndarray, box: int = 130) -> tuple[np.ndarray, int]:
    """The central part of a mosaic with the few pixels that no exposure saw filled in from their neighbours."""
    c = C.NPIX // 2
    d = img[c - box:c + box, c - box:c + box].astype(float)
    bad = ~np.isfinite(d)
    if bad.any():
        w = ndi.gaussian_filter((~bad).astype(float), 1.5)
        v = ndi.gaussian_filter(np.where(bad, 0, d), 1.5)
        d = np.where(bad, v / np.maximum(w, 1e-6), d)
    return d, c - box


def to_sky(phi, rho, e0=0.0, n0=0.0, q=0.73, pa=83.0):
    """East, north (arcsec) of a point of the ring's plane."""
    t = np.radians(np.asarray(phi) - pa)
    u, v = rho * np.cos(t), rho * np.sin(t) * q                # along the long axis, and across (towards larger angles)
    s, c = np.sin(np.radians(pa)), np.cos(np.radians(pa))
    return e0 + u * s + v * c, n0 + u * c - v * s


def from_sky(e, n, e0=0.0, n0=0.0, q=0.73, pa=83.0):
    """phi (deg), rho (arcsec) of a point on the sky."""
    s, c = np.sin(np.radians(pa)), np.cos(np.radians(pa))
    x, y = np.asarray(e) - e0, np.asarray(n) - n0
    u, v = x * s + y * c, (x * c - y * s) / q
    return np.mod(np.degrees(np.arctan2(v, u)) + pa, 360), np.hypot(u, v)


def unroll(img: np.ndarray, sky: float, geometry: dict = GEOMETRY) -> np.ndarray:
    """Surface brightness on the (rho, phi) net, background removed."""
    d, o = filled(img)
    p, r = np.meshgrid(PHI, RHO)
    e, n = to_sky(p, r, **geometry)
    return ndi.map_coordinates(d - sky, [grid.MID + n / C.SCALE - o, grid.MID - e / C.SCALE - o], order=3)


def per_degree(polar: np.ndarray, inner: float = P.RING["inner"], outer: float = P.RING["outer"], q: float = GEOMETRY["q"]) -> np.ndarray:
    """Flux per degree of phi between two radii (the area element is q rho d(rho) d(phi))."""
    m = (RHO >= inner - 1e-9) & (RHO < outer - 1e-9)
    return (polar[m] * (RHO[m] + 0.005)[:, None]).sum(0) * 0.01 * q * np.radians(1.0)


def ellipse(phi: np.ndarray, rho: np.ndarray, geometry: dict = GEOMETRY, w: np.ndarray | None = None, fixed: dict | None = None, clip: float = 0.0) -> dict:
    """Ellipse through the sectors' ridge points: centre, semi-major axis, axis ratio, position angle, with errors
    from the scatter of the points about it."""
    fixed = fixed or {}
    e, n = to_sky(phi, rho, **geometry)
    names = [k for k in ("e0", "n0", "a", "q", "pa") if k not in fixed]
    start = dict(e0=0.0, n0=0.0, a=0.82, q=0.73, pa=83.0)
    use = np.isfinite(rho) if w is None else np.isfinite(rho) & (w > 0)
    ww = np.ones(len(rho)) if w is None else np.sqrt(w / w[use].mean())

    def res(x):
        p = start | fixed | dict(zip(names, x))
        _, r = from_sky(e, n, p["e0"], p["n0"], p["q"], p["pa"])
        return (r - p["a"]) * ww

    for _ in range(4):
        s = least_squares(lambda x: res(x)[use], [start[k] for k in names], x_scale=[dict(e0=.01, n0=.01, a=.01, q=.01, pa=1.)[k] for k in names], loss="soft_l1", f_scale=0.02)
        z = res(s.x)
        sd = 1.4826 * np.median(np.abs(z[use]))
        new = np.isfinite(rho) & (np.abs(z) < (clip or 1e9) * sd) & (True if w is None else w > 0)
        if (new == use).all():
            break
        use = new
    p = start | fixed | dict(zip(names, s.x))
    cov = np.linalg.inv(s.jac.T @ s.jac) * (z[use] ** 2).sum() / max(use.sum() - len(names), 1)
    return p | dict(err=dict(zip(names, np.sqrt(np.diag(cov)).tolist())), scatter=float(sd), n=int(use.sum()))
