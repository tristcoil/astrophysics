"""Galactocentric positions and velocities for millions of stars, fast.

astropy's Galactocentric frame is an affine map of ICRS Cartesian coordinates:
a rotation, then a shift by the Sun's position, then (for velocities) a shift
by the Sun's velocity. We take that map *from astropy itself* once (by
transforming the origin and three unit vectors) and apply it with numpy, which
makes Monte Carlo error propagation over millions of stars cheap.
test_physics.py checks the result against astropy star by star.

Conventions: kpc, km/s; the Galactic Centre at the origin, the Sun at
x ~ -R0, rotation towards +y at the Sun. v_phi > 0 is prograde (disc-like).
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np

from config import K_KMS, R0_KPC, V_SUN_KMS, Z_SUN_KPC


def frame(r0: float = R0_KPC, z_sun: float = Z_SUN_KPC, v_sun=V_SUN_KMS):
    import astropy.coordinates as coord
    import astropy.units as u

    return coord.Galactocentric(galcen_distance=r0 * u.kpc, z_sun=z_sun * u.kpc,
                                galcen_v_sun=coord.CartesianDifferential(list(v_sun) * u.km / u.s))


@lru_cache(maxsize=8)
def affine_map(r0: float = R0_KPC, z_sun: float = Z_SUN_KPC, v_sun=tuple(V_SUN_KMS)):
    """(M, offset, v_offset): x_gc = M @ x_icrs + offset; v_gc = M @ v_icrs + v_offset."""
    import astropy.coordinates as coord
    import astropy.units as u

    gc = frame(r0, z_sun, v_sun)
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
    icrs = coord.ICRS(x=pts[:, 0] * u.kpc, y=pts[:, 1] * u.kpc, z=pts[:, 2] * u.kpc,
                      v_x=np.zeros(4) * u.km / u.s, v_y=np.zeros(4) * u.km / u.s,
                      v_z=np.zeros(4) * u.km / u.s, representation_type="cartesian",
                      differential_type="cartesian")
    g = icrs.transform_to(gc)
    xyz = np.vstack([g.x.to_value(u.kpc), g.y.to_value(u.kpc), g.z.to_value(u.kpc)]).T
    offset = xyz[0]
    M = (xyz[1:] - offset).T  # columns = images of the unit vectors
    v_offset = np.array([g.v_x.to_value(u.km / u.s)[0], g.v_y.to_value(u.km / u.s)[0],
                         g.v_z.to_value(u.km / u.s)[0]])
    return M, offset, v_offset


def icrs_unit_vectors(ra_deg, dec_deg):
    """Unit vector to the star and the local east (alpha) and north (delta)
    directions, ICRS Cartesian; each of shape (3, N)."""
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    ca, sa, cd, sd = np.cos(ra), np.sin(ra), np.cos(dec), np.sin(dec)
    r_hat = np.array([cd * ca, cd * sa, sd])
    e_a = np.array([-sa, ca, np.zeros_like(ra)])
    e_d = np.array([-sd * ca, -sd * sa, cd])
    return r_hat, e_a, e_d


def to_galactocentric(ra, dec, dist_kpc, pmra, pmdec, rv, *, r0=R0_KPC, z_sun=Z_SUN_KPC,
                      v_sun=tuple(V_SUN_KMS)) -> dict:
    """Galactocentric Cartesian and cylindrical/spherical coordinates.

    All inputs broadcast; pm in mas/yr (pmra includes cos dec), rv in km/s.
    Returns x, y, z, vx, vy, vz, R, phi, vR, vphi, vz, r (spherical radius),
    vr (spherical radial velocity), vt (tangential speed), speed.
    """
    M, off, voff = affine_map(r0, z_sun, tuple(v_sun))
    r_hat, e_a, e_d = icrs_unit_vectors(ra, dec)
    d = np.asarray(dist_kpc, dtype=float)
    pos_icrs = r_hat * d
    vel_icrs = (r_hat * np.asarray(rv, float) + e_a * (K_KMS * np.asarray(pmra, float) * d)
                + e_d * (K_KMS * np.asarray(pmdec, float) * d))
    pos = np.einsum("ij,j...->i...", M, pos_icrs) + off.reshape((3,) + (1,) * (pos_icrs.ndim - 1))
    vel = np.einsum("ij,j...->i...", M, vel_icrs) + voff.reshape((3,) + (1,) * (vel_icrs.ndim - 1))
    x, y, z = pos
    vx, vy, vz = vel
    R = np.hypot(x, y)
    vR = (x * vx + y * vy) / R
    vphi = (y * vx - x * vy) / R  # prograde positive
    r = np.sqrt(R * R + z * z)
    vr = (x * vx + y * vy + z * vz) / r
    speed = np.sqrt(vx * vx + vy * vy + vz * vz)
    vt = np.sqrt(np.maximum(speed**2 - vr**2, 0.0))
    return {"x": x, "y": y, "z": z, "vx": vx, "vy": vy, "vz": vz, "R": R,
            "phi": np.arctan2(y, -x), "vR": vR, "vphi": vphi, "r": r, "vr": vr, "vt": vt,
            "speed": speed}


def sample_astrometry(table, n: int, rng: np.random.Generator, *, parallax_offset=0.0,
                      parallax_inflation=1.0):
    """Draw n Monte Carlo realisations of (parallax, pmra, pmdec, rv) per star
    from Gaia's errors and correlations. Returns arrays of shape (n, N).

    parallax_offset (mas) is *subtracted* (Gaia's zero point is negative, so
    a per-star zero point zp is passed as parallax_offset = zp)."""
    N = len(table)
    p = np.asarray(table["parallax"], float) - parallax_offset
    mu = np.vstack([p, np.asarray(table["pmra"], float), np.asarray(table["pmdec"], float)])
    s = np.vstack([np.asarray(table["parallax_error"], float) * parallax_inflation,
                   np.asarray(table["pmra_error"], float), np.asarray(table["pmdec_error"], float)])
    c01 = np.nan_to_num(np.asarray(table["parallax_pmra_corr"], float))
    c02 = np.nan_to_num(np.asarray(table["parallax_pmdec_corr"], float))
    c12 = np.nan_to_num(np.asarray(table["pmra_pmdec_corr"], float))
    C = np.empty((N, 3, 3))
    C[:, 0, 0], C[:, 1, 1], C[:, 2, 2] = s[0] ** 2, s[1] ** 2, s[2] ** 2
    C[:, 0, 1] = C[:, 1, 0] = c01 * s[0] * s[1]
    C[:, 0, 2] = C[:, 2, 0] = c02 * s[0] * s[2]
    C[:, 1, 2] = C[:, 2, 1] = c12 * s[1] * s[2]
    L = np.linalg.cholesky(C)
    z = rng.standard_normal((n, N, 3))
    draws = mu.T[None] + np.einsum("nij,knj->kni", L, z)
    rv = np.asarray(table["radial_velocity"], float)
    rv_err = np.asarray(table["radial_velocity_error"], float)
    rvs = rv[None] + rv_err[None] * rng.standard_normal((n, N))
    return draws[..., 0], draws[..., 1], draws[..., 2], rvs
