"""From what is measured on the sky to positions and velocities around the Milky Way.

A galaxy is observed as a sky position (RA, Dec), a distance modulus, a proper motion
(mu_alpha*, mu_delta) and a line-of-sight velocity. The orbit code needs Cartesian positions and
velocities in the Galactocentric frame: origin at Sgr A*, x towards it from the Sun, z towards
the north Galactic pole, velocities relative to the Galactic centre at rest.

This module does that conversion with plain numpy, following astropy's ``Galactocentric`` frame
step by step (its 'v4.0' parameters, which Sawala et al. 2025 used), and test_physics.py checks
it against astropy to 1e-10. Doing it ourselves makes it vectorised (50,000 samples at once) and
shows what the transformation is: two rotations, a roll, a tilt for the Sun's height above the
disc, a shift to the Galactic centre, and the Sun's own velocity added back.
"""

from __future__ import annotations

import re
from functools import lru_cache

import numpy as np

import config as cfg

DEG = np.pi / 180.0


def rotation_matrix(angle_deg: float, axis: str) -> np.ndarray:
    """Astropy's convention: rotate the *frame* by ``angle`` about x, y or z."""
    a = angle_deg * DEG
    s, c = np.sin(a), np.cos(a)
    i = "xyz".index(axis)
    a1, a2 = (i + 1) % 3, (i + 2) % 3
    r = np.zeros((3, 3))
    r[i, i] = 1.0
    r[a1, a1] = c
    r[a1, a2] = s
    r[a2, a1] = -s
    r[a2, a2] = c
    return r


def galactocentric_matrix(g: dict = cfg.GALCEN, roll0_deg: float = cfg.GALCEN_ROLL0_DEG):
    """Rotation A and offset (position, velocity) with x_gc = A x_icrs + offset."""
    mat1 = rotation_matrix(-g["dec_deg"], "y")
    mat2 = rotation_matrix(g["ra_deg"], "z")
    mat0 = rotation_matrix(roll0_deg - g["roll_deg"], "x")
    r = mat0 @ mat1 @ mat2
    h = rotation_matrix(-np.arcsin(g["z_sun_kpc"] / g["distance_kpc"]) / DEG, "y")
    a = h @ r
    offset = -(h @ np.array([g["distance_kpc"], 0.0, 0.0]))
    return a, offset, np.asarray(g["v_sun_kms"], dtype=float)


def distance_kpc(dmod) -> np.ndarray:
    """Distance modulus to kpc: d = 10^(mu/5 + 1) pc."""
    return 10.0 ** (np.asarray(dmod, dtype=float) / 5.0 + 1.0) / 1000.0


def icrs_cartesian(ra_deg, dec_deg, d_kpc, pmra_uas, pmdec_uas, vr_kms):
    """Heliocentric ICRS position (kpc) and velocity (km/s) from the observed quantities.

    The proper motions are in micro-arcseconds per year; mu * d is a transverse velocity
    (4.74047 km/s for 1 mas/yr at 1 kpc).
    """
    ra, dec = np.asarray(ra_deg) * DEG, np.asarray(dec_deg) * DEG
    d = np.asarray(d_kpc, dtype=float)
    ca, sa, cd, sd = np.cos(ra), np.sin(ra), np.cos(dec), np.sin(dec)
    rhat = np.stack(np.broadcast_arrays(cd * ca, cd * sa, sd), axis=-1)
    e_ra = np.stack(np.broadcast_arrays(-sa, ca, 0.0 * ca), axis=-1)
    e_dec = np.stack(np.broadcast_arrays(-sd * ca, -sd * sa, cd), axis=-1)
    k = cfg.MAS_YR_TO_KMS_PER_KPC * 1e-3 * d             # km/s per (uas/yr)
    v = (np.asarray(vr_kms)[..., None] * rhat
         + (k * np.asarray(pmra_uas))[..., None] * e_ra
         + (k * np.asarray(pmdec_uas))[..., None] * e_dec)
    return d[..., None] * rhat, v


def to_galactocentric(ra_deg, dec_deg, dmod, pmra_uas, pmdec_uas, vr_kms, g: dict = cfg.GALCEN):
    """Galactocentric Cartesian position (kpc) and velocity (km/s); arrays broadcast."""
    a, off, vsun = galactocentric_matrix(g)
    x, v = icrs_cartesian(ra_deg, dec_deg, distance_kpc(dmod), pmra_uas, pmdec_uas, vr_kms)
    return x @ a.T + off, v @ a.T + vsun


@lru_cache(maxsize=None)
def sky_position(name: str) -> tuple[float, float]:
    """(RA, Dec) in degrees as CDS Sesame resolved ``name`` (SIMBAD's position: first %J line).

    This is what astropy's ``SkyCoord.from_name`` returns, which Sawala et al. used."""
    text = (cfg.RAW_DIR / "sesame" / f"{name}.txt").read_text()
    m = re.search(r"^%J\s+([0-9.]+)\s+([+-][0-9.]+)", text, re.M)
    if not m:
        raise ValueError(f"no %J line in the Sesame answer for {name}")
    return float(m.group(1)), float(m.group(2))


def solar_reflex_pm(ra_deg, dec_deg, dmod, g: dict = cfg.GALCEN) -> tuple[float, float]:
    """The proper motion (uas/yr) a galaxy at rest in the Galactocentric frame would show.

    Subtracting it from a measured proper motion leaves the galaxy's own sideways motion."""
    a, off, vsun = galactocentric_matrix(g)
    d = distance_kpc(dmod)
    ra, dec = ra_deg * DEG, dec_deg * DEG
    e_ra = np.array([-np.sin(ra), np.cos(ra), 0.0])
    e_dec = np.array([-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)])
    v_sun_icrs = a.T @ vsun          # the Sun's Galactocentric velocity in ICRS axes
    k = cfg.MAS_YR_TO_KMS_PER_KPC * 1e-3 * d
    return float(-(v_sun_icrs @ e_ra) / k), float(-(v_sun_icrs @ e_dec) / k)


def radial_tangential(pos_rel: np.ndarray, vel_rel: np.ndarray):
    """Split a relative velocity into radial (along the separation) and tangential parts."""
    r = np.linalg.norm(pos_rel, axis=-1)
    vr = np.sum(pos_rel * vel_rel, axis=-1) / r
    vt = np.sqrt(np.maximum(np.sum(vel_rel * vel_rel, axis=-1) - vr * vr, 0.0))
    return r, vr, vt
