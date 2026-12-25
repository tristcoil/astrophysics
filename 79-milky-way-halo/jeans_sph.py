"""Spherical Jeans models for distant tracers (globular clusters, satellites).

A population of tracers with number density nu(r) ~ r^-alpha and a constant
velocity anisotropy beta = 1 - sigma_t^2 / sigma_r^2 (sigma_t: dispersion
of each tangential component) orbits in a spherical potential with enclosed
mass M(r). The spherical Jeans equation

    d(nu sigma_r^2)/dr + 2 beta nu sigma_r^2 / r = -nu G M(r) / r^2

gives sigma_r^2(r) = r^(alpha - 2 beta) int_r^inf r'^(2 beta - alpha - 2) G M(r') dr'.

Each tracer's three velocity components (radial, polar, azimuthal) are then
modelled as Gaussians with variances sigma_r^2 and sigma_t^2, broadened by
the tracer's own measurement-error covariance. Only velocities *given*
positions enter (p(v | r)), so the tracers' spatial selection -- which
satellites have been discovered, which clusters have proper motions --
does not matter. Gaussian velocity distributions are an approximation: on
mocks drawn from an exact, strongly non-Gaussian distribution function
(beta = 0.5 in a flat rotation curve; test_physics.py) the fitted v_c comes
out 0.3 +- 0.2 % high over 20 mocks of 3000 tracers, and beta unbiased.
"""

from __future__ import annotations

import numpy as np
from scipy import integrate

from config import G_KPC

#: radial grid for the Jeans integral (kpc)
R_JEANS = np.geomspace(0.5, 3.0e4, 1200)


def sigma_r2(r_eval, mass_fn, alpha: float, beta: float, r_grid=R_JEANS):
    """Radial velocity dispersion^2 (km/s)^2 at radii r_eval.

    mass_fn(r) -> enclosed mass (Msun) on r_grid. Beyond the grid the mass is
    held constant (a point mass), which is exact for the integral's tail to
    < 1e-4 for any halo truncated or not, since the integrand falls as
    r^(2 beta - alpha - 2) with alpha > 2 beta + 1."""
    m = mass_fn(r_grid)
    lr = np.log(r_grid)
    integrand = r_grid ** (2 * beta - alpha - 1.0) * G_KPC * m  # extra r from d ln r
    tail = G_KPC * m[-1] * r_grid[-1] ** (2 * beta - alpha - 1.0) / (alpha + 1.0 - 2 * beta)
    cum = integrate.cumulative_trapezoid(integrand[::-1], -lr[::-1], initial=0.0)[::-1]
    s2 = r_grid ** (alpha - 2 * beta) * (cum + tail)
    return np.exp(np.interp(np.log(r_eval), lr, np.log(s2)))


def spherical_components(gc: dict):
    """(v_r, v_theta, v_phi) from Galactocentric Cartesian x, y, z, vx, vy, vz.
    theta is the polar angle from +z; v_phi is right-handed about +z."""
    x, y, z = gc["x"], gc["y"], gc["z"]
    vx, vy, vz = gc["vx"], gc["vy"], gc["vz"]
    R = np.hypot(x, y)
    r = np.sqrt(R * R + z * z)
    vr = (x * vx + y * vy + z * vz) / r
    vphi = (x * vy - y * vx) / R
    vth = (z * (x * vx + y * vy) / R - R * vz) / r
    return vr, vth, vphi


def log_likelihood(v, cov, s_r2, s_t2):
    """Sum of 3D Gaussian log-densities: v (N, 3) observed (v_r, v_th, v_phi),
    cov (N, 3, 3) measurement covariance, model variances s_r2, s_t2 (N,)."""
    Cm = cov.copy()
    Cm[:, 0, 0] += s_r2
    Cm[:, 1, 1] += s_t2
    Cm[:, 2, 2] += s_t2
    sign, logdet = np.linalg.slogdet(Cm)
    sol = np.linalg.solve(Cm, v[..., None])[..., 0]
    chi2 = np.einsum("ni,ni->n", v, sol)
    return float(np.sum(-0.5 * (chi2 + logdet + 3 * np.log(2 * np.pi))))
