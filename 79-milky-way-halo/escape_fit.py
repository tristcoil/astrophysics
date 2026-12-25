"""The likelihood of the high-velocity tail (Leonard & Tremaine 1990).

Near the escape speed, the speeds of a bound population fall to zero as a
power law:  f(v) ~ (v_esc - v)^k  for v_min < v < v_esc.

Each star's speed is measured with an error sigma_i (from Gaia's parallax,
proper motions and radial velocity, propagated by Monte Carlo). The tail is
therefore convolved with each star's Gaussian error, and the selection
(observed speed above v_min) is applied to the *observed* speed:

    p(v_obs,i) = int f(v) N(v_obs,i | v, sigma_i) dv
                 / int f(v) P(v + error > v_min) dv

so the normalisation of f cancels. Optionally a small fraction eps of stars
come from a flat "outlier" distribution (unbound stars, bad measurements).
The posterior is evaluated on a grid in (v_esc, k) by matrix products, which
is exact and fast.
"""

from __future__ import annotations

import numpy as np
from scipy import special


def tail_shapes(v_grid, vesc_grid, k_grid):
    """F[j, a, b] = (vesc_a - v_j)^k_b for v_j < vesc_a, else 0."""
    gap = vesc_grid[None, :] - v_grid[:, None]
    pos = np.clip(gap, 0.0, None)
    with np.errstate(divide="ignore", invalid="ignore"):
        F = np.where(gap[:, :, None] > 0, pos[:, :, None] ** k_grid[None, None, :], 0.0)
    return F


def log_likelihood_grid(v_obs, sigma, vmin, vesc_grid, k_grid, *, eps=0.0,
                        outlier_vmax=1000.0, dv=1.0, scale=None):
    """log L on the (vesc, k) grid, shape (len(vesc_grid), len(k_grid)).

    vmin may be one number or one per star. scale (one number per star, or
    None) lets the escape speed vary from star to star as
    v_esc,i = vesc * scale_i (for example scale_i = (r_i/r0)^(-gamma/2)): each
    star's speeds are divided by scale_i, which turns its tail into the common
    shape (vesc - u)^k, and the Jacobian 1/scale_i is included."""
    v_obs = np.asarray(v_obs, float)
    sigma = np.maximum(np.asarray(sigma, float), 0.5)
    vmin_i = np.broadcast_to(np.asarray(vmin, float), v_obs.shape).astype(float)
    s = np.ones_like(v_obs) if scale is None else np.asarray(scale, float)
    u_obs, u_sig, u_min = v_obs / s, sigma / s, vmin_i / s
    lo = float(np.min(u_min - 6 * u_sig))
    v_grid = np.arange(lo, vesc_grid.max() + dv, dv)
    dvg = np.gradient(v_grid)
    z = (u_obs[:, None] - v_grid[None, :]) / u_sig[:, None]
    K = np.exp(-0.5 * z * z) / (np.sqrt(2 * np.pi) * u_sig[:, None]) * dvg[None, :]
    S = 0.5 * special.erfc((u_min[:, None] - v_grid[None, :]) / (np.sqrt(2) * u_sig[:, None])) * dvg[None, :]
    F = tail_shapes(v_grid, vesc_grid, k_grid).reshape(len(v_grid), -1)
    num = K @ F  # (N, P)
    den = S @ F
    with np.errstate(divide="ignore", invalid="ignore"):
        p = num / den / s[:, None]
    if eps > 0:
        # flat outlier density on [vmin, outlier_vmax] in observed speed, errors ignored
        p_out = np.where((v_obs > vmin_i) & (v_obs < outlier_vmax), 1.0 / (outlier_vmax - vmin_i), 1e-12)
        p = (1 - eps) * np.nan_to_num(p) + eps * p_out[:, None]
    with np.errstate(divide="ignore"):
        ll = np.log(np.maximum(np.nan_to_num(p), 1e-300)).sum(axis=0)
    return ll.reshape(len(vesc_grid), len(k_grid))


def sample_tail(n, vesc, k, vmin, rng):
    """Draw n speeds from f(v) ~ (vesc - v)^k on [vmin, vesc]."""
    u = rng.uniform(size=n)
    return vesc - (vesc - vmin) * u ** (1.0 / (k + 1.0))


def posterior_summary(grid, logpost, axis_other):
    """Marginal median and 68% interval of a gridded posterior over `grid`."""
    lp = logpost - logpost.max()
    p = np.exp(lp).sum(axis=axis_other)
    p /= p.sum()
    c = np.cumsum(p)
    q = np.interp([0.16, 0.5, 0.84], c, grid)
    return {"median": float(q[1]), "minus": float(q[1] - q[0]), "plus": float(q[2] - q[1]),
            "mode": float(grid[np.argmax(p)]), "pdf": p}
