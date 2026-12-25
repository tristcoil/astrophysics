"""MODEL: could the bursts live in a huge halo around the Milky Way?

Until 1997 nobody knew the distances of gamma-ray bursts. BATSE showed they
were isotropic and that faint ones were too few (<V/Vmax> = 0.33, not 0.5):
we sit at the centre of a population that has an edge. Two pictures fit
that: an extended halo around our Galaxy, or the whole universe. This module
puts numbers on the halo picture with the simplest version of it (a toy
model, not a fit to data):

* bursts are standard candles, so BATSE sees each one out to the same
  sampling distance d_max;
* their density falls like a dark-matter halo's, n(r) ~ 1 / (r_c^2 + r^2), with
  r measured from the Galactic centre, 8.2 kpc from the Sun;
* Andromeda (M31), 765 kpc away, has an identical halo.

For each core radius r_c and depth d_max it predicts the Galactic dipole and
quadrupole, the dipole toward M31 and <V/Vmax>, all seen through BATSE's
exposure. A halo must be deep (d_max >> 8 kpc) to hide our off-centre
position; it must have an edge inside d_max to give <V/Vmax> = 0.33; and it
must stop short of M31. The measured statistics squeeze those conditions
together.
"""

from __future__ import annotations

import numpy as np

from isotropy import rotation_matrix, unit_vectors

R0_KPC = 8.2  # Sun - Galactic centre (GRAVITY Collaboration 2019: 8.18 kpc)
M31_LB_DEG = (121.174, -21.573)
M31_DIST_KPC = 765.0


def _pixels(nside: int = 16):
    import healpy as hp

    lon, lat = hp.pix2ang(nside, np.arange(hp.nside2npix(nside)), lonlat=True)
    return unit_vectors(lon, lat)  # Galactic unit vectors, equal-area pixels


def predict(r_c_grid, d_max_grid, exposure_dec=None, exposure=None, *, nside: int = 16,
            n_dist: int = 1500, m31_weight: float = 1.0) -> dict:
    """Model statistics on a (r_c, d_max) grid, arrays of shape (len(r_c), len(d_max))."""
    n_gal = _pixels(nside)
    # Exposure per pixel from its declination (an isotropic sky's statistics
    # are subtracted afterwards, so only the model's own anisotropy remains).
    if exposure is not None:
        v_icrs = n_gal @ rotation_matrix("galactic")  # R^T v_gal
        dec = np.degrees(np.arcsin(np.clip(v_icrs[:, 2], -1, 1)))
        eps = np.interp(dec, exposure_dec, exposure)
    else:
        eps = np.ones(len(n_gal))
    gc = np.array([1.0, 0.0, 0.0])
    m31_dir = unit_vectors(*M31_LB_DEG)
    cos_gc = n_gal @ gc
    cos_m31 = n_gal @ m31_dir
    sin2b = n_gal[:, 2] ** 2

    d_max_grid = np.asarray(d_max_grid, float)
    d = np.concatenate([[0.0], np.geomspace(1e-3, d_max_grid.max() * 1.001, n_dist)])
    pos = d[None, :, None] * n_gal[:, None, :]  # (pix, dist, 3), kpc from the Sun
    r_gc2 = ((pos - R0_KPC * gc) ** 2).sum(-1)
    r_m31_2 = ((pos - M31_DIST_KPC * m31_dir) ** 2).sum(-1)

    def iso(weights):
        return float(np.sum(weights * eps) / np.sum(eps))

    iso_expect = {"cos_theta": iso(cos_gc), "sin2b": iso(sin2b) - 1 / 3, "cos_m31": iso(cos_m31)}
    shape = (len(r_c_grid), len(d_max_grid))
    out = {k: np.zeros(shape) for k in ("cos_theta", "sin2b", "cos_m31", "v_vmax", "frac_m31")}
    dd = np.diff(d)
    for i, rc in enumerate(r_c_grid):
        n_mw = 1.0 / (rc ** 2 + r_gc2)
        n_m31 = m31_weight / (rc ** 2 + r_m31_2)
        for key_n, dens in (("all", n_mw + n_m31), ("m31", n_m31)):
            f0 = dens * d[None, :] ** 2
            f3 = dens * d[None, :] ** 5
            c0 = np.concatenate([np.zeros((len(n_gal), 1)), np.cumsum(0.5 * (f0[:, 1:] + f0[:, :-1]) * dd, 1)], 1)
            c3 = np.concatenate([np.zeros((len(n_gal), 1)), np.cumsum(0.5 * (f3[:, 1:] + f3[:, :-1]) * dd, 1)], 1)
            if key_n == "all":
                c0_all = np.array([np.interp(d_max_grid, d, row) for row in c0])  # (pix, ndmax)
                c3_all = np.array([np.interp(d_max_grid, d, row) for row in c3])
            else:
                c0_m31 = np.array([np.interp(d_max_grid, d, row) for row in c0])
        w = c0_all * eps[:, None]
        tot = w.sum(0)
        out["cos_theta"][i] = (w * cos_gc[:, None]).sum(0) / tot - iso_expect["cos_theta"]
        out["sin2b"][i] = (w * sin2b[:, None]).sum(0) / tot - 1 / 3 - iso_expect["sin2b"]
        out["cos_m31"][i] = (w * cos_m31[:, None]).sum(0) / tot - iso_expect["cos_m31"]
        out["v_vmax"][i] = (c3_all * eps[:, None]).sum(0) / (tot * d_max_grid ** 3)
        out["frac_m31"][i] = (c0_m31 * eps[:, None]).sum(0) / tot
    out["r_c"] = np.asarray(r_c_grid, float)
    out["d_max"] = d_max_grid
    out["iso_expectation"] = iso_expect
    return out


def allowed(pred: dict, observed: dict, n_sigma: float = 2.0) -> dict:
    """Masks of the (r_c, d_max) grid allowed by each measured statistic.

    `observed[k]` = (excess over the isotropic expectation, sigma) for k in
    cos_theta, sin2b, cos_m31, and (value, sigma) for v_vmax.
    """
    masks = {}
    for k in ("cos_theta", "sin2b", "cos_m31", "v_vmax"):
        val, sig = observed[k]
        masks[k] = np.abs(pred[k] - val) <= n_sigma * sig
    masks["all"] = np.logical_and.reduce([masks[k] for k in ("cos_theta", "sin2b", "cos_m31", "v_vmax")])
    return masks
