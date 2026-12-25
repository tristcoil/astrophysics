"""The escape speed near the Sun from Gaia DR3's fastest halo stars.

Loads the 'fast' sample (fetch_gaia.py), computes each star's Galactic
rest-frame speed with a Monte Carlo error (parallax with Gaia's zero point
removed, proper motions with their correlations, radial velocity), selects
the high-velocity tail, and fits f(v) ~ (v_esc - v)^k (escape_fit.py).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from astropy.table import Table

import coords as C
import escape_fit as EF
from config import DERIVED_DIR, GAIA_DIR
from local_sample import zero_point


@dataclass
class FastSample:
    t: Table
    gc: dict
    speed_err: np.ndarray
    vphi_err: np.ndarray
    dist: np.ndarray
    plx_over_err: np.ndarray
    zp: np.ndarray
    meta: dict = field(default_factory=dict)


def load_fast(*, distance: str = "zp_parallax", n_mc: int = 200, seed: int = 3,
              cache: bool = True, r0=None, v_sun=None, table: Table | None = None) -> FastSample:
    """distance: 'zp_parallax' (1/(parallax - zero point), default),
    'raw_parallax' (1/parallax, as Deason et al. 2019 did with DR2), or
    'bj_geo' / 'bj_photogeo' (Bailer-Jones et al. 2021 medians)."""
    from config import R0_KPC, V_SUN_KMS

    r0 = R0_KPC if r0 is None else r0
    v_sun = tuple(V_SUN_KMS if v_sun is None else v_sun)
    key = f"fast_{distance}_{r0:.3f}_{'_'.join(f'{v:.2f}' for v in v_sun)}_{n_mc}_{seed}"
    path = DERIVED_DIR / f"{key}.npz"
    t = Table.read(GAIA_DIR / "fast.fits") if table is None else table
    zp = zero_point(t)
    plx = np.asarray(t["parallax"], float)
    if distance == "zp_parallax":
        plx_c = plx - zp
    elif distance == "raw_parallax":
        plx_c = plx.copy()
    else:
        plx_c = None
    if cache and path.exists():
        d = np.load(path)
        gc = {k[3:]: d[k] for k in d.files if k.startswith("gc_")}
        return FastSample(t, gc, d["speed_err"], d["vphi_err"], d["dist"], d["poe"], zp,
                          {"distance": distance, "r0": r0, "v_sun": v_sun})
    if plx_c is not None:
        dist = 1.0 / plx_c
    else:
        col = {"bj_geo": "r_med_geo", "bj_photogeo": "r_med_photogeo"}[distance]
        dist = np.asarray(t[col], float) / 1000.0
    ra, dec = np.asarray(t["ra"], float), np.asarray(t["dec"], float)
    pmra, pmdec = np.asarray(t["pmra"], float), np.asarray(t["pmdec"], float)
    rv = np.asarray(t["radial_velocity"], float)
    gc = C.to_galactocentric(ra, dec, dist, pmra, pmdec, rv, r0=r0, v_sun=v_sun)
    # Monte Carlo: parallax (zero point removed), proper motions, RV
    rng = np.random.default_rng(seed)
    tt = t.copy(copy_data=True)
    tt["parallax"] = plx - (zp if distance == "zp_parallax" else 0.0)
    speed_err = np.empty(len(t))
    vphi_err = np.empty(len(t))
    for lo in range(0, len(t), 20_000):
        sub = tt[lo:lo + 20_000]
        p, pa, pd, r = C.sample_astrometry(sub, n_mc, rng)
        if plx_c is None:  # scale BJ distance by the parallax draws' relative scatter
            dd = dist[lo:lo + 20_000][None] * (np.asarray(sub["parallax"], float)[None] / np.clip(p, 1e-3, None))
        else:
            dd = 1.0 / np.clip(p, 1e-3, None)
        g = C.to_galactocentric(ra[lo:lo + 20_000][None], dec[lo:lo + 20_000][None], dd, pa, pd, r,
                                r0=r0, v_sun=v_sun)
        speed_err[lo:lo + 20_000] = 0.5 * (np.percentile(g["speed"], 84, axis=0)
                                           - np.percentile(g["speed"], 16, axis=0))
        vphi_err[lo:lo + 20_000] = np.std(g["vphi"], axis=0)
    poe = (plx - (zp if distance == "zp_parallax" else 0.0)) / np.asarray(t["parallax_error"], float)
    if cache:
        np.savez(path, speed_err=speed_err, vphi_err=vphi_err, dist=dist, poe=poe,
                 **{f"gc_{k}": v for k, v in gc.items()})
    return FastSample(t, gc, speed_err, vphi_err, dist, poe, zp,
                      {"distance": distance, "r0": r0, "v_sun": v_sun})


@dataclass
class TailSelection:
    vmin: float = 300.0
    counter_rotating: bool = True  # v_phi < 0 (Deason et al. 2019)
    plx_over_err_min: float = 10.0  # sigma_parallax / parallax < 10 %
    max_dist_kpc: float = 3.0
    max_rel_speed_err: float = 1e9  # sigma_v / v
    ruwe_max: float = 1.4
    rv_nb_transits_min: int = 10  # Roche et al. (2024); Marchetti et al. (2022)
    # rv_expected_sig_to_noise >= 10 (Roche et al. 2024): faint DR3 stars with
    # low-S/N spectra produce spurious |RV| of 600-800 km/s (Katz et al. 2023);
    # with S/N >= 5 the four fastest 'counter-rotating' stars are of that kind
    rv_snr_min: float = 10.0
    exclude_ids: tuple = ()

    def mask(self, s: FastSample) -> np.ndarray:
        t = s.t
        m = (s.gc["speed"] > self.vmin) & (s.plx_over_err > self.plx_over_err_min)
        m &= (s.dist > 0) & (s.dist < self.max_dist_kpc)
        m &= s.speed_err < self.max_rel_speed_err * s.gc["speed"]
        m &= np.asarray(t["ruwe"], float) < self.ruwe_max
        m &= np.asarray(t["rv_nb_transits"], float) >= self.rv_nb_transits_min
        if self.rv_snr_min > 0:
            snr = np.asarray(t["rv_expected_sig_to_noise"], float)
            # the column is only filled for faint stars (G_RVS > 12); bright ones pass
            m &= ~(snr < self.rv_snr_min)
        if self.counter_rotating:
            m &= s.gc["vphi"] < 0.0
        if self.exclude_ids:
            m &= ~np.isin(np.asarray(t["source_id"], np.int64), np.asarray(self.exclude_ids, np.int64))
        return m


def fit_tail(s: FastSample, sel: TailSelection, *, vesc_grid=None, k_grid=None, eps=0.0,
             k_prior=(1.0, 2.5), vesc_prior: str = "inverse", gamma="auto", vc=229.0,
             r0=None) -> dict:
    """Grid posterior in (v_esc at r0, k).

    k_prior: (lo, hi) flat prior (default Deason et al. 2019's [1, 2.5], from
    the Auriga simulations) or None for flat over k_grid.
    vesc_prior: 'inverse' (P ~ 1/v_esc, as Deason et al.) or 'flat'.
    gamma: the escape speed scales as v_esc(r) = v_esc(r0) (r/r0)^(-gamma/2)
    over the sample. 'auto' uses the local logarithmic slope of any
    spherical potential, d ln v_esc / d ln r = -v_c^2 / v_esc^2, i.e.
    gamma = 2 v_c^2 / v_esc^2 (iterated once on the fitted v_esc); 0 or None
    keeps v_esc constant; a number fixes gamma.
    eps: fraction of 'outlier' stars drawn from a flat speed distribution."""
    from config import R0_KPC

    r0 = R0_KPC if r0 is None else r0
    vesc_grid = np.arange(400.0, 900.0, 1.0) if vesc_grid is None else vesc_grid
    if k_grid is None:
        k_grid = np.arange(k_prior[0], k_prior[1] + 1e-9, 0.05) if k_prior else np.arange(0.1, 8.01, 0.05)
    m = sel.mask(s)
    v, e, r = s.gc["speed"][m], s.speed_err[m], s.gc["r"][m]

    def run(g):
        scale = None if not g else (r / r0) ** (-g / 2.0)
        ll = EF.log_likelihood_grid(v, e, sel.vmin, vesc_grid, k_grid, eps=eps, scale=scale)
        lp = ll.copy()
        if k_prior is not None:
            lo, hi = k_prior
            lp[:, (k_grid < lo - 1e-9) | (k_grid > hi + 1e-9)] = -np.inf
        if vesc_prior == "inverse":
            lp -= np.log(vesc_grid)[:, None]
        return lp

    if gamma == "auto":
        g = 2 * vc**2 / 530.0**2
        lp = run(g)
        vs = EF.posterior_summary(vesc_grid, lp, 1)
        g = 2 * vc**2 / vs["median"] ** 2
        lp = run(g)
    else:
        g = gamma
        lp = run(g)
    vs = EF.posterior_summary(vesc_grid, lp, 1)
    ks = EF.posterior_summary(k_grid, lp, 0)
    return {"n": int(m.sum()), "vesc": vs, "k": ks, "vesc_grid": vesc_grid, "k_grid": k_grid,
            "logpost": lp, "speeds": v, "errors": e, "r": r, "mask": m, "gamma": g}
