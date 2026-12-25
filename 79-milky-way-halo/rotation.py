"""Route 1: the Milky Way's circular-velocity curve from red giants.

Stars in the disc do not move on circles: each has some random motion on top
of the rotation, and the random motion holds the population up against
gravity in part. The radial Jeans equation (Binney & Tremaine 2008, eq.
4.222a) says how much. For a steady, axisymmetric disc, at z = 0,

  v_c^2 = <v_phi^2> - <v_R^2> (1 + dln nu/dln R + dln <v_R^2>/dln R)
          - (R/nu) d(nu <v_R v_z>)/dz

where nu(R) is the density of the tracer stars and <.> are second moments
(mean square velocities, not dispersions). With an exponential disc
nu ~ exp(-R/h) the middle term is <v_R^2> (R/h - 1 + ...): the further out,
the more the random motions add to the mean rotation.

This module measures the moments in 0.5-kpc rings of red giants (APOGEE
DR17 spectra + Gaia DR3 proper motions + astroNN distances), solves the
equation ring by ring as Eilers et al. (2019) did, and builds an error
budget: bootstrap for the statistical part, and a ladder of alternative
choices for the systematic part (each kept as a vector over radius, so the
halo fits can treat each systematic as fully correlated across rings).
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from apogee import Giants
from coords import to_galactocentric
from config import R0_KPC, V_SUN_KMS, Z_SUN_KPC

#: Eilers et al. (2019)'s frame: R0 (GRAVITY 2018), z_sun, and the solar
#: motion (U toward the centre, V + Theta, W).
EILERS_FRAME = {"r0": 8.122, "z_sun": 0.025, "v_sun": (11.1, 245.8, 7.8)}
#: Ou et al. (2024)'s frame, as printed: "(v_x, v_y, v_z) ~ (5.1, 247.3, 7.8)".
OU_FRAME = {"r0": 8.178, "z_sun": 0.0208, "v_sun": (5.1, 247.3, 7.8)}
#: This project's frame (config.py; astropy's v4.0 defaults).
OUR_FRAME = {"r0": R0_KPC, "z_sun": Z_SUN_KPC, "v_sun": tuple(V_SUN_KMS)}


@dataclass(frozen=True)
class Selection:
    """Cuts of Eilers et al. (2019), section 2.2, unless noted."""
    logg_min: float = 0.0
    logg_max: float = 2.2
    alpha_max: float = 0.12  # [alpha/M] < 0.12: the low-alpha (thin) disc
    wedge_deg: float = 30.0  # |phi| < 30 deg: a 60-degree wedge around the Sun-centre line
    z_max: float = 0.5  # |z| < 0.5 kpc ...
    z_angle_deg: float = 6.0  # ... or within 6 degrees of the plane seen from the centre
    vz_max: float = 100.0  # |v_z| < 100 km/s removes halo stars
    vz_one_sided: bool = False  # Eilers et al.'s code applies v_z < 100 only
    rel_dist_err_max: float = 0.25
    r_min: float = 5.0
    r_max: float = 25.5
    phi_side: int = 0  # +1 / -1: only one half of the wedge (systematics test)
    z_side: int = 0  # +1 / -1: only north / south of the plane

    def mask(self, g: Giants, k: dict) -> np.ndarray:
        m = (g.logg > self.logg_min) & (g.logg < self.logg_max)
        if self.alpha_max is not None:
            m &= np.isfinite(g.alpha_m) & (g.alpha_m < self.alpha_max)
        phi = np.degrees(k["phi"])
        m &= np.abs(phi) < self.wedge_deg
        m &= (np.abs(k["z"]) < self.z_max) | (np.abs(k["z"]) < k["R"] * np.tan(np.radians(self.z_angle_deg)))
        m &= (k["vz"] if self.vz_one_sided else np.abs(k["vz"])) < self.vz_max
        m &= g.dist_err < self.rel_dist_err_max * g.dist
        m &= (k["R"] > self.r_min) & (k["R"] < self.r_max)
        if self.phi_side:
            m &= np.sign(phi) == self.phi_side
        if self.z_side:
            m &= np.sign(k["z"]) == self.z_side
        return m


def kinematics(g: Giants, frame: dict, *, dist_scale: float = 1.0) -> dict:
    """Galactocentric cylindrical positions and velocities."""
    d = g.dist * dist_scale
    k = to_galactocentric(g.ra, g.dec, d, g.pmra, g.pmdec, g.rv, **frame)
    return {key: k[key] for key in ("R", "phi", "z", "vR", "vphi", "vz")}


def add_error_variances(k: dict, g: Giants, frame: dict, m: np.ndarray, *, dist_scale: float = 1.0,
                        n_mc: int = 64, seed: int = 7) -> dict:
    """The measurement variance of v_R, v_phi and v_z for the stars in m
    (NaN elsewhere), from Monte Carlo draws of distance (Gaussian, kept
    above 10 pc), proper motions and radial velocity (APOGEE's error; 0.1
    km/s where missing). Proper-motion correlations are not in the APOGEE
    table and are ignored."""
    gs = g.subset(m)
    rng = np.random.default_rng(seed)
    shape = (n_mc, len(gs))
    d = gs.dist * dist_scale
    dd = np.maximum(d + rng.standard_normal(shape) * gs.dist_err * dist_scale, 0.01)
    pa = gs.pmra + rng.standard_normal(shape) * gs.pmra_err
    pd = gs.pmdec + rng.standard_normal(shape) * gs.pmdec_err
    rv = gs.rv + rng.standard_normal(shape) * np.nan_to_num(gs.rv_err, nan=0.1)
    km = to_galactocentric(gs.ra[None, :], gs.dec[None, :], dd, pa, pd, rv, **frame)
    for key in ("vR", "vphi", "vz"):
        full = np.full(len(g), np.nan)
        full[m] = km[key].var(axis=0)
        k["var_" + key] = full
    return k


@dataclass
class Rings:
    """Second moments of the velocity in rings of radius, with bootstrap
    draws (axis 0) for each."""
    edges: np.ndarray
    n: np.ndarray
    R: np.ndarray  # mean radius of the stars in the ring
    vR2: np.ndarray
    vphi2: np.ndarray
    vz2: np.ndarray
    vRvz_slope: np.ndarray  # d<v_R v_z>/dz, (km/s)^2 per kpc
    boot_vR2: np.ndarray
    boot_vphi2: np.ndarray
    boot_slope: np.ndarray

    @property
    def slope_weights(self) -> np.ndarray:
        """Inverse bootstrap variance of the <v_R v_z> slope per ring."""
        var = np.nanvar(self.boot_slope, axis=0)
        w = 1.0 / var
        return np.where(np.isfinite(w) & (w > 0) & np.isfinite(self.vRvz_slope), w, 0.0)

    @property
    def gradient_weights(self) -> np.ndarray:
        """Inverse variance of ln <v_R^2> per ring, from the bootstrap: the
        weights of the smooth fit (empty rings get 0)."""
        var = np.nanvar(self.boot_vR2, axis=0)
        w = self.vR2**2 / var
        return np.where(np.isfinite(w) & (w > 0), w, 0.0)


def rings(k: dict, m: np.ndarray, *, edges=None, min_stars: int = 5, deconvolve: bool = True,
          n_boot: int = 200, seed: int = 11) -> Rings:
    if edges is None:
        edges = np.arange(5.0, 26.01, 0.5)
    rng = np.random.default_rng(seed)
    R = k["R"][m]
    vR, vphi, vz, z = k["vR"][m], k["vphi"][m], k["vz"][m], k["z"][m]
    eR = k["var_vR"][m] if deconvolve else np.zeros_like(R)
    ephi = k["var_vphi"][m] if deconvolve else np.zeros_like(R)
    ez = k["var_vz"][m] if deconvolve else np.zeros_like(R)
    ib = np.digitize(R, edges) - 1
    nb = len(edges) - 1
    cols = {key: np.full(nb, np.nan) for key in ("R", "vR2", "vphi2", "vz2", "slope")}
    boots = {key: np.full((n_boot, nb), np.nan) for key in ("vR2", "vphi2", "slope")}
    n = np.zeros(nb, int)
    for b in range(nb):
        idx = np.flatnonzero(ib == b)
        n[b] = len(idx)
        if len(idx) < min_stars:
            continue

        def moments(j):
            s_vR2 = np.mean(vR[j] ** 2 - eR[j])
            s_vphi2 = np.mean(vphi[j] ** 2 - ephi[j])
            zz = z[j]
            slope = np.sum(zz * vR[j] * vz[j]) / np.sum(zz * zz)  # <v_R v_z> = a z
            return s_vR2, s_vphi2, slope

        cols["R"][b] = R[idx].mean()
        cols["vR2"][b], cols["vphi2"][b], cols["slope"][b] = moments(idx)
        cols["vz2"][b] = np.mean(vz[idx] ** 2 - ez[idx])
        draws = rng.integers(0, len(idx), size=(n_boot, len(idx)))
        for t in range(n_boot):
            boots["vR2"][t, b], boots["vphi2"][t, b], boots["slope"][t, b] = moments(idx[draws[t]])
    return Rings(edges, n, cols["R"], cols["vR2"], cols["vphi2"], cols["vz2"], cols["slope"],
                 boots["vR2"], boots["vphi2"], boots["slope"])


def fit_dispersion_gradient(R, vR2, w=None, model: str = "exp") -> tuple[float, float]:
    """Smooth model of <v_R^2>(R): 'exp' fits <v_R^2> = A exp(-R/h) and
    returns (A, h); 'power' fits <v_R^2> = A (R/8)^p and returns (A, p).
    Weighted least squares in log space."""
    ok = np.isfinite(R) & np.isfinite(vR2) & (vR2 > 0)
    x = R[ok] if model == "exp" else np.log(R[ok] / 8.0)
    y = np.log(vR2[ok])
    ww = np.ones_like(x) if w is None else w[ok]
    A = np.vstack([np.ones_like(x), x]).T * np.sqrt(ww)[:, None]
    coef = np.linalg.lstsq(A, y * np.sqrt(ww), rcond=None)[0]
    if model == "exp":
        return float(np.exp(coef[0])), float(-1.0 / coef[1])
    return float(np.exp(coef[0])), float(coef[1])


@dataclass(frozen=True)
class JeansChoice:
    h_nu: float = 3.0  # tracer scale length, kpc (Eilers et al.: 3 kpc; Bovy & Rix 2013)
    vr2_model: str = "exp"
    cross_term: bool = False
    eilers_convention: bool = False  # fit sqrt<v_R^2> and use -R/h (their slip)


def jeans_vc(rg: Rings, ch: JeansChoice, *, vR2=None, vphi2=None, slope=None) -> np.ndarray:
    """Circular velocity in each ring (NaN where the ring is empty)."""
    vR2 = rg.vR2 if vR2 is None else vR2
    vphi2 = rg.vphi2 if vphi2 is None else vphi2
    slope = rg.vRvz_slope if slope is None else slope
    R = rg.R
    w = rg.gradient_weights
    ok = np.isfinite(R) & np.isfinite(vR2) & (vR2 > 0) & (w > 0)
    if ch.eilers_convention:
        # Eilers et al.: sqrt(<v_R^2>) ~ exp(-R/h), derivative taken as -R/h
        _, h = fit_dispersion_gradient(R[ok], np.sqrt(vR2[ok]), w[ok])
        dlns = -R / h
    elif ch.vr2_model == "exp":
        _, h = fit_dispersion_gradient(R[ok], vR2[ok], w[ok])
        dlns = -R / h
    else:
        _, p = fit_dispersion_gradient(R[ok], vR2[ok], w[ok], model="power")
        dlns = np.full_like(R, p)
    vc2 = vphi2 - vR2 * (1.0 - R / ch.h_nu + dlns)
    if ch.cross_term:
        vc2 = vc2 - R * smooth_slope(R, slope, rg.slope_weights)
    return np.sqrt(np.clip(vc2, 0.0, None))


def smooth_slope(R, slope, w, deg: int = 2) -> np.ndarray:
    """d<v_R v_z>/dz is noisy in sparse rings: a weighted quadratic in R."""
    ok = np.isfinite(R) & np.isfinite(slope) & (w > 0)
    coef = np.polyfit(R[ok], slope[ok], deg, w=np.sqrt(w[ok]))
    return np.polyval(coef, R)


def jeans_with_errors(rg: Rings, ch: JeansChoice) -> dict:
    """Central curve and bootstrap percentiles (each bootstrap draw refits
    the dispersion gradient)."""
    vc = jeans_vc(rg, ch)
    boot = np.array([jeans_vc(rg, ch, vR2=rg.boot_vR2[t], vphi2=rg.boot_vphi2[t], slope=rg.boot_slope[t])
                     for t in range(rg.boot_vR2.shape[0])])
    lo, med, hi = np.nanpercentile(boot, [15.865, 50.0, 84.135], axis=0)
    return {"R": rg.R, "vc": vc, "minus": vc - lo, "plus": hi - vc, "boot_median": med, "n": rg.n,
            "boot": boot}


def intrinsic_scatter(R, vc, err, model_vc) -> float:
    """The extra scatter s that makes chi^2 = dof about a smooth model:
    sum r^2 / (err^2 + s^2) = n - 2. Real wiggles (spiral arms, the bar's
    resonances, ongoing disequilibrium) that no smooth halo model follows."""
    from scipy.optimize import brentq

    ok = np.isfinite(R) & np.isfinite(vc) & np.isfinite(model_vc)
    r = vc[ok] - model_vc[ok]
    dof = ok.sum() - 2
    f = lambda s: np.sum(r**2 / (err[ok] ** 2 + s**2)) - dof
    return 0.0 if f(0.0) <= 0 else float(brentq(f, 0.0, 100.0))


def linear_fit(R, vc, err, *, r0: float, rmin=5.0, rmax=25.0, cov=None) -> dict:
    """v_c(R) = v0 + beta (R - r0), weighted least squares (or GLS with cov)."""
    ok = np.isfinite(R) & np.isfinite(vc) & (R > rmin) & (R < rmax)
    X = np.vstack([np.ones(ok.sum()), R[ok] - r0]).T
    if cov is None:
        Ci = np.diag(1.0 / err[ok] ** 2)
    else:
        Ci = np.linalg.inv(cov[np.ix_(ok, ok)])
    F = X.T @ Ci @ X
    coef = np.linalg.solve(F, X.T @ Ci @ vc[ok])
    C = np.linalg.inv(F)
    resid = vc[ok] - X @ coef
    chi2 = float(resid @ Ci @ resid)
    return {"v0": float(coef[0]), "v0_err": float(np.sqrt(C[0, 0])), "slope": float(coef[1]),
            "slope_err": float(np.sqrt(C[1, 1])), "chi2": chi2, "dof": int(ok.sum() - 2)}
