"""The local dark-matter density from the vertical motions of disc stars.

Stars bobbing up and down through the disc feel its vertical pull. For a
population in a steady state, the vertical Jeans equation links that pull,
K_z = -dPhi/dz, to how fast the population's density nu(z) falls with height
and how its vertical velocity dispersion sigma_z(z) changes:

    K_z(z) = (1/nu) d(nu sigma_z^2)/dz  +  T(z),

where T(z) = (1/(R nu)) d(R nu sigma_Rz)/dR is the "tilt" term (the velocity
ellipsoid tips towards the Galactic centre above the plane). Gauss's law
turns the pull into the mass per unit area between -z and +z:

    Sigma(z) = |K_z(z)| / (2 pi G)  +  2 z Delta_rho,
    Delta_rho = (v_c / (2 pi G R)) dv_c/dR   (the rotation-curve term:
                negative for a gently falling curve).

Subtracting the stars and gas, Sigma_b(z), leaves the dark matter:
rho_DM = [Sigma(z) - Sigma_b(z)] / (2 z), with z = 1.1 kpc as is customary.

This module measures nu(z), sigma_z^2(z) and sigma_Rz(z) for a tracer
population in height bins, fits smooth curves to them, and evaluates the
Jeans equation. Errors come from bootstrapping the stars.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy import optimize

from config import G_KPC, R0_KPC

# Units: K_z in (km/s)^2/kpc and G = 4.3009e-6 kpc (km/s)^2/Msun, so
# |K_z| / (2 pi G) is in Msun/kpc^2; divide by 1e6 for Msun/pc^2.


def sigma_from_kz(kz_abs):
    """|K_z| in (km/s)^2/kpc -> Msun/pc^2."""
    return np.asarray(kz_abs) / (2 * math.pi * G_KPC) / 1e6


def delta_rho_rc(vc: float, dvc_dR: float, R: float = R0_KPC) -> float:
    """Rotation-curve term (v_c / (2 pi G R)) dv_c/dR in Msun/pc^3."""
    return vc * dvc_dR / (2 * math.pi * G_KPC * R) / 1e9


# --------------------------------------------------------------------------
# Binned moments
# --------------------------------------------------------------------------

@dataclass
class Moments:
    z_mid: np.ndarray  # |z| bin centres (kpc), per hemisphere
    edges: np.ndarray
    counts: np.ndarray
    volume: np.ndarray  # effective volume (kpc^3)
    nu: np.ndarray  # stars / kpc^3
    nu_err: np.ndarray
    n_rv: np.ndarray
    vz_mean: np.ndarray
    s2z: np.ndarray  # sigma_z^2, measurement errors removed
    s2z_err: np.ndarray
    sRz: np.ndarray  # <v_R v_z> - <v_R><v_z>
    sRz_err: np.ndarray
    meta: dict = field(default_factory=dict)


def _weighted_var(v, e2):
    m = np.mean(v)
    var = np.mean((v - m) ** 2) - np.mean(e2)
    return m, var


def moments(z, vR, vz, err_vz, err_vR, has_rv, edges, volume, *, n_boot: int = 200, seed: int = 1,
            sign: int = +1) -> Moments:
    """Moments in |z| bins for one hemisphere (sign = +1 north, -1 south).
    vz is flipped for the south so that both hemispheres read 'away from
    the plane' positive; sigma_Rz flips sign too (it is odd in z)."""
    rng = np.random.default_rng(seed)
    az = sign * z
    sel_h = az > 0
    nb = len(edges) - 1
    counts = np.histogram(az[sel_h], edges)[0].astype(float)
    nu = counts / volume
    nu_err = np.sqrt(np.maximum(counts, 1)) / volume
    vz_mean, s2z, s2z_err, sRz, sRz_err, n_rv = (np.full(nb, np.nan) for _ in range(6))
    idx_bin = np.digitize(az, edges) - 1
    for i in range(nb):
        m = sel_h & has_rv & (idx_bin == i)
        n = int(m.sum())
        n_rv[i] = n
        if n < 20:
            continue
        w = sign * vz[m]
        r = vR[m]
        ez2 = err_vz[m] ** 2
        mean_z, var_z = _weighted_var(w, ez2)
        vz_mean[i], s2z[i] = mean_z, var_z
        sRz[i] = np.mean((r - r.mean()) * (w - mean_z))
        if n_boot > 0:
            bs_var, bs_cov = np.empty(n_boot), np.empty(n_boot)
            for b in range(n_boot):
                j = rng.integers(0, n, n)
                ww, rr = w[j], r[j]
                bs_var[b] = np.var(ww) - np.mean(ez2[j])
                bs_cov[b] = np.mean((rr - rr.mean()) * (ww - ww.mean()))
            s2z_err[i] = np.std(bs_var)
            sRz_err[i] = np.std(bs_cov)
        else:  # large-sample formulae: var(s^2) = (m4 - s^4)/n, var(cov) = var(xy)/n
            dw, dr = w - mean_z, r - r.mean()
            s2z_err[i] = math.sqrt(max(np.mean(dw**4) - np.mean(dw**2) ** 2, 1e-12) / n)
            sRz_err[i] = math.sqrt(max(np.var(dw * dr), 1e-12) / n)
    return Moments(0.5 * (edges[1:] + edges[:-1]), np.asarray(edges), counts, volume, nu, nu_err,
                   n_rv, vz_mean, s2z, s2z_err, sRz, sRz_err, {"sign": sign})


# --------------------------------------------------------------------------
# Smooth fits and the Jeans equation
# --------------------------------------------------------------------------

def nu_model(z, p):
    """Two exponentials in |z| (a thin and a thick component)."""
    ln_n1, h1, ln_f, h2 = p
    return np.exp(ln_n1) * (np.exp(-z / h1) + np.exp(ln_f) * np.exp(-z / h2))


def dlnnu_dz(z, p):
    ln_n1, h1, ln_f, h2 = p
    a, b = np.exp(-z / h1), np.exp(ln_f) * np.exp(-z / h2)
    return -(a / h1 + b / h2) / (a + b)


def fit_nu(mo: Moments, zlo: float, zhi: float):
    """Poisson maximum likelihood on the counts in [zlo, zhi]."""
    m = (mo.z_mid > zlo) & (mo.z_mid < zhi) & (mo.counts > 0)
    zc, N, V = mo.z_mid[m], mo.counts[m], mo.volume[m]
    # integrate the model over each bin with 5-point Gauss-Legendre
    lo, hi = mo.edges[:-1][m], mo.edges[1:][m]
    xg, wg = np.polynomial.legendre.leggauss(5)
    zz = 0.5 * (hi - lo)[:, None] * xg[None, :] + 0.5 * (hi + lo)[:, None]

    def nll(p):
        if not (0.05 < p[1] < 1.0 and 0.3 < p[3] < 3.0 and p[3] > p[1] and -8 < p[2] < 3):
            return 1e30
        mean_nu = (nu_model(zz, p) * wg[None, :]).sum(1) / 2.0
        lam = mean_nu * V
        return float(np.sum(lam - N * np.log(lam)))

    n0 = N[0] / V[0]
    best = None
    for h1 in (0.2, 0.3, 0.4):
        for h2 in (0.8, 1.0, 1.4):
            for lf in (-3.0, -2.0, -1.0):
                x0 = [math.log(n0) + zc[0] / h1, h1, lf, h2]
                r = optimize.minimize(nll, x0, method="Nelder-Mead",
                                      options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 20000})
                if best is None or r.fun < best.fun:
                    best = r
    return best.x


def fit_poly(x, y, yerr, deg, zero_at_origin=False):
    """Weighted least squares polynomial in x (optionally without a constant)."""
    m = np.isfinite(y) & np.isfinite(yerr) & (yerr > 0)
    x, y, w = x[m], y[m], 1.0 / yerr[m]
    powers = np.arange(1 if zero_at_origin else 0, deg + 1)
    A = x[:, None] ** powers[None, :]
    coef, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)
    return powers, coef


def poly_eval(z, powers, coef, deriv=0):
    z = np.asarray(z, float)
    out = np.zeros_like(z)
    for p, c in zip(powers, coef):
        if deriv == 0:
            out = out + c * z**p
        elif p >= 1:
            out = out + c * p * z ** (p - 1)
    return out


@dataclass
class JeansFit:
    p_nu: np.ndarray
    s2_powers: np.ndarray
    s2_coef: np.ndarray
    rz_powers: np.ndarray
    rz_coef: np.ndarray
    tilt_factor: float  # 1/R - 1/h_nu - 1/h_Rz (1/kpc)

    def kz_abs(self, z):
        """|K_z| in (km/s)^2/kpc, i.e. -[(1/nu) d(nu sigma_z^2)/dz + T(z)] above the plane."""
        s2 = poly_eval(z, self.s2_powers, self.s2_coef)
        ds2 = poly_eval(z, self.s2_powers, self.s2_coef, deriv=1)
        jeans = s2 * dlnnu_dz(z, self.p_nu) + ds2
        tilt = poly_eval(z, self.rz_powers, self.rz_coef) * self.tilt_factor
        return -(jeans + tilt)

    def sigma(self, z, delta_rho=0.0):
        """Sigma(<|z|) in Msun/pc^2 including the rotation-curve term."""
        return sigma_from_kz(self.kz_abs(z)) + 2.0 * np.asarray(z) * 1e3 * delta_rho


def tilt_factor(R: float = R0_KPC, h_nu: float = 2.5, h_rz: float = 2.5) -> float:
    """For nu ~ exp(-R/h_nu) and sigma_Rz ~ exp(-R/h_rz):
    (1/(R nu)) d(R nu sigma_Rz)/dR = sigma_Rz (1/R - 1/h_nu - 1/h_rz)."""
    return 1.0 / R - 1.0 / h_nu - 1.0 / h_rz


def fit_jeans(mo: Moments, *, zlo: float = 0.2, zhi: float = 1.6, s2_deg: int = 2, rz_deg: int = 2,
              tilt: float | None = None) -> JeansFit:
    p_nu = fit_nu(mo, zlo, zhi)
    m = (mo.z_mid > zlo) & (mo.z_mid < zhi)
    s2p, s2c = fit_poly(mo.z_mid[m], mo.s2z[m], mo.s2z_err[m], s2_deg)
    rzp, rzc = fit_poly(mo.z_mid[m], mo.sRz[m], mo.sRz_err[m], rz_deg, zero_at_origin=True)
    return JeansFit(p_nu, s2p, s2c, rzp, rzc, tilt_factor() if tilt is None else tilt)


# --------------------------------------------------------------------------
# The integrated Jeans equation (no derivatives of noisy data)
# --------------------------------------------------------------------------
#
# Differentiating fitted curves at one height turned out to be fragile in
# mock tests (biases of 5-40 % depending on the fitting functions). The
# integrated form is robust: for z > 0
#
#   nu(z) sigma_z^2(z) = C + int_z^ztop nu(z') [ |K_z(z')| + T(z') ] dz',
#
# with C = nu sigma_z^2 at the top of the fitted range. Given nu(z) (a smooth
# fit to the star counts) and a model for the force, it predicts sigma_z^2
# in every bin. The force model is the classic one of Kuijken & Gilmore
# (1989): a disc of column Sigma_D and half-thickness D plus a layer of
# constant density rho_h (dark matter and anything else spread smoothly):
#
#   |K_z| = 2 pi G [ Sigma_D z / sqrt(z^2 + D^2) + 2 rho_h z ].

KZ_UNIT = 2 * math.pi * G_KPC * 1e6  # (km/s)^2/kpc per Msun/pc^2


def kz_kg(z, sigma_d, d, rho_h):
    z = np.asarray(z, float)
    return KZ_UNIT * (sigma_d * z / np.sqrt(z * z + d * d) + 2.0 * rho_h * z * 1e3)


def smooth_lognu(mo: Moments, zlo: float, zhi: float):
    """A smoothing spline through ln(nu) (weights from Poisson errors,
    smoothing chosen by generalised cross-validation)."""
    from scipy.interpolate import make_smoothing_spline

    m = (mo.z_mid > zlo - 0.15) & (mo.z_mid < zhi + 0.15) & (mo.counts > 0)
    y = np.log(mo.nu[m])
    w = mo.counts[m]  # 1/var of ln N
    return make_smoothing_spline(mo.z_mid[m], y, w=w)


@dataclass
class IntegratedFit:
    params: np.ndarray  # Sigma_D, D, rho_h, C
    chi2: float
    ndof: int
    z_fit: np.ndarray
    s2_model: np.ndarray
    lognu: object
    rz_powers: np.ndarray
    rz_coef: np.ndarray
    tilt_factor: float

    def kz_abs(self, z):
        return kz_kg(z, *self.params[:3])

    def sigma(self, z, delta_rho=0.0):
        """Sigma(<|z|) (Msun/pc^2) including the rotation-curve term."""
        return self.kz_abs(z) / KZ_UNIT + 2.0 * np.asarray(z) * 1e3 * delta_rho


def fit_integrated(mo: Moments, *, zlo: float = 0.2, zhi: float = 1.6, rz_deg: int = 2,
                   tilt: float | None = None, n_grid: int = 400) -> IntegratedFit:
    from scipy.integrate import cumulative_trapezoid

    lognu = smooth_lognu(mo, zlo, zhi)
    m = (mo.z_mid > zlo) & (mo.z_mid < zhi) & np.isfinite(mo.s2z) & (mo.s2z_err > 0)
    zb, s2, e2 = mo.z_mid[m], mo.s2z[m], mo.s2z_err[m]
    rzp, rzc = fit_poly(mo.z_mid[m], mo.sRz[m], mo.sRz_err[m], rz_deg, zero_at_origin=True)
    tf = tilt_factor() if tilt is None else tilt
    zg = np.linspace(zb.min(), zhi, n_grid)
    nug = np.exp(lognu(zg))
    tg = poly_eval(zg, rzp, rzc) * tf
    nub = np.exp(lognu(zb))

    def predict(p):
        integrand = nug * (kz_kg(zg, *p[:3]) + tg)
        cum = cumulative_trapezoid(integrand, zg, initial=0.0)
        above = cum[-1] - cum  # int_z^zhi
        return (p[3] + np.interp(zb, zg, above)) / nub

    def resid(p):
        return (predict(p) - s2) / e2

    c0 = float(np.exp(lognu(zhi)) * s2[-1])
    best = None
    # rho_h >= 0: with a negative constant density the force K_z turns over
    # above ~1.3 kpc (negative total density there). The northern giants'
    # unconstrained fit did exactly that (Sigma_D at its 300 bound, rho_h =
    # -0.046) while Sigma(1.1) moved by only 0.2 Msun/pc^2.
    for d0 in (0.1, 0.25, 0.5):
        r = optimize.least_squares(resid, [50.0, d0, 0.01, c0],
                                   bounds=([0.0, 0.005, 0.0, 0.0], [300.0, 2.0, 0.2, np.inf]),
                                   x_scale=[10.0, 0.1, 0.005, c0], max_nfev=20000)
        if best is None or r.cost < best.cost:
            best = r
    return IntegratedFit(best.x, float(2 * best.cost), int(m.sum() - 4), zb, predict(best.x), lognu,
                         rzp, rzc, tf)


# --------------------------------------------------------------------------
# Baryons: McKee, Parravano & Hollenbach (2015)
# --------------------------------------------------------------------------

MCKEE15_SIGMA_B_11 = (43.8, 3.4)  # Msun/pc^2 within |z| < 1.1 kpc (their Table 4)
MCKEE15_SIGMA_B_TOT = (47.1, 3.4)


def mckee15_sigma_b(z_kpc):
    """Baryonic column within |z| (Msun/pc^2) from McKee et al. (2015)'s
    component profiles: stars (Table 2) as exponentials with the listed
    midplane density and Sigma = 2 rho0 h; gas (Table 3) with its Gaussian
    and exponential layers (H nuclei x 1.4 for helium). Reproduces their
    totals 33.4 (stars + remnants) and 13.7 (gas) -> 47.1 at infinity and
    ~43.8 within 1.1 kpc."""
    z = np.asarray(z_kpc, float) * 1000.0  # pc
    mH = 0.024728 * 1.4  # Msun/pc^3 per H atom/cm^3, x1.4 for He and metals
    out = np.zeros_like(z)
    # stars and remnants: (Sigma, h) with Sigma = 2 rho0 h
    stars = [(0.5, 140), (0.8, 236), (2.2, 384), (5.8, 400), (17.3, 400), (0.4, 344),
             (1.2, 400), (4.9, 430), (0.2, 400), (0.1, 400)]
    for S, h in stars:
        out = out + S * (1.0 - np.exp(-z / h))
    # gas: Gaussian layers n0 exp(-(z/h)^2): column within |z| = n0 h sqrt(pi) erf(z/h)
    from scipy.special import erf

    for n0, h in [(0.15, 105), (0.80, 127), (0.13, 318)]:
        out = out + mH * n0 * h * math.sqrt(math.pi) * erf(z / h)
    for n0, h in [(0.077, 403), (0.0154, 1590)]:
        out = out + 2 * mH * n0 * h * (1.0 - np.exp(-z / h))
    return out
