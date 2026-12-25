"""Hydrogen absorption between a distant galaxy and us: what makes the Lyman break.

Three pieces, all in the observed frame:

* ``inoue14``: the mean transmission of the intergalactic medium (Lyman-alpha
  forest, Lyman-limit systems, DLAs) of Inoue et al. (2014), their analytic
  equations (20)-(21) and (25)-(29) with their Table 2 coefficients. At z > 7
  it is zero blueward of Lyman-alpha: the break is total.
* ``damping_wing``: before reionization finished the intergalactic hydrogen was
  neutral, and so much of it lies in front of a z > 10 galaxy that the
  Lorentzian wing of the Lyman-alpha line absorbs light *redward* of the line
  too (Miralda-Escude 1998, with the Rayleigh-corrected cross-section; the
  integral I(x) below is checked by differentiation in test_physics.py).
* ``dla``: a dense neutral cloud in or next to the galaxy itself (N_HI up to
  ~1e23 cm^-2), with a Voigt profile.

Both wings push the apparent break redward, so a redshift read off the break
alone comes out too high; that is the gap between JADES-GS-z14-0's break
redshift (14.32) and its oxygen line (14.18).
"""

from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
from scipy.special import voigt_profile  # noqa: E402

import config as C  # noqa: E402

LYA_A = 1215.670             # Angstrom (vacuum)
LYMAN_LIMIT_A = 911.8        # Inoue et al. 2014's lambda_L
LAMBDA_ALPHA_S = 6.2649e8    # Lyman-alpha Einstein A (s^-1)
F_ALPHA = 0.4164
C_CGS = 2.99792458e10
NU_ALPHA = C_CGS / (LYA_A * 1e-8)
#: pi e^2 / (m_e c), cm^2 Hz
PI_E2_MEC = 0.026540
#: R_alpha = Lambda / (4 pi nu_alpha)
R_ALPHA = LAMBDA_ALPHA_S / (4.0 * np.pi * NU_ALPHA)


@lru_cache(maxsize=1)
def _coefficients():
    laf = np.loadtxt(C.RAW_DIR / "igm" / "LAFcoeff.txt")
    dla = np.loadtxt(C.RAW_DIR / "igm" / "DLAcoeff.txt")
    return laf, dla


def _tau_ls(lam, zs):
    laf, dla = _coefficients()
    tau = np.zeros_like(lam)
    for row in laf:
        lj, a1, a2, a3 = row[1:5]
        m = (lam > lj) & (lam < lj * (1.0 + zs))
        r = lam[m] / lj
        t = np.where(r < 2.2, a1 * r ** 1.2, np.where(r < 5.7, a2 * r ** 3.7, a3 * r ** 5.5))
        tau[m] += t
    for row in dla:
        lj, a1, a2 = row[1:4]
        m = (lam > lj) & (lam < lj * (1.0 + zs))
        r = lam[m] / lj
        tau[m] += np.where(r < 3.0, a1 * r ** 2.0, a2 * r ** 3.0)
    return tau


def _tau_lc_laf(lam, zs):
    r = lam / LYMAN_LIMIT_A
    tau = np.zeros_like(lam)
    m = lam < LYMAN_LIMIT_A * (1.0 + zs)
    if zs < 1.2:
        tau[m] = 0.325 * (r[m] ** 1.2 - (1.0 + zs) ** -0.9 * r[m] ** 2.1)
    elif zs < 4.7:
        a = m & (r < 2.2)
        b = m & (r >= 2.2)
        tau[a] = 2.55e-2 * (1 + zs) ** 1.6 * r[a] ** 2.1 + 0.325 * r[a] ** 1.2 - 0.250 * r[a] ** 2.1
        tau[b] = 2.55e-2 * ((1 + zs) ** 1.6 * r[b] ** 2.1 - r[b] ** 3.7)
    else:
        a = m & (r < 2.2)
        b = m & (r >= 2.2) & (r < 5.7)
        c = m & (r >= 5.7)
        tau[a] = (5.22e-4 * (1 + zs) ** 3.4 * r[a] ** 2.1 + 0.325 * r[a] ** 1.2
                  - 3.14e-2 * r[a] ** 2.1)
        tau[b] = (5.22e-4 * (1 + zs) ** 3.4 * r[b] ** 2.1 + 0.218 * r[b] ** 2.1
                  - 2.55e-2 * r[b] ** 3.7)
        tau[c] = 5.22e-4 * ((1 + zs) ** 3.4 * r[c] ** 2.1 - r[c] ** 5.5)
    return tau


def _tau_lc_dla(lam, zs):
    r = lam / LYMAN_LIMIT_A
    tau = np.zeros_like(lam)
    m = lam < LYMAN_LIMIT_A * (1.0 + zs)
    if zs < 2.0:
        tau[m] = (0.211 * (1 + zs) ** 2.0 - 7.66e-2 * (1 + zs) ** 2.3 * r[m] ** -0.3
                  - 0.135 * r[m] ** 2.0)
    else:
        a = m & (r < 3.0)
        b = m & (r >= 3.0)
        tau[a] = (0.634 + 4.70e-2 * (1 + zs) ** 3.0 - 1.78e-2 * (1 + zs) ** 3.3 * r[a] ** -0.3
                  - 0.135 * r[a] ** 2.0 - 0.291 * r[a] ** -0.3)
        tau[b] = (4.70e-2 * (1 + zs) ** 3.0 - 1.78e-2 * (1 + zs) ** 3.3 * r[b] ** -0.3
                  - 2.92e-2 * r[b] ** 3.0)
    return tau


def inoue14(lam_obs_A, zs: float) -> np.ndarray:
    """Mean IGM transmission exp(-tau) at observed wavelengths (Angstrom), source z."""
    lam = np.atleast_1d(np.asarray(lam_obs_A, float))
    tau = _tau_ls(lam, zs) + _tau_lc_laf(lam, zs) + _tau_lc_dla(lam, zs)
    return np.exp(-np.clip(tau, 0.0, 700.0))


# --- Neutral IGM damping wing --------------------------------------------------------------

def _I(x):
    """Integral of x^(9/2) / (1-x)^2 dx (Miralda-Escude 1998, eq. 12)."""
    sx = np.sqrt(x)
    return (x ** 4.5 / (1.0 - x) + 9.0 / 7.0 * x ** 3.5 + 9.0 / 5.0 * x ** 2.5 + 3.0 * x ** 1.5
            + 9.0 * sx - 4.5 * np.log((1.0 + sx) / (1.0 - sx)))


def tau_gp(z, cosmo, x_hi: float = 1.0, y_p: float = 0.245) -> np.ndarray:
    """Gunn-Peterson optical depth of a uniform IGM with neutral fraction x_hi,
    tau = (pi e^2 f / m_e c) n_HI lambda_alpha / H(z), from first principles."""
    from cosmology import MPC_KM
    z = np.asarray(z, float)
    rho_crit_h2 = 1.87847e-29                         # g cm^-3 h^-2
    omega_b_h2 = getattr(cosmo, "omega_b_h2", 0.02221)
    n_h0 = (1.0 - y_p) * omega_b_h2 * rho_crit_h2 / 1.67262192e-24
    n_hi = x_hi * n_h0 * (1.0 + z) ** 3
    hz = cosmo.H0 / MPC_KM * cosmo.E(z)               # s^-1
    return PI_E2_MEC * F_ALPHA * n_hi * (LYA_A * 1e-8) / hz


def damping_wing(lam_obs_A, zs: float, cosmo, z_end: float = 6.0, x_hi: float = 1.0):
    """Transmission redward of Lyman-alpha through a neutral IGM from z_end to zs.

    Matter-dominated scaling tau_GP ~ (1+z)^(3/2) (Lambda is < 1% of H^2 at z > 6).
    Blueward of the source's Lyman-alpha it returns 0 (the Gunn-Peterson trough).
    """
    lam = np.atleast_1d(np.asarray(lam_obs_A, float))
    one_plus_zobs = lam / LYA_A
    xs = (1.0 + zs) / one_plus_zobs
    xe = (1.0 + z_end) / one_plus_zobs
    out = np.zeros_like(lam)
    red = xs < 1.0
    pref = float(tau_gp(zs, cosmo, x_hi)) * R_ALPHA / np.pi
    tau = pref * (one_plus_zobs[red] / (1.0 + zs)) ** 1.5 * (_I(xs[red]) - _I(xe[red]))
    out[red] = np.exp(-tau)
    return out


# --- A damped Lyman-alpha absorber at the source ---------------------------------------------

def dla(lam_obs_A, z_abs: float, log_nhi: float, b_kms: float = 20.0) -> np.ndarray:
    """Transmission through one absorber of column 10^log_nhi cm^-2 at z_abs (Voigt)."""
    lam = np.atleast_1d(np.asarray(lam_obs_A, float))
    nu = C_CGS / (lam / (1.0 + z_abs) * 1e-8)
    sigma_d = NU_ALPHA * b_kms * 1e5 / C_CGS / np.sqrt(2.0)     # Gaussian sigma (Hz)
    gamma = LAMBDA_ALPHA_S / (4.0 * np.pi)                        # Lorentz HWHM (Hz)
    phi = voigt_profile(nu - NU_ALPHA, sigma_d, gamma)            # per Hz
    sigma = PI_E2_MEC * F_ALPHA * phi
    return np.exp(-np.clip(10.0 ** log_nhi * sigma, 0.0, 700.0))
