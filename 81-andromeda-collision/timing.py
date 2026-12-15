"""The timing argument: weighing the Local Group with a clock started by the Big Bang.

Kahn & Woltjer (1959) noticed that M31 is *approaching* us. If the Milky Way and M31 were born
together, flew apart with the cosmic expansion, and gravity has since turned them around, then
their present separation r and approach speed v_r must be reached exactly one cosmic age t after
the Big Bang. For two point masses on a radial (head-on) Kepler orbit

    r = a (1 - cos eta),   t = sqrt(a^3 / GM) (eta - sin eta),   v_r = sqrt(GM/a) sin(eta) / (1 - cos eta),

three measurements (r, v_r, t) fix the three unknowns: the semi-major axis a, the phase eta and
the total mass M. The "timing mass" is a lower limit in this model: any sideways motion, a
cosmological constant, or a first passage that has not yet happened all need more mass.

Functions here solve the radial case, the case with a measured tangential velocity (an
eccentric orbit whose last pericentre was at the Big Bang, as van der Marel et al. 2012a do),
the radial case with a cosmological constant, and the radial case seen from the Milky Way +
LMC barycentre (Penarrubia et al. 2016), and reproduce Kahn & Woltjer's own 1959 numbers.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

import config as cfg

G = cfg.G_KPC_GYR                         # kpc^3 / (Msun Gyr^2)
KMS = 1.0 / cfg.CODE_TIME_GYR             # 1 km/s in kpc/Gyr (1.0227)
SEC_PER_GYR = cfg.JULIAN_YEAR_S * 1e9


# --- radial Kepler orbit -------------------------------------------------------------------

def _phase_function(eta):
    """v t / r as a function of the eccentric anomaly for a radial orbit."""
    return math.sin(eta) * (eta - math.sin(eta)) / (1.0 - math.cos(eta)) ** 2


def radial_timing(r_kpc: float, vr_kms: float, t_gyr: float) -> dict:
    """Timing mass for a radial orbit on its first approach (one apocentre since the Big Bang)."""
    target = vr_kms * KMS * t_gyr / r_kpc
    if target >= 0:
        raise ValueError("the timing argument needs an approaching pair (v_r < 0)")
    eta = brentq(lambda e: _phase_function(e) - target, math.pi + 1e-12, 2 * math.pi - 1e-3, xtol=1e-14)
    a = r_kpc / (1.0 - math.cos(eta))
    m = a**3 * (eta - math.sin(eta)) ** 2 / (G * t_gyr**2)
    t_period = 2 * math.pi * math.sqrt(a**3 / (G * m))
    return dict(mass=m, a=a, eta=eta, r_apo=2 * a, t_apo=t_period / 2, t_collision=t_period,
                t_until_collision=t_period - t_gyr)


def radial_orbit_curve(m: float, a: float, n: int = 2000) -> tuple[np.ndarray, np.ndarray]:
    """Separation (kpc) against time (Gyr) for one full radial orbit, Big Bang to collision."""
    eta = np.linspace(0, 2 * np.pi, n)
    return np.sqrt(a**3 / (G * m)) * (eta - np.sin(eta)), a * (1 - np.cos(eta))


# --- with a tangential velocity --------------------------------------------------------------

def kepler_timing(r_kpc: float, vr_kms: float, vt_kms: float, t_gyr: float) -> dict:
    """Timing mass of a bound Kepler orbit whose last pericentre was ``t_gyr`` ago."""
    if vt_kms <= 1e-6:
        return radial_timing(r_kpc, vr_kms, t_gyr)
    vr, vt = vr_kms * KMS, vt_kms * KMS
    L = r_kpc * vt

    def elapsed(m):
        mu = G * m
        energy = 0.5 * (vr * vr + vt * vt) - mu / r_kpc
        a = -mu / (2 * energy)
        e = math.sqrt(max(0.0, 1.0 - L * L / (mu * a)))
        cos_eta = min(1.0, max(-1.0, (1.0 - r_kpc / a) / e))
        eta = math.acos(cos_eta)
        if vr < 0:
            eta = 2 * math.pi - eta            # past apocentre, falling back in
        return math.sqrt(a**3 / mu) * (eta - e * math.sin(eta)), a, e, eta

    m_bound = (vr * vr + vt * vt) * r_kpc / (2 * G) * (1 + 1e-9)
    m = brentq(lambda mm: elapsed(mm)[0] - t_gyr, m_bound, 1e15, xtol=1e6, rtol=1e-13)
    _, a, e, eta = elapsed(m)
    period = 2 * math.pi * math.sqrt(a**3 / (G * m))
    return dict(mass=m, a=a, e=e, eta=eta, r_peri=a * (1 - e), r_apo=a * (1 + e),
                t_until_pericentre=period - t_gyr)


# --- with a cosmological constant ------------------------------------------------------------

def lambda_timing(r_kpc: float, vr_kms: float, t_gyr: float,
                  lam_gyr2: float | None = None) -> dict:
    """Radial timing mass when the cosmological constant pushes the pair apart.

    Equation of motion r'' = -GM/r^2 + Omega_L H0^2 r (Partridge et al. 2013; Penarrubia et al.
    2014). The time from r = 0 out to apocentre and back to today's r is a quadrature over r."""
    if lam_gyr2 is None:
        h0 = cfg.H0_PLANCK18 / 1000.0 * KMS          # 1/Gyr
        lam_gyr2 = cfg.OMEGA_L_PLANCK18 * h0 * h0
    v = vr_kms * KMS

    def elapsed(m):
        mu = G * m
        energy = 0.5 * v * v - mu / r_kpc - 0.5 * lam_gyr2 * r_kpc**2
        f = lambda x: energy + mu / x + 0.5 * lam_gyr2 * x * x
        # apocentre: where the radial speed vanishes (bound only if f has a root beyond r)
        x_hi = r_kpc
        while f(x_hi) > 0:
            x_hi *= 1.5
            if x_hi > 1e6:
                return math.inf
        r_apo = brentq(f, r_kpc, x_hi, xtol=1e-12, rtol=1e-14)
        # t = int dr / sqrt(2 f(r)); substitute r = r_apo (1 - u^2) to remove the apocentre
        # singularity: dr = -2 r_apo u du
        g = lambda u: 2 * r_apo * u / math.sqrt(2 * f(r_apo * (1 - u * u))) if u > 0 else \
            2 * r_apo / math.sqrt(-2 * _df(r_apo, mu, lam_gyr2) * r_apo)
        t_out = quad(g, 0.0, 1.0, epsabs=0, epsrel=1e-10, limit=200)[0]
        u_now = math.sqrt(1 - r_kpc / r_apo)
        t_back = quad(g, 0.0, u_now, epsabs=0, epsrel=1e-10, limit=200)[0]
        return t_out + t_back

    m_rad = radial_timing(r_kpc, vr_kms, t_gyr)["mass"]
    m = brentq(lambda mm: elapsed(mm) - t_gyr, 0.5 * m_rad, 5 * m_rad, xtol=1e6, rtol=1e-12)
    return dict(mass=m, lam_gyr2=lam_gyr2)


def _df(x, mu, lam):
    """d/dr of (E + mu/r + lam r^2 / 2): the limit of the integrand at apocentre."""
    return -mu / (x * x) + lam * x


# --- reflex motion from the LMC ----------------------------------------------------------------

def barycentre_relative(pos_m31, vel_m31, pos_lmc, vel_lmc, m_mw, m_lmc):
    """M31's position and velocity relative to the Milky Way + LMC barycentre.

    The LMC, on its first passage, pulls the Milky Way sideways; the barycentre of the pair moves
    as the Milky Way would have without the LMC (Penarrubia et al. 2016)."""
    f = np.asarray(m_lmc / (m_mw + m_lmc))[..., None]
    return pos_m31 - f * pos_lmc, vel_m31 - f * vel_lmc


# --- Kahn & Woltjer (1959) ---------------------------------------------------------------------

def kahn_woltjer_1959(d_cog_kpc: float = 480.0, v_kms: float = 125.0 * 4 / 5,
                      period_s2: float = 2e35) -> dict:
    """Their minimum mass at the centre of gravity, from their equations (1)-(3).

    The Galaxy sits D = 480 kpc from the centre of gravity (4/5 of 600 kpc, for masses of
    4e11 and 1e11 Msun) and moves at 4/5 of the 125 km/s approach speed; Kepler's third law with
    a period below 15 Gyr (P^2 < 2e35 s^2) and energy conservation on a radial orbit,
    GM*/(2a) = GM*/D - E_k, give M* > 1.8e12 Msun."""
    G_cgs = 6.674e-8
    msun = 1.989e33
    D = d_cog_kpc * cfg.KPC_KM * 1e5
    ek = 0.5 * (v_kms * 1e5) ** 2

    def resid(mu):
        a = (mu * period_s2 / (4 * math.pi**2)) ** (1 / 3)
        return mu * (1 / D - 1 / (2 * a)) - ek

    mu = brentq(resid, 1e36, 1e41, rtol=1e-12)
    a = (mu * period_s2 / (4 * math.pi**2)) ** (1 / 3)
    return dict(mass=mu / G_cgs / msun, a_kpc=a / (cfg.KPC_KM * 1e5),
                period_gyr=math.sqrt(period_s2) / SEC_PER_GYR)
