"""Redshift to cosmic time, distances and volumes, with D3's own Planck fit.

D3 (``09-planck-cmb``) fitted flat LCDM to the Planck 2018 TT spectrum with tau
fixed: H0 = 66.66 +- 0.90 km/s/Mpc, Omega_m = 0.325 +- 0.013, age 13.825 Gyr.
J8 uses that cosmology for every clock reading and every volume, and shows the
published Planck 2018 values (TT,TE,EE+lowE+lensing+BAO; H0 = 67.66) beside it.
The two differ by ~0.3% in the age at z = 14, far below anything measured here.

The Friedmann equation is integrated directly (matter, photons, three neutrino
species with one 0.06 eV mass state, Lambda); ``test_physics.py`` checks it
against astropy to < 1e-5.
"""

from __future__ import annotations

import json
import sys
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
from scipy import integrate, interpolate  # noqa: E402

import config as C  # noqa: E402

C_KMS = 299792.458
MPC_KM = 3.0856775814913673e19
GYR_S = 3.15576e16
#: Photon density today in units of h^-2: Omega_gamma h^2 for T = 2.7255 K.
OMEGA_GAMMA_H2 = 2.4728e-5 * (C.T_CMB / 2.7255) ** 4


def _fermi_dirac_rho_ratio(y: np.ndarray) -> np.ndarray:
    """rho(m) / rho(m=0) for one relativistic-at-decoupling fermion species, as a
    function of y = m c^2 / (k T_nu); exact integral, tabulated once."""
    x = np.linspace(0.0, 40.0, 4001)[1:]
    w = x ** 2 / (np.exp(x) + 1.0)
    norm = np.trapezoid(x * w, x)
    yy = np.atleast_1d(y)
    out = np.array([np.trapezoid(np.sqrt(x ** 2 + v ** 2) * w, x) / norm for v in yy])
    return out if np.ndim(y) else out[0]


@dataclass(frozen=True)
class Cosmology:
    name: str
    H0: float            # km/s/Mpc
    omega_cb: float      # (baryons + CDM) today, excluding neutrinos
    omega_b_h2: float = 0.0224
    m_nu_ev: float = C.M_NU_EV
    n_eff: float = C.N_EFF
    t_cmb: float = C.T_CMB

    @property
    def h(self) -> float:
        return self.H0 / 100.0

    @cached_property
    def _nu_table(self):
        """Neutrino energy density (units of critical today) on a log(a) grid."""
        t_nu0 = (4.0 / 11.0) ** (1.0 / 3.0) * self.t_cmb            # K
        k_ev = 8.617333262e-5
        og = OMEGA_GAMMA_H2 / self.h ** 2
        per_species_massless = 7.0 / 8.0 * (4.0 / 11.0) ** (4.0 / 3.0) * og * (self.n_eff / 3.0)
        lna = np.linspace(np.log(1e-9), 0.0, 2001)
        a = np.exp(lna)
        y = self.m_nu_ev / (k_ev * t_nu0 / a)                     # m / kT_nu(a)
        massive = per_species_massless * _fermi_dirac_rho_ratio(y) / a ** 4
        massless = 2.0 * per_species_massless / a ** 4
        return interpolate.CubicSpline(lna, np.log(massive + massless))

    def omega_nu_a(self, a):
        return np.exp(self._nu_table(np.log(a)))

    @cached_property
    def omega_gamma(self) -> float:
        return OMEGA_GAMMA_H2 / self.h ** 2

    @cached_property
    def omega_lambda(self) -> float:
        return 1.0 - self.omega_cb - self.omega_gamma - float(self.omega_nu_a(1.0))

    @property
    def omega_m_total(self) -> float:
        """Matter including the massive neutrino today (the 'Omega_m' papers quote)."""
        k_ev = 8.617333262e-5
        t_nu0 = (4.0 / 11.0) ** (1.0 / 3.0) * self.t_cmb
        rho1 = float(self.omega_nu_a(1.0))
        massless_one = 7.0 / 8.0 * (4.0 / 11.0) ** (4.0 / 3.0) * self.omega_gamma * (self.n_eff / 3.0)
        return self.omega_cb + rho1 - 2.0 * massless_one

    def E(self, z):
        a = 1.0 / (1.0 + np.asarray(z, float))
        return np.sqrt(self.omega_cb / a ** 3 + self.omega_gamma / a ** 4
                       + self.omega_nu_a(a) + self.omega_lambda)

    @cached_property
    def _grids(self):
        """Age and comoving distance tabulated on a fine log(1+z) grid."""
        lz = np.linspace(0.0, np.log(1.0 + 3000.0), 30001)
        z = np.expm1(lz)
        # dt = dz / ((1+z) H) ; dchi = c dz / H ; integrate in ln(1+z): dz = (1+z) dlz
        Einv = 1.0 / self.E(z)
        hub_gyr = MPC_KM / self.H0 / GYR_S                        # 1/H0 in Gyr
        dh_mpc = C_KMS / self.H0
        lookback = integrate.cumulative_trapezoid(Einv, lz, initial=0.0) * hub_gyr
        chi = integrate.cumulative_trapezoid((1.0 + z) * Einv, lz, initial=0.0) * dh_mpc
        # age at z: integral from z to infinity. Beyond z = 3000 (near matter-radiation
        # equality, so neither alone will do) the exact matter + radiation solution,
        # t(a) = [2/3 u^1.5 - 2 Om_r u^0.5 + 4/3 Om_r^1.5] / (H0 Om_m^2), u = Om_m a + Om_r
        # (the neutrinos are still relativistic there; Lambda is negligible).
        a_max = 1.0 / (1.0 + z[-1])
        omega_r = self.omega_gamma + float(self.omega_nu_a(a_max)) * a_max ** 4
        om = self.omega_cb
        u = om * a_max + omega_r
        tail = hub_gyr * (2.0 / 3.0 * u ** 1.5 - 2.0 * omega_r * u ** 0.5
                          + 4.0 / 3.0 * omega_r ** 1.5) / om ** 2
        age_inf = lookback[-1] + tail
        return lz, lookback, chi, age_inf

    def age_gyr(self, z):
        lz, lookback, _, age0 = self._grids
        return age0 - np.interp(np.log1p(np.asarray(z, float)), lz, lookback)

    def age_myr(self, z):
        return 1e3 * self.age_gyr(z)

    @property
    def age0_gyr(self) -> float:
        return float(self._grids[3])

    def z_at_age_myr(self, t_myr):
        """Inverse of age_myr (monotonic)."""
        lz, lookback, _, age0 = self._grids
        ages = 1e3 * (age0 - lookback)
        return np.expm1(np.interp(np.asarray(t_myr, float), ages[::-1], lz[::-1]))

    def comoving_mpc(self, z):
        lz, _, chi, _ = self._grids
        return np.interp(np.log1p(np.asarray(z, float)), lz, chi)

    def luminosity_distance_mpc(self, z):
        return (1.0 + np.asarray(z, float)) * self.comoving_mpc(z)

    def distance_modulus(self, z):
        return 5.0 * np.log10(self.luminosity_distance_mpc(z) * 1e5)

    def dVdz_per_sr(self, z):
        """Comoving volume element, Mpc^3 per unit z per steradian (flat)."""
        z = np.asarray(z, float)
        return C_KMS / self.H0 * self.comoving_mpc(z) ** 2 / self.E(z)

    def volume_mpc3(self, z1, z2, area_arcmin2):
        sr = area_arcmin2 * (np.pi / 180.0 / 60.0) ** 2
        return sr / 3.0 * (self.comoving_mpc(z2) ** 3 - self.comoving_mpc(z1) ** 3)

    def arcsec_per_kpc_proper(self, z):
        z = np.asarray(z, float)
        da_kpc = 1e3 * self.comoving_mpc(z) / (1.0 + z)
        return 206264.806 / da_kpc


def d3() -> Cosmology:
    """D3's own fit (09-planck-cmb/data/results.json), or its recorded values."""
    p = dict(C.D3_FALLBACK)
    source = "fallback values recorded from D3"
    if C.D3_RESULTS.exists():
        r = json.loads(C.D3_RESULTS.read_text())["fit"]
        p = {"H0": r["derived"]["H0"]["value"], "ombh2": r["parameters"]["ombh2"]["value"],
             "omch2": r["parameters"]["omch2"]["value"]}
        source = "09-planck-cmb/data/results.json"
    h = p["H0"] / 100.0
    cosmo = Cosmology("D3 (Planck TT fit)", p["H0"], (p["ombh2"] + p["omch2"]) / h ** 2,
                      omega_b_h2=p["ombh2"])
    object.__setattr__(cosmo, "source", source)
    return cosmo


def planck18() -> Cosmology:
    """Planck 2018 TT,TE,EE+lowE+lensing+BAO as astropy's Planck18 holds it."""
    # astropy Planck18: H0 67.66, Om0 0.30966 (cb), Ob0 0.04897; m_nu (0, 0, 0.06) eV.
    return Cosmology("Planck 2018", 67.66, 0.30966, omega_b_h2=0.02242)


#: The cosmology every number in J8 uses.
COSMO = d3()
