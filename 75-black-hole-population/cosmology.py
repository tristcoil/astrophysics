"""Flat Lambda-CDM distances on a fine redshift grid (Planck 2015 by default).

The population model needs the comoving volume element dV_c/dz: a merger
rate per comoving volume and per unit source-frame time R(z) turns into
events per unit redshift per unit detector-frame time as

    dN/dz dt_det = R(z) dV_c/dz / (1 + z),

the 1/(1+z) being cosmological time dilation of the merger clock.
Radiation and neutrino masses are neglected: astropy's ``Planck15`` (which
has photons and one 0.06 eV neutrino) gives d_L smaller by <= 0.16% and
dVc/dz smaller by <= 0.6% out to z = 3 (0.2-0.4% where most mergers are),
far below every uncertainty here. ``test_physics.py`` checks these numbers.
"""

from __future__ import annotations

import numpy as np

import config as cfg

C_KM_S = 299792.458


class FlatLCDM:
    def __init__(self, H0: float = cfg.H0_PLANCK15, Om0: float = cfg.OM0_PLANCK15,
                 z_max: float = 10.0, n: int = 200001):
        self.H0, self.Om0 = H0, Om0
        self.dh = C_KM_S / H0                                     # Hubble distance, Mpc
        z = np.linspace(0.0, z_max, n)
        ez = np.sqrt(Om0 * (1 + z) ** 3 + (1 - Om0))
        integrand = 1.0 / ez
        dc = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1])
                                              * np.diff(z))]) * self.dh
        self.z, self.ez, self.dc = z, ez, dc

    def comoving_distance(self, z):
        return np.interp(z, self.z, self.dc)

    def luminosity_distance(self, z):
        return (1 + np.asarray(z)) * self.comoving_distance(z)

    def dvc_dz(self, z):
        """Comoving volume element over the whole sky, Mpc^3 per unit z."""
        z = np.asarray(z, float)
        return 4 * np.pi * self.dh * self.comoving_distance(z) ** 2 / np.interp(z, self.z, self.ez)

    def z_at_dl(self, dl):
        dl_grid = (1 + self.z) * self.dc
        return np.interp(dl, dl_grid, self.z)


PLANCK15 = FlatLCDM()
