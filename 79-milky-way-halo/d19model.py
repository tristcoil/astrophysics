"""Deason et al. (2019)'s mass model, rebuilt to reproduce their conversion of
an escape speed into a halo mass.

Fixed baryons from Pouliasis, Di Matteo & Haywood (2017) Model I (their
Table 1, mass unit 2.32e7 Msun): a Plummer bulge (460 units, b = 0.3 kpc) and
two Miyamoto-Nagai discs (thin: 1700 units, a = 5.3, b = 0.25 kpc; thick:
1700 units, a = 2.6, b = 0.8 kpc) -- 8.96e10 Msun in all -- plus an NFW halo
with free M200 and c200. The escape speed is defined as the speed needed at
R0 = 8.3 kpc in the plane to reach 2 r200 (Deason et al. 2019, section 5).
The same model was used by Necib & Lin (2022), Roche et al. (2024) and Wu et
al. (2025); the literature check (literature/research_escape_speed.md, Q6)
validates it against their published conversions. M200 here is the NFW halo's
own M200 (r200 from the halo alone), and 'total' adds the 8.96e10 of baryons,
as Deason et al. do (1.00 = 0.91 + 0.09).
"""

from __future__ import annotations

import numpy as np
from scipy import optimize

from config import G_KPC

UNIT = 2.32e7  # Msun
M_BULGE, B_BULGE = 460 * UNIT, 0.3
M_THIN, A_THIN, B_THIN = 1700 * UNIT, 5.3, 0.25
M_THICK, A_THICK, B_THICK = 1700 * UNIT, 2.6, 0.8
M_BARYON = M_BULGE + M_THIN + M_THICK
R0_D19 = 8.3
H_D19 = 0.6777  # Auriga/Planck 2013 value; Deason et al. do not state h (~2% effect)


def phi_baryon(R, z=0.0):
    r = np.hypot(R, z)
    return (-G_KPC * M_BULGE / np.sqrt(r**2 + B_BULGE**2)
            - G_KPC * M_THIN / np.sqrt(R**2 + (A_THIN + np.sqrt(z**2 + B_THIN**2)) ** 2)
            - G_KPC * M_THICK / np.sqrt(R**2 + (A_THICK + np.sqrt(z**2 + B_THICK**2)) ** 2))


def vc2_baryon(R):
    return (G_KPC * M_BULGE * R**2 / (R**2 + B_BULGE**2) ** 1.5
            + G_KPC * M_THIN * R**2 / (R**2 + (A_THIN + B_THIN) ** 2) ** 1.5
            + G_KPC * M_THICK * R**2 / (R**2 + (A_THICK + B_THICK) ** 2) ** 1.5)


def rho_crit(h=H_D19):
    return 3 * (0.1 * h) ** 2 / (8 * np.pi * G_KPC)


def r200(m200, h=H_D19):
    return (3 * m200 / (800 * np.pi * rho_crit(h))) ** (1 / 3)


def _mu(x):
    return np.log1p(x) - x / (1 + x)


def phi_nfw(r, m200, c, h=H_D19):
    return -G_KPC * m200 / _mu(c) * np.log1p(r * c / r200(m200, h)) / r


def vesc(m200, c, *, R0=R0_D19, h=H_D19, rlim=2.0):
    """Escape speed at (R0, z = 0) to rlim * r200 (rlim=None: infinity)."""
    p0 = phi_baryon(R0) + phi_nfw(R0, m200, c, h)
    if rlim is None:
        pl = 0.0
    else:
        rl = rlim * r200(m200, h)
        pl = phi_baryon(rl) + phi_nfw(rl, m200, c, h)
    return np.sqrt(2 * (pl - p0))


def vcirc(m200, c, *, R0=R0_D19, h=H_D19):
    return np.sqrt(vc2_baryon(R0) + G_KPC * m200 * _mu(R0 * c / r200(m200, h)) / _mu(c) / R0)


def c_dutton_maccio14(m200, h=H_D19):
    """Dutton & Maccio (2014) NFW c200 at z = 0 (M in 1e12 h^-1 Msun)."""
    return 10 ** (0.905 - 0.101 * np.log10(m200 * h / 1e12))


def mass_for_vesc(v, *, vc_target=230.0, rlim=2.0, h=H_D19, c_rule="vc"):
    """Total M200 (halo + 8.96e10 baryons) whose escape speed equals v, with
    c chosen to give v_c(R0) = vc_target ('vc') or from Dutton & Maccio
    ('dm14'). Returns (M200_total, c)."""
    def c_for(m):
        if c_rule == "dm14":
            return c_dutton_maccio14(m, h)
        return optimize.brentq(lambda c: vcirc(m, c, h=h) - vc_target, 1.0, 200.0)

    f = lambda lm: vesc(10**lm, c_for(10**lm), rlim=rlim, h=h) - v
    lm = optimize.brentq(f, 11.2, 13.3)
    return 10**lm + M_BARYON, c_for(10**lm)
