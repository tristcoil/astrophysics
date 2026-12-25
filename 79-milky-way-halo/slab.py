"""The disc near the Sun as a stack of self-gravitating isothermal layers.

Each baryonic component i (young stars, old dwarfs, giants, white dwarfs,
atomic and molecular gas, ...) is an isothermal layer with midplane density
rho_i0 and vertical velocity dispersion sigma_i, so that its density falls as
rho_i(z) = rho_i0 exp(-Phi(z) / sigma_i^2) in the combined potential. The
potential obeys Poisson's equation for a thin slab,

    d^2 Phi / dz^2 = 4 pi G [ sum_i rho_i(z) + rho_DM ] - (1/R) d(v_c^2)/dR,

where the last term is the radial part of the Laplacian (the "rotation-curve
term"): it vanishes for a flat rotation curve and acts like extra density
when the curve falls. This is the model of Holmberg & Flynn (2000) used by
Bovy & Tremaine (2012), McKee et al. (2015) and many others.

Units: z in kpc, densities Msun/pc^3 (converted internally), sigma in km/s,
Phi in (km/s)^2, surface densities Msun/pc^2.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

from config import G_KPC

PC3_PER_KPC3 = 1e9
PC2_PER_KPC2 = 1e6


@dataclass
class Component:
    name: str
    rho0: float  # midplane density, Msun/pc^3
    sigma: float  # vertical velocity dispersion, km/s (inf -> a constant-density layer)


def solve(components: list[Component], rho_dm: float = 0.0, *, rc_term: float = 0.0,
          z_max: float = 4.0, n: int = 4001) -> dict:
    """Integrate Poisson's equation upwards from the midplane.

    rho_dm: constant dark-matter density, Msun/pc^3.
    rc_term: (1/R) d(v_c^2)/dR in (km/s)^2/kpc^2 (negative for a falling
        rotation curve), entering with a minus sign as above.
    Returns z, Phi, K_z (= -dPhi/dz, km/s^2... per kpc: (km/s)^2/kpc),
    per-component and total densities and surface densities Sigma(<|z|)
    (both sides of the plane), and the 'dynamical' surface density
    -K_z / (2 pi G) that a vertical Jeans analysis measures.
    """
    rho0 = np.array([c.rho0 for c in components]) * PC3_PER_KPC3
    inv_s2 = np.array([0.0 if not np.isfinite(c.sigma) else 1.0 / c.sigma**2 for c in components])
    rdm = rho_dm * PC3_PER_KPC3
    fourpig = 4.0 * math.pi * G_KPC

    def rhs(z, y):
        phi, dphi = y
        rho = np.sum(rho0 * np.exp(-phi * inv_s2)) + rdm
        return [dphi, fourpig * rho - rc_term]

    zs = np.linspace(0.0, z_max, n)
    sol = solve_ivp(rhs, (0.0, z_max), [0.0, 0.0], t_eval=zs, method="DOP853",
                    rtol=1e-11, atol=1e-12)
    phi, dphi = sol.y
    rho_i = rho0[:, None] * np.exp(-phi[None, :] * inv_s2[:, None])
    # surface density of each component within |z| (both sides), Msun/pc^2
    from scipy.integrate import cumulative_trapezoid

    sig_i = 2.0 * cumulative_trapezoid(rho_i, zs, initial=0.0, axis=1) / PC2_PER_KPC2
    out = {
        "z": zs, "phi": phi, "Kz": -dphi,
        "rho_i": rho_i / PC3_PER_KPC3, "Sigma_i": sig_i,
        "rho_baryon": rho_i.sum(0) / PC3_PER_KPC3,
        "Sigma_baryon": sig_i.sum(0),
        "Sigma_dm": 2.0 * rho_dm * zs * 1000.0,  # Msun/pc^2 (z in kpc -> pc)
        "Sigma_dynamical": dphi / (2.0 * math.pi * G_KPC) / PC2_PER_KPC2,
        "names": [c.name for c in components],
    }
    out["Sigma_total"] = out["Sigma_baryon"] + out["Sigma_dm"]
    return out


def rc_term_from_curve(vc: float, dvc_dR: float, R: float) -> float:
    """(1/R) d(v_c^2)/dR = 2 v_c (dv_c/dR) / R, in (km/s)^2/kpc^2."""
    return 2.0 * vc * dvc_dR / R
