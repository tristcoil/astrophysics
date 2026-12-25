"""How much dark matter is passing through the Earth right now?

Turns a local dark-matter density (from the vertical Jeans analysis) and the
Standard Halo Model speed distribution into everyday numbers: the dark matter
inside the Earth at any instant, inside a person, the mass sweeping through
the Earth each second and year, and the number of particles crossing your
hand each second for a few particle masses.

The Standard Halo Model: an isotropic Maxwellian with most probable speed v0
in the Galaxy's rest frame, cut at the escape speed, seen from an Earth
moving through it at v_E (the Sun's motion plus Earth's orbit). Conventions
from Baxter et al. (2021), the direct-detection community's recommendation.
"""

from __future__ import annotations

import math

import numpy as np

GEV_KG = 1.782661921e-27  # 1 GeV/c^2 in kg
EARTH_RADIUS_M = 6.3710e6  # IUGG mean radius
EARTH_MASS_KG = 5.9722e24
HUMAN_VOLUME_M3 = 0.07  # a 70 kg person at ~1000 kg/m^3


def shm_speed_pdf(v, v0=238.0, vesc=544.0, vE=250.5):
    """Speed distribution of dark-matter particles seen from Earth (km/s), a
    truncated Maxwellian boosted by vE (standard analytic form)."""
    v = np.asarray(v, float)
    x = v / v0
    # f(v) for |v + vE| < vesc, integrated over angles
    z, y = vesc / v0, vE / v0
    nesc = math.erf(z) - 2 / math.sqrt(math.pi) * z * math.exp(-z * z)
    out = np.zeros_like(v)
    a = v <= vesc - vE
    out[a] = x[a] / (y * math.sqrt(math.pi)) * (np.exp(-(x[a] - y) ** 2) - np.exp(-(x[a] + y) ** 2))
    b = (v > vesc - vE) & (v <= vesc + vE)
    out[b] = x[b] / (y * math.sqrt(math.pi)) * (np.exp(-(x[b] - y) ** 2) - math.exp(-z * z))
    return out / (nesc * v0)


def mean_speed(v0=238.0, vesc=544.0, vE=250.5) -> float:
    v = np.linspace(0, vesc + vE, 20001)
    p = shm_speed_pdf(v, v0, vesc, vE)
    return float(np.trapezoid(v * p, v) / np.trapezoid(p, v))


def numbers(rho_gev_cm3: float, *, v0=238.0, vesc=544.0, vE=250.5) -> dict:
    rho_kg_m3 = rho_gev_cm3 * GEV_KG * 1e6
    vbar = mean_speed(v0, vesc, vE) * 1e3  # m/s
    v_earth = 4 / 3 * math.pi * EARTH_RADIUS_M**3
    area = math.pi * EARTH_RADIUS_M**2
    per_s = rho_kg_m3 * vbar * area  # kg/s through Earth's cross-section
    out = {
        "rho_gev_cm3": rho_gev_cm3,
        "rho_kg_m3": rho_kg_m3,
        "mean_speed_kms": vbar / 1e3,
        "mass_inside_earth_kg": rho_kg_m3 * v_earth,
        "mass_inside_person_gev": rho_gev_cm3 * HUMAN_VOLUME_M3 * 1e6,
        "through_earth_kg_per_s": per_s,
        "through_earth_tonnes_per_year": per_s * 3.15576e7 / 1e3,
        "fraction_of_earth_mass_in_4p5_gyr": per_s * 4.5e9 * 3.15576e7 / EARTH_MASS_KG,
    }
    for m in (0.001, 1.0, 100.0, 1e4):  # GeV: a light particle, a proton's mass, a WIMP, heavy
        n = rho_gev_cm3 / m  # per cm^3
        out[f"flux_per_cm2_s_{m:g}GeV"] = n * vbar * 100.0  # cm/s
    return out
