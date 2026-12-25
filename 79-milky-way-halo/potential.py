"""Mass models of the Milky Way: fixed baryons (McMillan 2017) plus a dark halo
whose shape and mass we fit.

* **Baryons** -- bulge, thin and thick stellar discs, atomic (HI) and
  molecular (H2) gas discs, with McMillan's (2017, MNRAS 465, 76) best-fitting
  parameters, built component by component with galpy's DiskSCFPotential and
  SCFPotential exactly as galpy builds McMillan17 (where the five are lumped
  into three). Their circular speed, potential and vertical force are
  tabulated once and cached; a fit may scale the stellar discs by one factor.
* **Haloes** -- NFW, Einasto, Burkert (cored) and generalised NFW, described by
  M200 (the mass inside the radius R200 within which the mean density is 200
  times the critical density of the universe) and a concentration c200. Their
  enclosed mass and potential are analytic where possible, otherwise exact
  quadrature; test_physics.py checks each against the other.

Units: kpc, km/s, Msun. G from config.
"""

from __future__ import annotations

import json
import math
import time
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np
from scipy import integrate, special

from config import DERIVED_DIR, G_KPC

# --------------------------------------------------------------------------
# Cosmology for M200 / R200
# --------------------------------------------------------------------------

#: Hubble constant for the critical density, km/s/Mpc. Planck 2018 (TT,TE,EE
#: + lowE + lensing + BAO: 67.66). Papers differ (0.6777 in the Auriga
#: simulations, 0.7 in many older papers): a 3% change in h moves R200 by 2%
#: and M200 by a few per cent for a given halo, so comparisons convert.
H0_DEFAULT = 67.66


def rho_crit(h0: float = H0_DEFAULT) -> float:
    """Critical density 3 H0^2 / (8 pi G), Msun/kpc^3."""
    h_per_kpc = h0 / 1000.0  # km/s/kpc
    return 3.0 * h_per_kpc**2 / (8.0 * math.pi * G_KPC)


def r200_from_m200(m200: float, h0: float = H0_DEFAULT, delta: float = 200.0) -> float:
    return (3.0 * m200 / (4.0 * math.pi * delta * rho_crit(h0))) ** (1.0 / 3.0)


# --------------------------------------------------------------------------
# Halo profiles
# --------------------------------------------------------------------------

def _nfw_mu(x):
    return np.log1p(x) - x / (1.0 + x)


def _burkert_mu(x):
    """M(<x r0) / (pi rho0 r0^3) for the Burkert (1995) profile."""
    return np.log((1.0 + x) ** 2 * (1.0 + x * x)) - 2.0 * np.arctan(x)


@dataclass
class Halo:
    """A spherical dark halo.

    profile: 'nfw', 'einasto', 'burkert' or 'gnfw'.
    m200, c200: mass inside R200 (Msun) and R200 / r_s, where r_s is the NFW
        scale radius, the Einasto r_-2 (where the log slope is -2), the
        Burkert core radius r0, or the gNFW break radius.
    shape: Einasto alpha or gNFW inner slope gamma (ignored otherwise).
    """

    profile: str
    m200: float
    c200: float
    shape: float = float("nan")
    h0: float = H0_DEFAULT
    r200: float = field(init=False)
    rs: float = field(init=False)
    norm: float = field(init=False)

    def __post_init__(self):
        self.r200 = r200_from_m200(self.m200, self.h0)
        self.rs = self.r200 / self.c200
        # mass normalisation: norm * mu(c) = m200
        self.norm = self.m200 / self._mu(self.c200)

    # dimensionless enclosed-mass function mu(x), x = r / rs
    def _mu(self, x):
        x = np.asarray(x, dtype=float)
        p = self.profile
        if p == "nfw":
            return _nfw_mu(x)
        if p == "burkert":
            return _burkert_mu(x)
        if p == "einasto":
            a = self.shape
            s = (2.0 / a) * x**a
            return special.gammainc(3.0 / a, s) * special.gamma(3.0 / a)
        if p == "gnfw":
            g = self.shape
            return x ** (3.0 - g) / (3.0 - g) * special.hyp2f1(3.0 - g, 3.0 - g, 4.0 - g, -x)
        raise ValueError(p)

    def mass(self, r):
        """Mass inside radius r (kpc), Msun."""
        return self.norm * self._mu(np.asarray(r, dtype=float) / self.rs)

    def density(self, r):
        """Density at radius r, Msun/kpc^3."""
        x = np.asarray(r, dtype=float) / self.rs
        p, rs3 = self.profile, self.rs**3
        if p == "nfw":
            return self.norm / (4 * math.pi * rs3) / (x * (1 + x) ** 2)
        if p == "burkert":
            # mu defined as M / (pi rho0 r0^3)
            return self.norm / (math.pi * rs3) / ((1 + x) * (1 + x * x))
        if p == "einasto":
            a = self.shape
            # d mu/dx = x^2 exp(-(2/a) x^a) (2/a)^(3/a) ... in this normalisation:
            s = (2.0 / a) * x**a
            dmu_dx = np.exp(-s) * s ** (3.0 / a - 1.0) * (2.0 * x ** (a - 1.0))
            return self.norm * dmu_dx / (4 * math.pi * rs3 * x * x)
        if p == "gnfw":
            g = self.shape
            return self.norm / (4 * math.pi * rs3) * x ** (-g) * (1 + x) ** (g - 3.0)
        raise ValueError(p)

    def vc2(self, r):
        r = np.asarray(r, dtype=float)
        return G_KPC * self.mass(r) / r

    def potential(self, r):
        """Gravitational potential, (km/s)^2, zero at infinity."""
        r = np.asarray(r, dtype=float)
        x = r / self.rs
        p = self.profile
        if p == "nfw":
            return -G_KPC * self.norm * np.log1p(x) / r
        if p == "einasto":
            a = self.shape
            s = (2.0 / a) * x**a
            # outer integral int_r^inf rho r' dr' in the same normalisation
            outer = special.gammaincc(2.0 / a, s) * special.gamma(2.0 / a) * (2.0 / a) ** (1.0 / a)
            # mu = Gamma-lower(3/a, s); rho r dr integral gives (norm/rs) * outer / (...)
            # derived: Phi = -G norm / rs * [mu(x)/x + (2/a)^(1/a) Gamma(2/a, s)]
            return -G_KPC * self.norm / self.rs * (self._mu(x) / x + outer)
        # Burkert and gNFW: exact quadrature of the outer shell term
        return _numeric_potential(self, r)


def _numeric_potential(halo: Halo, r) -> np.ndarray:
    """Phi(r) = -G M(<r)/r - 4 pi G int_r^inf rho(r') r' dr' by quadrature in
    log r (used for profiles without a closed form, and to test the others)."""
    r = np.atleast_1d(np.asarray(r, dtype=float))
    out = np.empty_like(r)
    for i, ri in enumerate(r):
        f = lambda lnr: halo.density(np.exp(lnr)) * np.exp(2 * lnr)
        tail, _ = integrate.quad(f, math.log(ri), math.log(ri) + 40.0, limit=400,
                                 epsabs=0, epsrel=1e-10)
        out[i] = -G_KPC * (halo.mass(ri) / ri + 4 * math.pi * tail)
    return out if out.size > 1 else out[0]


# --------------------------------------------------------------------------
# Baryons (McMillan 2017), tabulated from galpy
# --------------------------------------------------------------------------

#: McMillan (2017) best-fitting baryonic parameters (his Table 2; as in galpy's
#: McMillan17.py). Surface densities Msun/pc^2, lengths kpc, rho Msun/pc^3.
MCMILLAN17 = {
    "ro": 8.21, "vo": 233.1,
    "thin": {"Sigma0": 896.0, "Rd": 2.5, "zd": 0.3},
    "thick": {"Sigma0": 183.0, "Rd": 3.02, "zd": 0.9},
    "HI": {"Sigma0": 53.1, "Rd": 7.0, "Rm": 4.0, "zd": 0.085},
    "H2": {"Sigma0": 2180.0, "Rd": 1.5, "Rm": 12.0, "zd": 0.045},
    "bulge": {"rho0": 98.4, "r0": 0.075, "rcut": 2.1, "alpha": 1.8, "q": 0.5},
    "halo": {"rho0": 0.00854, "rh": 19.6},
}

BARYON_COMPONENTS = ("bulge", "thin", "thick", "HI", "H2")

#: Radii of the baryon tables (kpc) and heights above the plane at R0 (kpc).
R_GRID = np.geomspace(0.05, 600.0, 400)
Z_GRID = np.concatenate([np.linspace(0.0, 0.1, 21), np.linspace(0.105, 4.0, 400)])


def _galpy_components():
    """One galpy potential per baryonic component, built as galpy builds
    McMillan17 (SCF expansion for the bulge; DiskSCFPotential for the discs)."""
    from galpy.potential import DiskSCFPotential, SCFPotential, mwpot_helpers, scf_compute_coeffs_axi
    from galpy.util import conversion

    p = MCMILLAN17
    ro, vo = p["ro"], p["vo"]
    sigo = conversion.surfdens_in_msolpc2(vo=vo, ro=ro)
    rhoo = conversion.dens_in_msolpc3(vo=vo, ro=ro)
    comps = {}

    b = p["bulge"]
    bulge_dens = lambda R, z: mwpot_helpers.core_pow_dens_with_cut(
        R, z, b["alpha"], b["r0"] / ro, b["rcut"] / ro, b["rho0"] / rhoo, b["q"])
    comps["bulge"] = SCFPotential(Acos=scf_compute_coeffs_axi(bulge_dens, 20, 10, a=0.1)[0],
                                  a=0.1, ro=ro, vo=vo)
    for name in ("thin", "thick"):
        d = p[name]
        dens = (lambda d: lambda R, z: mwpot_helpers.expexp_dens(
            R, z, d["Rd"] / ro, d["zd"] / ro, d["Sigma0"] / sigo))(d)
        comps[name] = DiskSCFPotential(
            dens=dens, Sigma={"type": "exp", "h": d["Rd"] / ro, "amp": d["Sigma0"] / sigo},
            hz={"type": "exp", "h": d["zd"] / ro}, a=2.5, N=30, L=30, ro=ro, vo=vo)
    for name in ("HI", "H2"):
        d = p[name]
        dens = (lambda d: lambda R, z: mwpot_helpers.expsech2_dens_with_hole(
            R, z, d["Rd"] / ro, d["Rm"] / ro, d["zd"] / ro, d["Sigma0"] / sigo))(d)
        comps[name] = DiskSCFPotential(
            dens=dens, Sigma={"type": "exp", "h": d["Rd"] / ro, "amp": d["Sigma0"] / sigo,
                              "Rhole": d["Rm"] / ro},
            hz={"type": "sech2", "h": d["zd"] / ro}, a=2.5, N=30, L=30, ro=ro, vo=vo)
    return comps


def baryon_density(name: str, R, z):
    """Analytic density of one McMillan (2017) component, Msun/kpc^3."""
    p = MCMILLAN17[name]
    R, z = np.asarray(R, float), np.asarray(z, float)
    if name in ("thin", "thick"):
        return p["Sigma0"] * 1e6 / (2 * p["zd"]) * np.exp(-np.abs(z) / p["zd"] - R / p["Rd"])
    if name in ("HI", "H2"):
        with np.errstate(divide="ignore", over="ignore"):
            hole = np.where(R > 0, np.exp(-p["Rm"] / np.maximum(R, 1e-12) - R / p["Rd"]), 0.0)
        return p["Sigma0"] * 1e6 / (4 * p["zd"]) * hole / np.cosh(z / (2 * p["zd"])) ** 2
    if name == "bulge":
        rp = np.sqrt(R**2 + (z / p["q"]) ** 2)
        return p["rho0"] * 1e9 / (1 + rp / p["r0"]) ** p["alpha"] * np.exp(-(rp / p["rcut"]) ** 2)
    raise ValueError(name)


def _sphere_mass(name: str, r_grid: np.ndarray) -> np.ndarray:
    """Mass of one component inside spheres of radius r (Msun).

    The density is averaged over each sphere (mu = cos(polar angle) from 0 to
    1, with break points where a thin disc's vertical profile lives), then
    M(<r) = 4 pi int r^3 <rho> d ln r on a fine grid from 1e-4 kpc."""
    p = MCMILLAN17[name]
    zs = p["zd"] if "zd" in p else p["r0"] * p["q"]
    r_fine = np.geomspace(1e-4, float(r_grid.max()), 3000)
    avg = np.empty_like(r_fine)
    for i, r in enumerate(r_fine):
        f = lambda mu: float(baryon_density(name, r * math.sqrt(max(1.0 - mu * mu, 0.0)), r * mu))
        pts = [x for x in (zs / r, 3 * zs / r, 10 * zs / r) if x < 1.0]
        avg[i] = integrate.quad(f, 0.0, 1.0, points=pts or None, limit=400,
                                epsabs=0.0, epsrel=1e-9)[0]
    integrand = 4 * math.pi * r_fine**3 * avg
    m = integrate.cumulative_trapezoid(integrand, np.log(r_fine), initial=0.0)
    return np.interp(np.log(r_grid), np.log(r_fine), m)


def build_baryon_tables(path=None, force: bool = False, verbose: bool = True) -> dict:
    """Tabulate each baryonic component once: circular-speed^2 and potential in
    the midplane on R_GRID, potential and vertical/radial forces at the Sun's
    radius on Z_GRID, and the mass inside spheres on R_GRID. Cached as npz."""
    from config import R0_KPC

    path = path or DERIVED_DIR / "baryons_mcmillan17.npz"
    if path.exists() and not force:
        return dict(np.load(path))
    from galpy.potential import (evaluatePotentials, evaluateRforces, evaluatezforces,
                                 evaluateR2derivs, vcirc)

    t0 = time.time()
    comps = _galpy_components()
    ro, vo = MCMILLAN17["ro"], MCMILLAN17["vo"]
    out = {"R": R_GRID, "z": Z_GRID, "R0": np.array(R0_KPC)}
    for name, pot in comps.items():
        Rn = R_GRID / ro
        out[f"{name}_vc2"] = np.array([vcirc(pot, x, use_physical=False) ** 2 for x in Rn]) * vo**2
        out[f"{name}_phi"] = np.array([evaluatePotentials(pot, x, 0.0, use_physical=False)
                                       for x in Rn]) * vo**2
        zn = Z_GRID / ro
        x0 = R0_KPC / ro
        out[f"{name}_phi_R0z"] = np.array([evaluatePotentials(pot, x0, z, use_physical=False)
                                           for z in zn]) * vo**2
        # forces per unit mass, (km/s)^2/kpc; K_z = -dPhi/dz (negative above the plane)
        out[f"{name}_Kz_R0z"] = np.array([evaluatezforces(pot, x0, z, use_physical=False)
                                          for z in zn]) * vo**2 / ro
        out[f"{name}_KR_R0z"] = np.array([evaluateRforces(pot, x0, z, use_physical=False)
                                          for z in zn]) * vo**2 / ro
        out[f"{name}_d2PhidR2_R0z"] = np.array([evaluateR2derivs(pot, x0, z, use_physical=False)
                                                for z in zn]) * vo**2 / ro**2
        out[f"{name}_rho_R0z"] = baryon_density(name, R0_KPC, Z_GRID)
        out[f"{name}_msph"] = _sphere_mass(name, R_GRID)
        if verbose:
            print(f"    baryons: {name:5s} tabulated ({time.time() - t0:5.1f} s)", flush=True)
    np.savez(path, **out)
    return out


@lru_cache(maxsize=1)
def baryon_tables() -> dict:
    return build_baryon_tables(verbose=False)


# --------------------------------------------------------------------------
# A full model: baryons + halo
# --------------------------------------------------------------------------

@dataclass
class MassModel:
    halo: Halo
    #: scale factor on the stellar discs (thin + thick); gas and bulge fixed.
    f_disc: float = 1.0
    f_bulge: float = 1.0
    f_gas: float = 1.0

    def _scale(self, name):
        return {"bulge": self.f_bulge, "thin": self.f_disc, "thick": self.f_disc,
                "HI": self.f_gas, "H2": self.f_gas}[name]

    def baryon_vc2(self, R):
        t = baryon_tables()
        lr, lR = np.log(t["R"]), np.log(np.asarray(R, float))
        return sum(self._scale(n) * np.interp(lR, lr, t[f"{n}_vc2"]) for n in BARYON_COMPONENTS)

    def vc(self, R):
        """Circular speed in the midplane, km/s."""
        return np.sqrt(self.baryon_vc2(R) + self.halo.vc2(R))

    def baryon_phi_midplane(self, R):
        t = baryon_tables()
        lr, lR = np.log(t["R"]), np.log(np.asarray(R, float))
        return sum(self._scale(n) * np.interp(lR, lr, t[f"{n}_phi"]) for n in BARYON_COMPONENTS)

    def baryon_mass_sphere(self, r):
        t = baryon_tables()
        lr, lR = np.log(t["R"]), np.log(np.asarray(r, float))
        return sum(self._scale(n) * np.interp(lR, lr, t[f"{n}_msph"]) for n in BARYON_COMPONENTS)

    def mass_sphere(self, r):
        """Total mass inside a sphere of radius r, Msun."""
        return self.baryon_mass_sphere(r) + self.halo.mass(r)

    def potential_midplane(self, R):
        """Phi(R, z=0), (km/s)^2, zero at infinity."""
        return self.baryon_phi_midplane(R) + self.halo.potential(R)

    def potential_far(self, r):
        """Phi at a large radius r, where the baryons act as a point mass."""
        mb = sum(self._scale(n) * baryon_tables()[f"{n}_msph"][-1] for n in BARYON_COMPONENTS)
        return -G_KPC * mb / r + self.halo.potential(r)

    def escape_speed(self, R, to: str | float = "inf"):
        """Speed needed at (R, z=0) to reach r_max: 'inf', '2R200', '3R200' or
        a radius in kpc. km/s."""
        phi = self.potential_midplane(R)
        if to == "inf":
            phi_far = 0.0
        else:
            r_max = {"2R200": 2 * self.halo.r200, "3R200": 3 * self.halo.r200}.get(to, to)
            phi_far = self.potential_far(float(r_max))
        return np.sqrt(2.0 * (phi_far - phi))

    def rho_dm(self, R):
        return self.halo.density(R)


# --------------------------------------------------------------------------
# Unit conversions
# --------------------------------------------------------------------------

#: 1 Msun/pc^3 in GeV/cm^3: Msun c^2 = 1.98841e30 kg * c^2 (IAU nominal mass
#: from GM_sun / G with CODATA 2018 G), 1 GeV = 1.602176634e-10 J, 1 pc =
#: 3.0856775814913673e18 cm.
def msun_pc3_to_gev_cm3() -> float:
    c = 299792458.0
    msun_kg = 1.3271244e20 / 6.67430e-11
    gev_j = 1.602176634e-10
    pc_cm = 3.0856775814913673e18
    return msun_kg * c * c / gev_j / pc_cm**3


if __name__ == "__main__":  # pragma: no cover - manual check
    t = build_baryon_tables(force=False)
    print(json.dumps({k: float(np.asarray(v).ravel()[0]) for k, v in t.items()}, indent=1)[:400])
