"""Why spectra change with temperature: Saha, Boltzmann and a grey model atmosphere.

Two equations do most of the work. Saha applied his to stars in 1920-21, Fowler and Milne
(1923) worked out where along the sequence each line should peak, and Payne (1925) turned the
method round and read off what stars are made of:

* Saha: how many atoms have lost an electron, from temperature and electron density;
* Boltzmann: how many atoms of an ion sit in a given energy level.

An absorption line is strong when many atoms sit in its lower level *compared with whatever
blurs the light in between the lines* (the continuous opacity). So the third ingredient is
the opacity of the continuum: H- ions in Sun-like stars, neutral hydrogen's bound-free
absorption in A and B stars, free electrons in O stars. We put all three into a grey, plane,
hydrostatic, LTE atmosphere of solar composition and compute equivalent widths.

This is a MODEL (labelled so in every figure) and a deliberately simple one: grey
temperature structure, LTE, no line blanketing. It is meant to explain where along the
sequence each line peaks, not to fit spectra; B13 does that with real model atmospheres.

Units are cgs, energies in eV. Sources: ionisation energies and levels from NIST ASD;
abundances from Asplund et al. (2009); continuous opacities from the fits in Gray,
The Observation and Analysis of Stellar Photospheres (3rd ed.), eqs 8.8-8.13, 8.17-8.18.
"""

from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

K_ERG = 1.380649e-16
K_EV = 8.617333262e-5
H_ERG = 6.62607015e-27
C_CM = 2.99792458e10
M_E = 9.1093837e-28
AMU = 1.66053907e-24
E_ESU = 4.80320471e-10
SIGMA_T = 6.6524587e-25
CHI_H = 13.598434

#: Abundance by number relative to hydrogen (Asplund et al. 2009, log eps - 12).
ABUND = {"H": 1.0, "He": 10**-1.07, "C": 10**-3.57, "O": 10**-3.31, "Na": 10**-5.76,
         "Mg": 10**-4.40, "Al": 10**-5.55, "Si": 10**-4.49, "S": 10**-4.88, "K": 10**-6.97,
         "Ca": 10**-5.66, "Ti": 10**-7.05, "Cr": 10**-6.36, "Fe": 10**-4.50, "Ni": 10**-5.78}
MASS = {"H": 1.008, "He": 4.0026, "C": 12.011, "O": 15.999, "Na": 22.990, "Mg": 24.305,
        "Al": 26.982, "Si": 28.086, "S": 32.06, "K": 39.098, "Ca": 40.078, "Ti": 47.867,
        "Cr": 51.996, "Fe": 55.845, "Ni": 58.693}
MU_PER_H = sum(ABUND[e] * MASS[e] for e in ABUND)       #: mass per hydrogen nucleus, amu

#: Ionisation energies, eV, neutral atom first.
CHI = {"H": (13.598434,), "He": (24.587389, 54.417765), "C": (11.260288, 24.383154),
       "O": (13.618055, 35.121112), "Na": (5.139077, 47.286369), "Mg": (7.646236, 15.035271),
       "Al": (5.985769, 18.828555), "Si": (8.151683, 16.345845, 33.493), "S": (10.360010, 23.33788),
       "K": (4.340664, 31.625), "Ca": (6.113155, 11.871719), "Ti": (6.828120, 13.5755),
       "Cr": (6.76651, 16.486305), "Fe": (7.902468, 16.19921), "Ni": (7.639878, 18.168838)}

#: Low-lying levels (statistical weight, energy in eV) for the partition functions.
LEVELS = {
    "H": [[(2, 0.0), (8, 10.1988), (18, 12.0875), (32, 12.7485), (50, 13.0545)], [(1, 0.0)]],
    "He": [[(1, 0.0), (3, 19.8196), (1, 20.6158), (9, 20.9641), (3, 21.2180)],
           [(2, 0.0), (8, 40.8130), (18, 48.3713), (32, 51.0166)], [(1, 0.0)]],
    "C": [[(1, 0.0), (3, 0.0020), (5, 0.0054), (5, 1.2637), (1, 2.6840), (5, 4.1826)],
          [(2, 0.0), (4, 0.0079), (12, 5.334)], [(1, 0.0)]],
    "O": [[(5, 0.0), (3, 0.0196), (1, 0.0281), (5, 1.9674), (1, 4.1897)],
          [(4, 0.0), (10, 3.325), (6, 5.017)], [(1, 0.0), (3, 0.014), (5, 0.038), (5, 2.51)]],
    "Na": [[(2, 0.0), (2, 2.1023), (4, 2.1044), (2, 3.1914), (10, 3.6170), (6, 3.7533)],
           [(1, 0.0)], [(6, 0.0)]],
    "Mg": [[(1, 0.0), (1, 2.7091), (3, 2.7116), (5, 2.7166), (3, 4.3458), (3, 5.1078)],
           [(2, 0.0), (2, 4.4224), (4, 4.4338), (2, 8.6547), (10, 8.8637)], [(1, 0.0)]],
    "Al": [[(2, 0.0), (4, 0.0139), (2, 3.1427), (10, 4.0215)], [(1, 0.0), (9, 4.644), (3, 7.42)],
           [(2, 0.0)]],
    "Si": [[(1, 0.0), (3, 0.0096), (5, 0.0277), (5, 0.7810), (1, 1.9087), (5, 4.1320)],
           [(2, 0.0), (4, 0.0356), (12, 5.31), (10, 6.857), (2, 8.121)],
           [(1, 0.0), (9, 6.55), (3, 10.276)], [(2, 0.0), (6, 8.87)]],
    "S": [[(5, 0.0), (3, 0.0491), (1, 0.0711), (5, 1.1454), (1, 2.7500)],
          [(4, 0.0), (10, 1.844), (6, 3.044)], [(1, 0.0), (3, 0.037), (5, 0.103), (5, 1.404)]],
    "K": [[(2, 0.0), (6, 1.616), (2, 2.607), (10, 2.670)], [(1, 0.0)], [(6, 0.0)]],
    "Ca": [[(1, 0.0), (1, 1.8794), (3, 1.8858), (5, 1.8989), (15, 2.5239), (5, 2.7090),
            (3, 2.9325), (3, 3.9102)],
           [(2, 0.0), (4, 1.6924), (6, 1.7000), (2, 3.1233), (4, 3.1510), (2, 6.4679), (10, 7.049)],
           [(1, 0.0)]],
    "Ti": [[(5, 0.0), (7, 0.0211), (9, 0.0480), (35, 0.836), (5, 0.8998), (9, 1.053), (21, 1.443),
            (30, 2.1)],
           [(4, 0.0), (6, 0.0117), (8, 0.0280), (10, 0.0488), (28, 0.138), (14, 0.592), (10, 1.0820),
            (12, 1.17), (18, 1.24)], [(5, 0.0), (7, 0.0230), (9, 0.0522)]],
    "Cr": [[(7, 0.0), (5, 0.9414), (25, 1.003), (35, 2.6)], [(6, 0.0), (30, 1.520), (20, 2.46)],
           [(25, 0.05)]],
    "Fe": [[(9, 0.0), (7, 0.0516), (5, 0.0873), (3, 0.1101), (1, 0.1213), (11, 0.8590),
            (9, 0.9146), (7, 0.9582), (5, 0.9901), (3, 1.0112), (21, 1.543), (15, 2.195), (33, 2.5)],
           [(10, 0.0), (8, 0.0477), (6, 0.0828), (4, 0.1069), (2, 0.1211), (10, 0.2322),
            (8, 0.3013), (6, 0.3521), (4, 0.3865), (20, 1.040), (12, 1.69), (40, 2.7)],
           [(25, 0.06)]],
    "Ni": [[(9, 0.0), (7, 0.0254), (5, 0.1091), (3, 0.2124), (7, 0.165), (5, 0.275), (5, 0.4228)],
           [(6, 0.0), (4, 0.1868), (28, 1.157)], [(21, 0.13)]],
}


def partition(element: str, stage: int, T):
    """Partition function from the low levels above (stage 0 = neutral)."""
    T = np.asarray(T, float)
    return sum(g * np.exp(-e / (K_EV * T)) for g, e in LEVELS[element][stage])


def saha_ratio(element: str, stage: int, T, ne):
    """n(stage + 1) / n(stage) for electron density ne (cm^-3)."""
    T = np.asarray(T, float)
    lam3 = (2 * np.pi * M_E * K_ERG * T / H_ERG**2) ** 1.5
    return (2 * lam3 / ne * partition(element, stage + 1, T) / partition(element, stage, T)
            * np.exp(-CHI[element][stage] / (K_EV * T)))


def ion_fractions(element: str, T, ne) -> list:
    """Fraction of the element's atoms in each ionisation stage."""
    rel = [np.ones(np.broadcast(np.asarray(T, float), np.asarray(ne, float)).shape)]
    for k in range(len(CHI[element])):
        rel.append(rel[-1] * saha_ratio(element, k, T, ne))
    tot = sum(rel)
    return [r / tot for r in rel]


def level_fraction(element: str, stage: int, g: float, e_low: float, T, ne):
    """Fraction of all atoms of the element that are in one level (Saha x Boltzmann)."""
    T = np.asarray(T, float)
    return (ion_fractions(element, T, ne)[stage] * g * np.exp(-e_low / (K_EV * T))
            / partition(element, stage, T))


def h2_fraction(T, n_h):
    """Fraction of hydrogen nuclei bound in H2 (dissociation equilibrium, log Kp fit of Tsuji 1973)."""
    th = 5039.78 / np.asarray(T, float)
    logkp = 12.739 - 5.1172 * th + 0.12572 * th**2 - 0.014149 * th**3 + 6.3021e-4 * th**4
    kp = 10.0**logkp                                    # P(H)^2 / P(H2), dyn/cm2
    ph_tot = n_h * K_ERG * T                            # as if all atomic
    ph = kp / 4 * (np.sqrt(1 + 8 * ph_tot / kp) - 1)    # P(H) + 2 P(H2) = ph_tot
    return 1.0 - np.clip(ph / ph_tot, 0.0, 1.0)


def electron_density(T, p_gas, n_iter: int = 60):
    """n_e and n_H from temperature and gas pressure (charge conservation), by bisection."""
    T, p_gas = np.broadcast_arrays(np.asarray(T, float), np.asarray(p_gas, float))
    n_tot = p_gas / (K_ERG * T)
    nuclei = sum(ABUND.values())
    lo, hi = np.log(n_tot * 1e-9), np.log(n_tot * 0.6)
    for _ in range(n_iter):
        ln_ne = 0.5 * (lo + hi)
        ne = np.exp(ln_ne)
        n_h = (n_tot - ne) / nuclei
        fh2 = h2_fraction(T, n_h)
        n_h = (n_tot - ne) / (nuclei - 0.5 * fh2)       # molecules halve the particle count
        charge = np.zeros_like(ne)
        for el in ABUND:
            f = ion_fractions(el, T, ne)
            charge = charge + ABUND[el] * sum(k * f[k] for k in range(1, len(f)))
        up = charge * n_h > ne
        lo, hi = np.where(up, ln_ne, lo), np.where(up, hi, ln_ne)
    return ne, n_h


# --- Continuous opacity --------------------------------------------------------------------------

def continuous_opacity(wave, T, ne, n_h, split: bool = False, t_levels=None):
    """Opacity per hydrogen nucleus (cm^2) at ``wave`` in A: H-, H I, electrons.

    Fits of Gray (2005): H- bound-free (8.11-8.12) and free-free (8.13), H I bound-free
    (8.8) and free-free (8.10), with stimulated emission. ``t_levels``: a what-if; hydrogen's
    levels are populated as at that temperature.
    """
    T, ne = np.asarray(T, float), np.asarray(ne, float)
    th = 5039.78 / T
    pe = ne * K_ERG * T
    lam = float(wave)
    stim = 1.0 - 10.0 ** (-th * 12398.42 / lam)
    neutral = ion_fractions("H", T, ne)[0] * (1.0 - h2_fraction(T, n_h))
    # H- bound-free
    a = (1.99654, -1.18267e-5, 2.64243e-6, -4.40524e-10, 3.23992e-14, -1.39568e-18, 2.78701e-23)
    alpha = sum(c * lam**k for k, c in enumerate(a)) * 1e-18 if lam < 16421 else 0.0
    hm_bf = 4.158e-10 * max(alpha, 0.0) * pe * th**2.5 * 10.0 ** (0.754 * th) * stim
    # H- free-free
    L = np.log10(lam)
    f0 = -2.2763 - 1.6850 * L + 0.76661 * L**2 - 0.053346 * L**3
    f1 = 15.2827 - 9.2846 * L + 1.99381 * L**2 - 0.142631 * L**3
    f2 = (-197.789 + 190.266 * L - 67.9775 * L**2 + 10.6913 * L**3 - 0.625151 * L**4)
    hm_ff = 1e-26 * pe * 10.0 ** (f0 + f1 * np.log10(th) + f2 * np.log10(th) ** 2)
    # H I bound-free: levels whose edge lies redward of lam, three explicitly, the rest as an integral
    n0 = int(np.ceil(np.sqrt(lam / 911.75)))
    tl = th if t_levels is None else 5039.78 / t_levels
    s = 0.0
    for n in (n0, n0 + 1, n0 + 2):
        gbf = 1.0 - 0.3456 / (lam * 1.09678e-3) ** (1 / 3) * (lam * 1.09678e-3 / n**2 - 0.5)
        s = s + gbf / n**3 * 10.0 ** (-tl * CHI_H * (1 - 1 / n**2))
    chi3 = CHI_H * (1 - 1 / (n0 + 3) ** 2)
    s = s + 0.4342945 / (2 * tl * CHI_H) * (10.0 ** (-chi3 * tl) - 10.0 ** (-CHI_H * tl))
    h_bf = 1.0449e-26 * lam**3 * s * stim
    chi_l = 12398.42 / lam
    gff = 1.0 + 0.3456 / (lam * 1.09678e-3) ** (1 / 3) * (0.4342945 / (th * chi_l) + 0.5)
    h_ff = 1.0449e-26 * lam**3 * gff * 0.4342945 / (2 * th * CHI_H) * 10.0 ** (-th * CHI_H) * stim
    e_sc = SIGMA_T * ne / n_h
    parts = {"H-": neutral * (hm_bf + hm_ff), "H I": neutral * (h_bf + h_ff), "electrons": e_sc}
    tot = sum(parts.values())
    return (tot, parts) if split else tot


# --- A grey atmosphere ------------------------------------------------------------------------------

LOG_TAU = np.linspace(-5.0, 2.0, 71)


@lru_cache(maxsize=1)
def _opacity_table():
    """ln kappa(5000 A) in cm2/g on a grid of log10 T and log10 P: solving for the electron
    density at every step of the integration would be slow."""
    from scipy.interpolate import RectBivariateSpline
    lt, lp = np.linspace(3.3, 5.0, 171), np.linspace(-3.0, 8.0, 111)
    T, P = np.meshgrid(10.0**lt, 10.0**lp, indexing="ij")
    ne, nh = electron_density(T, P)
    k = continuous_opacity(5000.0, T, ne, nh) / (MU_PER_H * AMU)
    return RectBivariateSpline(lt, lp, np.log(k), kx=1, ky=1)


def kappa5000(T, p) -> float:
    return float(np.exp(_opacity_table()(np.log10(T), np.log10(p))[0, 0]))


@lru_cache(maxsize=None)
def atmosphere(teff: float, logg: float) -> dict:
    """Grey LTE atmosphere: T(tau) of Eddington-Hopf, hydrostatic equilibrium on tau(5000 A).

    Radiation pressure is subtracted from gravity (it matters only for the hottest stars).
    """
    tau = 10.0**LOG_TAU
    hopf = 0.7104 - 0.1331 * np.exp(-3.4488 * tau)
    T = teff * (0.75 * (tau + hopf)) ** 0.25
    g0 = 10.0**logg
    flux = 5.670374e-5 * teff**4

    def slope(t, x, p):                                     # d ln P / d ln tau
        k = kappa5000(t, p)
        g = max(g0 - k * flux / C_CM, 0.05 * g0)
        return g * x / (k * p)

    p0 = 10.0
    for _ in range(40):                                     # surface: P = g tau / kappa(P)
        new = p0 * slope(T[0], tau[0], p0)
        if abs(np.log(new / p0)) < 1e-5:
            break
        p0 = np.sqrt(p0 * new)
    p = np.zeros_like(tau)
    p[0] = p0
    dl = np.log(tau[1] / tau[0])
    for k in range(len(tau) - 1):
        pm = p[k] * np.exp(0.5 * dl * slope(T[k], tau[k], p[k]))
        p[k + 1] = p[k] * np.exp(dl * slope(np.sqrt(T[k] * T[k + 1]), np.sqrt(tau[k] * tau[k + 1]), pm))
    ne, nh = electron_density(T, p)
    return {"teff": teff, "logg": logg, "tau": tau, "T": T, "p": p, "ne": ne, "nh": nh,
            "k5000": continuous_opacity(5000.0, T, ne, nh)}


SUN = (5777.0, 4.44)                          #: effective temperature and log g


@lru_cache(maxsize=None)
def atmosphere_with_solar_fog(teff: float, logg: float) -> dict:
    """What if the fog never thickened? The opacity per gram at each optical depth is the Sun's.

    A thicker fog hides the deep layers twice over: we see less gas, and thinner gas, because
    less weight lies above the layer that we see. So the pressure is worked out again.
    """
    sun = atmosphere(*SUN)
    tau = 10.0**LOG_TAU
    T = teff * (0.75 * (tau + 0.7104 - 0.1331 * np.exp(-3.4488 * tau))) ** 0.25
    kappa = sun["k5000"] / (MU_PER_H * AMU)
    g = np.maximum(10.0**logg - kappa * 5.670374e-5 * teff**4 / C_CM, 0.05 * 10.0**logg)
    dp = g * tau / kappa                                        # d P / d ln tau
    p = dp[0] + np.concatenate([[0.0], np.cumsum(0.5 * (dp[1:] + dp[:-1]) * np.diff(np.log(tau)))])
    ne, nh = electron_density(T, p)
    return {"teff": teff, "logg": logg, "tau": tau, "T": T, "p": p, "ne": ne, "nh": nh, "k5000": sun["k5000"]}


def planck(wave, T):
    """B_lambda up to a constant that cancels in line depths."""
    return 1.0 / np.expm1(1.43877688 / (wave * 1e-8 * T))


def emergent_flux(atm: dict, kappa_ratio, wave: float):
    """LTE flux for opacity kappa = kappa_ratio x kappa(5000 A); kappa_ratio is (nwave, ndepth)."""
    lt = np.log(atm["tau"])
    integrand = kappa_ratio * atm["tau"]
    steps = 0.5 * (integrand[:, 1:] + integrand[:, :-1]) * np.diff(lt)
    t = np.concatenate([integrand[:, :1], integrand[:, :1] + np.cumsum(steps, axis=1)], axis=1)
    b = planck(wave, atm["T"])
    # F = 2 int B dE3: exact for B piecewise linear in optical depth
    from scipy.special import expn
    e3 = expn(3, np.minimum(t, 700.0))
    db = np.diff(b) / np.maximum(np.diff(t, axis=1), 1e-300)
    e4 = expn(4, np.minimum(t, 700.0))
    surf = b[0] * (0.5 - e3[:, 0])
    seg = b[:-1] * e3[:, :-1] - b[1:] * e3[:, 1:] + db * (e4[:, :-1] - e4[:, 1:])
    deep = b[-1] * e3[:, -1]
    return 2.0 * (surf + seg.sum(axis=1) + deep)


# --- Line profiles ----------------------------------------------------------------------------------

@lru_cache(maxsize=1)
def _holtsmark():
    """The Holtsmark distribution W(beta) of electric microfields from randomly placed charges."""
    beta = np.concatenate([np.linspace(0.0, 20.0, 401), np.geomspace(20.5, 60.0, 60)])
    y = np.linspace(0.0, 14.0, 20001)
    e = np.exp(-(y**1.5)) * y
    w = np.array([2 * b / np.pi * np.trapezoid(e * np.sin(b * y), y) for b in beta])
    far = beta > 25
    w[far] = 1.496 * beta[far] ** -2.5 * (1 + 5.107 * beta[far] ** -1.5)
    return beta, w


def stark_scale(lower: int, upper: int, ne, z: int = 1):
    """Shift (A) of a hydrogenic line in the typical electric field F0 = 1.25e-9 N^(2/3).

    Shift = K F with K = 5.5e-5 (n n')^4 / (n'^2 - n^2) A per esu/cm^2 (Underhill & Waddell
    1959; Hubeny, Hummer & Lanz 1994). Electrons push on the atom as ions do, so N counts
    both: 2 n_e. That holds far out in the wings. Near the core it is a shortcut, but a good
    one for H-beta: its full width at half maximum comes out within 6% of simulated plasmas
    (4.8 nm (n_e / 1e17 cm^-3)^0.681; Gigosos, Gonzalez & Cardenoso 2003) from 1e14 to 1e17
    electrons per cm^3. It leaves out the narrow centre that H-alpha has.
    """
    k = 5.5e-5 * (lower * upper) ** 4 / (upper**2 - lower**2) / z**5
    return k * 1.25e-9 * (2.0 * np.asarray(ne, float)) ** (2 / 3)


def stark_profile(dlam, lower: int, upper: int, ne, z: int = 1):
    """Quasi-static linear Stark profile, per Angstrom, both wings: Holtsmark's fields."""
    beta_t, w_t = _holtsmark()
    d0 = stark_scale(lower, upper, ne, z)
    beta = np.abs(np.asarray(dlam, float))[:, None] / d0[None, :]
    w = np.where(beta < 60, np.interp(beta, beta_t, w_t), 1.496 * np.maximum(beta, 1.0) ** -2.5)
    return 0.5 * w / d0[None, :]


def voigt(dlam, sigma_d, gamma_l):
    """Voigt profile per Angstrom: Gaussian sigma and Lorentzian half width, both in A."""
    from scipy.special import wofz
    z = (np.asarray(dlam, float)[:, None] + 1j * gamma_l[None, :]) / (np.sqrt(2) * sigma_d[None, :])
    return wofz(z).real / (np.sqrt(2 * np.pi) * sigma_d[None, :])


#: Lines of the model: element, stage, g_low, E_low (eV), gf, vacuum wavelength (A), and how
#: the line is broadened. Oscillator strengths from NIST ASD. "stark" = hydrogenic (n, n');
#: a number = Lorentzian Stark half width in A at n_e = 1e16 (Griem 1974, for He I 4471).
LINES = {
    "Hdelta": [("H", 0, 8, 10.1988, 8 * 0.02209, 4102.89, ("stark", 2, 6))],
    "Hgamma": [("H", 0, 8, 10.1988, 8 * 0.04467, 4341.68, ("stark", 2, 5))],
    "Hbeta": [("H", 0, 8, 10.1988, 8 * 0.1193, 4862.68, ("stark", 2, 4))],
    "Ca II K": [("Ca", 1, 2, 0.0, 10**0.135, 3934.77, None)],
    "Ca I 4227": [("Ca", 0, 1, 0.0, 10**0.244, 4227.92, None)],
    "Na D": [("Na", 0, 2, 0.0, 10**0.108, 5891.58, None), ("Na", 0, 2, 0.0, 10**-0.194, 5897.56, None)],
    "Mg b": [("Mg", 0, 5, 2.7166, 10**-0.167, 5185.05, None), ("Mg", 0, 3, 2.7116, 10**-0.393, 5174.13, None),
             ("Mg", 0, 1, 2.7091, 10**-0.870, 5168.76, None)],
    "Mg II 4481": [("Mg", 1, 10, 8.8637, 10**0.973, 4482.38, 0.05)],
    "He I 4471": [("He", 0, 9, 20.9641, 10**0.053, 4472.73, 0.75)],
    "He II 4542": [("He", 1, 32, 51.0166, 32 * 0.0187, 4542.86, ("stark", 4, 9))],
}

XI = 2.0e5          #: microturbulence, cm/s


def _collision_halfwidth(element, stage, e_low, wave, atm):
    """Lorentz half width in A from collisions with neutral hydrogen, plus natural width.

    Unsoeld's (1955) van der Waals formula, gamma = 17 C6^0.4 v^0.6 n(H), with C6 from the
    sizes of the two orbits; times 1.6, about what quantum calculations of collisions with
    hydrogen (Anstee, Barklem & O'Mara) find on top of it for strong lines such as Na D.
    """
    e_up = e_low + 12398.42 / wave
    ion, z2 = CHI[element][stage], (stage + 1) ** 2
    c6 = 0.3e-30 * z2 * abs(1 / max(ion - e_up, 0.3) ** 2 - 1 / (ion - e_low) ** 2)
    n_h1 = atm["nh"] * ion_fractions("H", atm["T"], atm["ne"])[0]
    v = np.sqrt(8 * K_ERG * atm["T"] / np.pi * (1 / MASS[element] + 1 / MASS["H"]) / AMU)
    gamma = 1.6 * 17.0 * c6**0.4 * v**0.6 * n_h1 + 1.5e8
    return gamma / (4 * np.pi) * wave**2 * 1e-8 / C_CM


#: Surface gravity of main-sequence stars against temperature (from E. Mamajek's table).
MS_TEFF = (3000, 3500, 4000, 5000, 6000, 7000, 8500, 10_000, 15_000, 20_000, 30_000, 42_000)
MS_LOGG = (5.05, 4.85, 4.68, 4.55, 4.42, 4.27, 4.22, 4.17, 4.12, 4.10, 4.05, 3.95)


def main_sequence_logg(teff):
    return np.interp(np.log(teff), np.log(MS_TEFF), MS_LOGG)


#: The switches of line_profile: what the model is made to forget.
PHYSICS = ("full", "never ionised", "no hydrogen fog", "no excitation", "the Sun's fog")
T_FROZEN = 9000.0                             #: "no excitation" keeps the levels as they are at this temperature
#: Four more switches, for the fall of H-beta beyond its maximum (why_hbeta_falls).
FALL = ("levels tied", "contrast kept", "both", "both, no electrons")
T_PEAK = 9400.0                               #: where the model's H-beta is strongest on the main sequence


def _fog_per_level2(wave, T):
    """Hydrogen's continuous opacity per atom in level 2. The light between the Balmer lines is
    absorbed from level 3 and up, and these fill faster than level 2 when the gas heats up."""
    T = np.asarray(T, float)
    ne = np.full_like(T, 1e14)                 # any value: it cancels
    k = continuous_opacity(wave, T, ne, 1e16, split=True)[1]["H I"]
    return k / ion_fractions("H", T, ne)[0] / np.exp(-10.1988 / (K_EV * T))


def _fog(wave, atm, physics: str, hydrogen: bool):
    """Continuous opacity under a switch; ``hydrogen``: the line's own element makes the fog too."""
    if physics == "the Sun's fog":
        atm = atmosphere(*SUN)
    T, ne, nh = atm["T"], atm["ne"], atm["nh"]
    frozen = T_FROZEN if physics == "no excitation" and hydrogen else None
    tot, p = continuous_opacity(wave, T, ne, nh, split=True, t_levels=frozen)
    if physics == "no hydrogen fog":
        return p["H-"] + p["electrons"]
    if physics == "never ionised" and hydrogen:
        return (p["H-"] + p["H I"]) / ion_fractions("H", T, ne)[0] + p["electrons"]
    if physics in FALL and physics != "contrast kept":
        tie = _fog_per_level2(wave, T_PEAK) / _fog_per_level2(wave, T)
        return p["H-"] + p["H I"] * tie + (0.0 if physics == FALL[-1] else p["electrons"])
    return tot


@lru_cache(maxsize=None)
def line_profile(name: str, teff: float, logg: float, physics: str = "full", half_window: float = 60.0):
    """(wavelength, flux / continuum) of a line from the grey LTE atmosphere.

    ``physics`` makes the model forget one thing at a time, to see what each ingredient does.
    The first three keep the atmosphere's temperature and electron density as they are:

    * "never ionised": the absorbing element stays in the stage that makes the line. For
      hydrogen this must also apply to the fog, which is made of the same neutral atoms;
    * "no hydrogen fog": the continuum comes from H- and electrons only;
    * "no excitation": the lower level keeps the share of its ion that it has at 9,000 K (for
      hydrogen again the fog's levels too);
    * "the Sun's fog": the opacity at each optical depth is the Sun's, whatever the
      temperature, and the gas pressure follows from that (atmosphere_with_solar_fog).

    And for hydrogen stars hotter than T_PEAK:

    * "levels tied": the fog-making levels 3 and up keep the ratio to level 2 of T_PEAK;
    * "contrast kept": the gas shines like that of a star of T_PEAK, whose blue light changes
      more between deep and high layers;
    * "both", and "both, no electrons" (free electrons scatter nothing either).
    """
    if physics not in PHYSICS + FALL:
        raise ValueError(physics)
    atm = (atmosphere_with_solar_fog if physics == "the Sun's fog" else atmosphere)(teff, logg)
    T, ne = atm["T"], atm["ne"]
    comps = LINES[name]
    w0 = float(np.mean([c[5] for c in comps]))
    off = np.concatenate([[0.0], np.geomspace(0.003, half_window, 260)])
    grid = np.unique(np.concatenate([np.concatenate([-off, off]) + (c[5] - w0) for c in comps]))
    kc, k5000 = (_fog(w, atm, physics, comps[0][0] == "H") for w in (w0, 5000.0))
    kl = np.zeros((len(grid), len(T)))
    for el, stage, g, e_low, gf, wave, broad in comps:
        ion = ion_fractions(el, T, ne)[stage]
        level = np.exp(-e_low / (K_EV * T)) / partition(el, stage, T)          # per statistical weight
        if physics == "never ionised":
            ion = np.ones_like(T)
        elif physics == "no excitation":
            level = np.full_like(T, np.exp(-e_low / (K_EV * T_FROZEN)) / partition(el, stage, T_FROZEN))
        pop = ion * level * ABUND[el]
        if el == "H":
            pop = pop * (1.0 - h2_fraction(T, atm["nh"]))
        stim = 1.0 - np.exp(-1.43877688 / (wave * 1e-8 * T))
        # cross section integrated over wavelength (cm2 A): pi e^2/(m c^2) lambda^2 gf
        sig = np.pi * E_ESU**2 / (M_E * C_CM**2) * (wave * 1e-8) ** 2 * 1e8 * gf
        dl = grid + w0 - wave
        sigma_d = wave / C_CM * np.sqrt(K_ERG * T / (MASS[el] * AMU) + XI**2 / 2)
        if isinstance(broad, tuple):
            z = {"H": 1, "He": 2}[el]
            st = stark_profile(dl, broad[1], broad[2], ne, z)
            dop = voigt(dl, sigma_d, np.full_like(T, 1e-4))
            core = sigma_d / (sigma_d + stark_scale(broad[1], broad[2], ne, z))     # which mechanism rules the core
            phi = np.maximum(core[None, :] * dop, st)
            phi = phi / np.maximum(np.trapezoid(phi, grid, axis=0), 1.0)
        else:
            hw = _collision_halfwidth(el, stage, e_low, wave, atm)
            if broad:
                hw = hw + broad * ne / 1e16
            phi = voigt(dl, sigma_d, hw)
        kl += pop * stim * sig * phi
    light = dict(atm, T=T * T_PEAK / teff) if physics in FALL and physics != "levels tied" else atm
    ratio_c = (kc / k5000)[None, :]
    fc = emergent_flux(light, ratio_c, w0)[0]
    return w0 + grid, emergent_flux(light, ratio_c + kl / k5000, w0) / fc


def fog_share(teff: float, logg: float, wave: float = 4862.68, tau: float = 0.3) -> dict:
    """Who absorbs between the lines: shares of the continuous opacity at one optical depth."""
    a = atmosphere(teff, logg)
    k = int(np.argmin(np.abs(a["tau"] - tau)))
    tot, p = continuous_opacity(wave, a["T"], a["ne"], a["nh"], split=True)
    return {n: float(v[k] / tot[k]) for n, v in p.items()}


def line_strength(name: str, teff: float, logg: float, physics: str = "full") -> float:
    """Total equivalent width in A (positive = absorption)."""
    w, r = line_profile(name, teff, logg, physics)
    return float(np.trapezoid(1.0 - r, w))


#: Which measuring window of spectra.py goes with which model line.
WINDOW = {"He II 4542": "HeII 4542", "He I 4471": "HeI 4471"}


@lru_cache(maxsize=None)
def index_strength(name: str, teff: float, logg: float, physics: str = "full") -> float:
    """The model line measured as we measure stars: blurred to SDSS resolution, same windows."""
    import spectra as S
    import stars  # noqa: F401 - registers the narrow helium windows
    key = WINDOW.get(name, name)
    (b0, _), _, (_, r1) = S.INDEX[key]
    w, r = line_profile(name, teff, logg, physics)
    lg = np.arange(np.floor(np.log10(b0 - 25) / S.DLOG), np.ceil(np.log10(r1 + 25) / S.DLOG)) * S.DLOG
    fine = np.arange(lg[0], lg[-1] + S.DLOG, S.DLOG / 8)
    y = np.interp(10.0**fine, w, r, left=1.0, right=1.0)
    y = S.gaussian_smooth(y, 1.1 * 8)
    y = np.interp(lg, fine, y)
    return float(S.equivalent_width(np.round(lg, 7), y, key))


#: Lines whose model is measured in the same windows as the stars. The helium lines and Na D are
#: taken whole: switch off a cause, and they outgrow their narrow windows.
WINDOWED = ("Hbeta", "Ca II K", "Mg b")


def strength(name: str, teff: float, logg: float, physics: str = "full") -> float:
    """Equivalent width of a model line as the figures, the page and the README quote it."""
    return (index_strength if name in WINDOWED else line_strength)(name, teff, logg, physics)


def level_population_peak(pe: float) -> float:
    """Textbook version: temperature at which most hydrogen atoms sit in n = 2, at fixed electron pressure."""
    T = np.linspace(5000.0, 25_000.0, 20_001)
    f = level_fraction("H", 0, 8, 10.1988, T, pe / (K_ERG * T))
    return float(T[np.argmax(f)])


def strength_peak(name: str, logg, lo: float, hi: float, physics: str = "full") -> float:
    """Temperature at which the model line is strongest (parabola through a 250 K grid).

    ``logg`` None: the gravity of the main sequence at each temperature.
    """
    t = np.arange(lo, hi + 1, 250.0)
    e = np.array([strength(name, float(x), float(main_sequence_logg(x)) if logg is None else logg, physics) for x in t])
    k = int(np.argmax(e))
    if k in (0, len(t) - 1):
        return float(t[k])
    a, b, c = e[k - 1:k + 2]
    return float(t[k] + 125.0 * (a - c) / (a - 2 * b + c))


def why_hbeta_falls(teff: float = 20_000.0) -> dict:
    """By what factor H-beta weakens from its maximum to ``teff``, with causes switched off."""
    ew = lambda t, ph: strength("Hbeta", t, float(main_sequence_logg(t)), ph)                   # noqa: E731
    return {ph: ew(T_PEAK, ph) / ew(teff, ph) for ph in ("full", "never ionised") + FALL}


# --- TiO ----------------------------------------------------------------------------------------------

def tio_fraction(T, p_gas):
    """Fraction of titanium bound in TiO, from dissociation equilibrium (Saha for molecules).

    Constants: D0 = 6.87 eV, B = 0.5338 cm^-1, omega = 1009 cm^-1, ground state X3-Delta
    (g = 2 per spin component at 0, 97 and 204 cm^-1), a1-Delta at 0.43 eV, d1-Sigma at 0.70 eV.
    Oxygen left over after CO has taken all the carbon.
    """
    T = np.asarray(T, float)
    ne, nh = electron_density(T, p_gas)
    n_o = np.maximum(ABUND["O"] - ABUND["C"], 0) * nh
    mu = MASS["Ti"] * MASS["O"] / (MASS["Ti"] + MASS["O"]) * AMU
    kt_cm = 0.6950348 * T
    q_el = 2 * (1 + np.exp(-97 / kt_cm) + np.exp(-204 / kt_cm)) + 2 * np.exp(-0.43 / (K_EV * T)) \
        + np.exp(-0.70 / (K_EV * T))
    q_tio = q_el * kt_cm / 0.5338 / (1 - np.exp(-1009.0 / kt_cm))
    kn = ((2 * np.pi * mu * K_ERG * T / H_ERG**2) ** 1.5 * partition("Ti", 0, T) * partition("O", 0, T)
          / q_tio * np.exp(-6.87 / (K_EV * T)))              # n(Ti) n(O) / n(TiO)
    f = ion_fractions("Ti", T, ne)
    return 1.0 / (1.0 + kn / (n_o * f[0]))
