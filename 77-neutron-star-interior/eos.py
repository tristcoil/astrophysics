"""Equations of state, packed so the TOV solver can evaluate them fast.

Every equation of state (EOS) here is written as a function of the
*pseudo-enthalpy* h = ln[(epsilon + p) / (rho c^2)], where epsilon is the
total energy density, p the pressure and rho the rest-mass density. In a star
in hydrostatic equilibrium h falls smoothly from its central value to exactly 0
at the surface, which is why it is the natural variable to integrate in
(Lindblom 1992).

Units are geometric (G = c = 1) with lengths in km: energy density, pressure
and rest-mass density are all in km^-2, masses in km (1 Msun = 1.4766 km).

Four kinds of EOS are supported, each packed into one float array ``par``:

* ``KIND_PP`` -- a piecewise polytrope, exactly as in LALSuite: Read et al.
  (2009)'s four-piece fit to the SLy crust, joined to three core polytropes
  with fixed dividing densities 10^14.7 and 10^15 g/cm^3;
* ``KIND_TABLE`` -- a tabulated EOS (p, epsilon), e.g. LALSuite's tables,
  interpolated as a power law between nodes;
* ``KIND_FERMI`` -- the ideal (non-interacting) neutron Fermi gas at T = 0 that
  Oppenheimer & Volkoff used in 1939;
* ``KIND_INCOMPRESSIBLE`` -- constant energy density (test case with an exact
  solution, Schwarzschild 1916).
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from numba import njit

import config as cfg

# --- units ------------------------------------------------------------------------

#: g/cm^3 -> km^-2 (multiply by G/c^2, then cm^-2 -> km^-2)
RHO_CGS_TO_KM = cfg.G_CGS / cfg.C_CGS**2 * 1e10
#: dyn/cm^2 (or erg/cm^3) -> km^-2 (multiply by G/c^4)
P_CGS_TO_KM = cfg.G_CGS / cfg.C_CGS**4 * 1e10
#: one solar mass in km (G Msun / c^2, IAU 2015 nominal G Msun)
MSUN_KM = cfg.GM_SUN_CGS / cfg.C_CGS**2 / 1e5
#: MeV/fm^3 -> km^-2
MEVFM3_TO_KM = cfg.MEV_FM3_TO_CGS * P_CGS_TO_KM
#: LALSuite tables are geometric in m^-2; -> km^-2
LAL_SI_TO_KM = 1e6
#: nuclear saturation density (n_0 = 0.16 fm^-3) as a rest-mass density, g/cm^3
RHO_SAT_CGS = 0.16e39 * cfg.M_BARYON_G

KIND_PP, KIND_TABLE, KIND_FERMI, KIND_INCOMPRESSIBLE = 0, 1, 2, 3


@dataclass
class EOS:
    """A packed equation of state plus bookkeeping for plots and checks."""

    name: str
    kind: int
    par: np.ndarray
    #: pseudo-enthalpies (descending) where the EOS changes piece: the TOV grid
    #: puts a node exactly on each so RK4 never steps across a kink.
    breaks: np.ndarray = field(default_factory=lambda: np.zeros(0))
    #: largest pseudo-enthalpy at which the EOS is defined
    h_max: float = 2.0
    #: pseudo-enthalpy of the crust-core transition (for crust integrals)
    h_crust: float = 0.0
    meta: dict = field(default_factory=dict)
    #: RK4 steps between the crust-core boundary and the surface. Smooth
    #: polytropic crusts converge with 60; tables, whose slope jumps at every
    #: node, need ~600 for the tidal Love number to settle (to ~1e-4).
    crust_steps: int = 60


# --- evaluation (numba) ------------------------------------------------------------------

@njit(cache=True)
def eos_eval(h, kind, par):
    """Return (p, epsilon, c_s^2, rho) at pseudo-enthalpy h >= 0, in km^-2."""
    if h <= 0.0:
        return 0.0, 0.0, 0.0, 0.0
    if kind == 0:  # piecewise polytrope: par = [n, (h_i, K_i, n_i, a_i) * n]
        npc = int(par[0])
        i = npc - 1
        while i > 0 and h <= par[1 + 4 * i]:
            i -= 1
        k = par[2 + 4 * i]
        n = par[3 + 4 * i]
        a = par[4 + 4 * i]
        eh = np.exp(h)
        num = eh - 1.0 - a  # negative on pieces with Gamma < 1 (n < 0): fine
        x = num / ((n + 1.0) * k)
        if x <= 0.0:
            return 0.0, 0.0, 0.0, 0.0
        rho = x ** n
        p = k * x ** (n + 1.0)
        e = rho * (1.0 + a + n * eh) / (n + 1.0)
        cs2 = num / (n * eh)
        return p, e, cs2, rho
    elif kind == 1:  # table: par = [N, lnh(N), lnp(N), lne(N)]
        nn = int(par[0])
        lnh = np.log(h)
        o_h = 1
        o_p = 1 + nn
        o_e = 1 + 2 * nn
        if lnh <= par[o_h]:
            # below the table: continue the first interval's power laws
            j = 0
        elif lnh >= par[o_h + nn - 1]:
            j = nn - 2
        else:
            lo = 0
            hi = nn - 1
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if par[o_h + mid] <= lnh:
                    lo = mid
                else:
                    hi = mid
            j = lo
        dh = par[o_h + j + 1] - par[o_h + j]
        bp = (par[o_p + j + 1] - par[o_p + j]) / dh
        be = (par[o_e + j + 1] - par[o_e + j]) / dh
        p = np.exp(par[o_p + j] + bp * (lnh - par[o_h + j]))
        e = np.exp(par[o_e + j] + be * (lnh - par[o_h + j]))
        cs2 = (p * bp) / (e * be) if be > 0.0 else 1.0
        rho = (e + p) * np.exp(-h)
        return p, e, cs2, rho
    elif kind == 2:  # ideal neutron Fermi gas: par = [energy-density scale]
        scale = par[0]
        x2 = np.exp(2.0 * h) - 1.0
        x = np.sqrt(x2)
        sq = np.sqrt(1.0 + x2)
        ash = np.arcsinh(x)
        e = scale * (x * (2.0 * x2 + 1.0) * sq - ash)
        p = scale / 3.0 * (x * (2.0 * x2 - 3.0) * sq + 3.0 * ash)
        cs2 = x2 / (3.0 * (1.0 + x2))
        rho = (e + p) * np.exp(-h)
        return p, e, cs2, rho
    else:  # incompressible: par = [epsilon_0]
        e0 = par[0]
        p = e0 * (np.exp(h) - 1.0)
        return p, e0, 1e30, (e0 + p) * np.exp(-h)


# --- piecewise polytropes (Read et al. 2009, LALSuite's construction) -------------------

#: SLy crust fit, cgs: Read et al. Table II with LALSuite's extra digits.
#: K is for p in dyn/cm^2 (Read et al.'s printed K must be multiplied by c^2).
SLY_CRUST_RHO = np.array([0.0, 2.44033979e7, 3.78358138e11, 2.62780487e12])
SLY_CRUST_K = np.array([6.11252036792443e12, 9.54352947022931e14,
                        4.787640050002652e22, 3.593885515256112e13])
SLY_CRUST_GAMMA = np.array([1.58424999, 1.28732904, 0.62223344, 1.35692395])


def pp_pieces(logp1: float, g1: float, g2: float, g3: float):
    """Pieces (rho_start [g/cm^3], K [cgs], Gamma) of the 4-parameter model.

    Follows LALSuite's XLALSimNeutronStarEOS4ParameterPiecewisePolytrope:
    the first core polytrope is joined to the crust where the two cross; if
    that density falls outside (2.6e12, 10^14.7) g/cm^3 an extra polytrope
    bridges 5e12 -> 1e13 g/cm^3. ``logp1`` is log10 of p in dyn/cm^2 at
    rho1 = 10^14.7 g/cm^3.
    """
    rho1, rho2 = cfg.RHO1_CGS, cfg.RHO2_CGS
    p1 = 10.0**logp1
    k1 = p1 / rho1**g1
    k2 = p1 / rho1**g2
    k3 = k2 * rho2 ** (g2 - g3)
    rho0 = (SLY_CRUST_K[3] / k1) ** (1.0 / (g1 - SLY_CRUST_GAMMA[3]))
    rhos = list(SLY_CRUST_RHO)
    ks = list(SLY_CRUST_K)
    gs = list(SLY_CRUST_GAMMA)
    if SLY_CRUST_RHO[3] < rho0 < rho1:
        rhos += [rho0, rho1, rho2]
        ks += [k1, k2, k3]
        gs += [g1, g2, g3]
        joined = False
    else:
        rj1, rj2 = 5.0e12, 1.0e13
        pj1 = SLY_CRUST_K[3] * rj1 ** SLY_CRUST_GAMMA[3]
        pj2 = k1 * rj2**g1
        gj = np.log(pj2 / pj1) / np.log(rj2 / rj1)
        kj = pj1 / rj1**gj
        rhos += [rj1, rj2, rho1, rho2]
        ks += [kj, k1, k2, k3]
        gs += [gj, g1, g2, g3]
        joined = True
    return np.array(rhos), np.array(ks), np.array(gs), joined


def pack_pp(rho_cgs, k_cgs, gamma) -> tuple[np.ndarray, np.ndarray]:
    """Convert pieces to geometric units and compute a_i, h_i (LALSuite eq.)."""
    npc = len(gamma)
    rho = rho_cgs * RHO_CGS_TO_KM
    # K: p_geom = K_geom rho_geom^Gamma with p_geom = p * G/c^4 and rho_geom = rho * G/c^2
    k = k_cgs * P_CGS_TO_KM / RHO_CGS_TO_KM**gamma
    par = np.zeros(1 + 4 * npc)
    par[0] = npc
    a_prev = n_prev = 0.0
    hs = np.zeros(npc)
    for i in range(npc):
        n = 1.0 / (gamma[i] - 1.0)
        p_i = k[i] * rho[i] ** gamma[i]
        if i == 0:
            a = 0.0
            enth = 1.0
        else:
            a = a_prev + (n_prev - n) * p_i / rho[i]
            enth = 1.0 + a + (n + 1.0) * p_i / rho[i]
        hs[i] = np.log(enth)
        par[1 + 4 * i: 5 + 4 * i] = (hs[i], k[i], n, a)
        a_prev, n_prev = a, n
    return par, hs


def h_of_rho_pp(par: np.ndarray, rho_start_km: np.ndarray, rho_km: float) -> float:
    """Pseudo-enthalpy at a rest-mass density (km^-2) for a packed polytrope."""
    i = int(np.searchsorted(rho_start_km, rho_km, side="right")) - 1
    i = max(i, 0)
    _, k, n, a = par[1 + 4 * i: 5 + 4 * i]
    return float(np.log(1.0 + a + (n + 1.0) * k * rho_km ** (1.0 / n)))


def make_pp(logp1: float, g1: float, g2: float, g3: float, name: str = "PP") -> EOS:
    rho, k, gam, joined = pp_pieces(logp1, g1, g2, g3)
    par, hs = pack_pp(rho, k, gam)
    rho_t = crust_core_rho_cgs()
    eos = EOS(name=name, kind=KIND_PP, par=par, breaks=np.sort(hs[1:])[::-1].copy(),
              h_max=3.0, meta=dict(logp1=logp1, gammas=(g1, g2, g3), joined=joined,
                                   rho_cgs=rho, gamma=gam, h_start=hs))
    eos.h_crust = h_of_rho_pp(par, rho * RHO_CGS_TO_KM, rho_t * RHO_CGS_TO_KM)
    return eos


def crust_core_rho_cgs() -> float:
    """SLy's crust-core transition, n = 0.076 fm^-3 (Douchin & Haensel 2001)."""
    return 0.076e39 * cfg.M_BARYON_G


# --- tabulated equations of state ---------------------------------------------------------

def _gl_nodes(n=16):
    x, w = np.polynomial.legendre.leggauss(n)
    return x, w


def pack_table(p_km: np.ndarray, e_km: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Pack a (p, epsilon) table, computing h = int dp / (epsilon + p).

    Between nodes epsilon(p) is a power law; the integral is done with
    16-point Gauss-Legendre in ln p per interval. Below the first node the
    first interval's power law is continued to p = 0 (adds ~1e-8 to h).
    Nodes with equal pressure (a first-order phase transition) are separated
    by a relative 1e-10 in p so h stays strictly increasing.
    """
    p = np.array(p_km, dtype=float)
    e = np.array(e_km, dtype=float)
    keep = (p > 0) & (e > 0)
    p, e = p[keep], e[keep]
    order = np.argsort(p, kind="stable")
    p, e = p[order], e[order]
    for i in range(1, len(p)):
        if p[i] <= p[i - 1]:
            p[i] = p[i - 1] * (1.0 + 1e-10)
    lp, le = np.log(p), np.log(e)
    x, w = _gl_nodes()
    h = np.zeros(len(p))
    s0 = (le[1] - le[0]) / (lp[1] - lp[0])  # epsilon ~ p^s0 below the table
    # h(p0) = int_0^p0 dp / (e0 (p/p0)^s0 + p) ~ p0/(e0 (1 - s0)) for p << e
    h[0] = p[0] / (e[0] * (1.0 - s0)) if s0 < 1 else p[0] / e[0]
    # all intervals at once (16 Gauss-Legendre points in ln p each)
    s = (le[1:] - le[:-1]) / (lp[1:] - lp[:-1])
    lpm = 0.5 * (lp[:-1] + lp[1:])
    half = 0.5 * (lp[1:] - lp[:-1])
    lpq = lpm[:, None] + half[:, None] * x
    pq = np.exp(lpq)
    eq = np.exp(le[:-1, None] + s[:, None] * (lpq - lp[:-1, None]))
    h[1:] = h[0] + np.cumsum(half * np.sum(w * pq / (eq + pq), axis=1))
    par = np.concatenate([[len(p)], np.log(h), lp, le])
    return par, h


def load_lalsuite_table(name: str) -> tuple[np.ndarray, np.ndarray]:
    """(p, epsilon) in km^-2 from a LALSuite .dat.gz table.

    LALSuite has two formats (LALSimNeutronStarEOSTabular.c): the old one,
    two columns p and epsilon in geometric m^-2; and the newer CompOSE-based
    one with nine columns: index, n_B [fm^-3], epsilon [g/cm^3], p [dyn/cm^2],
    mu_B, mu_e, H, Y_e, c_s^2."""
    path = cfg.RAW_DIR / "eos" / "lalsuite" / f"LALSimNeutronStarEOS_{name}.dat.gz"
    with gzip.open(path, "rt") as f:
        rows = [line.split() for line in f if line.strip() and not line.startswith("#")]
    arr = np.array(rows, dtype=float)
    if arr.shape[1] >= 9:
        return arr[:, 3] * P_CGS_TO_KM, arr[:, 2] * RHO_CGS_TO_KM
    return arr[:, 0] * LAL_SI_TO_KM, arr[:, 1] * LAL_SI_TO_KM


def make_table(p_km, e_km, name="table", rho_crust_cgs: float | None = None) -> EOS:
    par, h = pack_table(p_km, e_km)
    # every table node is a kink of the interpolant: put an RK4 node on each
    eos = EOS(name=name, kind=KIND_TABLE, par=par, h_max=float(h[-1]),
              breaks=np.sort(h)[::-1].copy(), crust_steps=600,
              meta=dict(p=np.asarray(p_km), e=np.asarray(e_km), h=h))
    rho_t = rho_crust_cgs if rho_crust_cgs is not None else crust_core_rho_cgs()
    eos.h_crust = h_of_rho_table(eos, rho_t * RHO_CGS_TO_KM)
    return eos


def h_of_rho_table(eos: EOS, rho_km: float) -> float:
    nn = int(eos.par[0])
    hs = np.exp(eos.par[1:1 + nn])
    # rest-mass density at the nodes, rho = (epsilon + p) e^-h (as eos_eval gives it)
    rhos = (np.exp(eos.par[1 + 2 * nn:1 + 3 * nn]) + np.exp(eos.par[1 + nn:1 + 2 * nn])) * np.exp(-hs)
    if rho_km <= rhos[0]:
        return float(hs[0])
    j = np.searchsorted(rhos, rho_km)
    j = min(max(j, 1), len(hs) - 1)
    f = (np.log(rho_km) - np.log(rhos[j - 1])) / (np.log(rhos[j]) - np.log(rhos[j - 1]))
    return float(np.exp(np.log(hs[j - 1]) + f * (np.log(hs[j]) - np.log(hs[j - 1]))))


#: A table whose lowest energy density is above this (g/cm^3) has no crust.
CRUSTLESS_ABOVE_CGS = 1e13


def attach_sly_crust(p_km: np.ndarray, e_km: np.ndarray):
    """Prepend SLy's crust (LALSuite's SLY table) below a crust-less table's
    lowest pressure, the usual way of completing such tables."""
    pc, ec = load_lalsuite_table("SLY")
    low = pc < p_km.min() * (1 - 1e-9)
    return np.concatenate([pc[low], p_km]), np.concatenate([ec[low], e_km])


def make_lalsuite(name: str, label: str | None = None) -> EOS:
    p, e = load_lalsuite_table(name)
    crust = bool(e.min() / RHO_CGS_TO_KM > CRUSTLESS_ABOVE_CGS)
    if crust:
        p, e = attach_sly_crust(p, e)
    eos = make_table(p, e, name=label or name)
    eos.meta["sly_crust_attached"] = crust
    eos.meta["table_top_h"] = eos.h_max
    return eos


# --- spectral EOS (Lindblom 2010; LALSuite / LVK 2018 implementation) -------------------

#: SLy low-density points used by LALSuite's spectral EOS, geometric m^-2
#: (LALSimNeutronStarEOSSpectralDecomposition.c; "agree with ..._SLY.dat").
_SPEC_P_LOW = np.array([
    0.00000000e+00, 2.49730009e-31, 1.59235347e-30, 1.01533235e-29, 6.47406376e-29,
    4.12805731e-28, 2.63217321e-27, 1.67835262e-26, 1.07016799e-25, 6.82371225e-25,
    4.35100369e-24, 1.91523482e-23, 8.06001537e-23, 3.23144235e-22, 4.34521997e-22,
    1.18566090e-21, 3.16699528e-21, 8.31201995e-21, 2.15154075e-20, 5.51600847e-20,
    7.21972469e-20, 1.34595234e-19, 2.50269468e-19, 3.41156366e-19, 4.16096744e-19,
    5.66803746e-19, 1.05098304e-18, 1.94663211e-18, 3.60407863e-18, 4.67819652e-18,
    6.36373536e-18, 8.65904266e-18, 1.17739845e-17, 1.60126190e-17, 2.06809005e-17,
    2.81253637e-17, 3.82385968e-17, 4.91532870e-17, 6.68349199e-17, 9.08868981e-17,
    1.19805457e-16, 1.23523557e-16, 1.67975513e-16, 2.14575704e-16, 2.38949918e-16,
    2.71834450e-16, 3.69579177e-16, 4.80543818e-16, 6.22823125e-16, 6.44883854e-16,
    6.51906933e-16, 6.90079430e-16, 7.51717272e-16, 7.84188682e-16, 8.12280996e-16,
    8.94822824e-16, 1.78030908e-15, 2.83170525e-15, 4.35257355e-15, 6.44272433e-15,
    9.21014776e-15, 1.72635532e-14, 2.96134301e-14, 4.76007735e-14, 7.28061891e-14,
    1.06973879e-13, 1.78634067e-13, 3.17897582e-13, 4.16939514e-13])
_SPEC_E_LOW = np.array([
    0.00000000e+00, 9.76800363e-24, 3.08891410e-23, 9.76800489e-23, 3.08891490e-22,
    9.76801000e-22, 3.08891816e-21, 9.76803078e-21, 3.08893141e-20, 9.76811525e-20,
    3.08898527e-19, 7.75906672e-19, 1.94909879e-18, 4.89622085e-18, 6.16357861e-18,
    1.22969164e-17, 2.45420997e-17, 4.89823567e-17, 9.77310869e-17, 1.95024387e-16,
    2.45531498e-16, 3.89264229e-16, 6.16926264e-16, 7.76837038e-16, 9.00642353e-16,
    1.19237569e-15, 1.89037060e-15, 3.09452823e-15, 4.90635934e-15, 5.96458915e-15,
    7.51061114e-15, 9.79776989e-15, 1.23353809e-14, 1.55335650e-14, 1.88188196e-14,
    2.46271194e-14, 3.10096915e-14, 3.74392368e-14, 4.91814886e-14, 6.19454280e-14,
    7.62224545e-14, 8.11155415e-14, 1.05200677e-13, 1.26436151e-13, 1.37076948e-13,
    1.55799897e-13, 2.02900352e-13, 2.47139208e-13, 3.11281590e-13, 3.19529901e-13,
    3.22140999e-13, 3.36213572e-13, 3.58537297e-13, 3.70113877e-13, 3.80033593e-13,
    4.24821517e-13, 1.57119195e-12, 2.36083738e-12, 3.33152493e-12, 4.49715211e-12,
    5.87555551e-12, 9.35905600e-12, 1.39898961e-11, 2.00067862e-11, 2.76245081e-11,
    3.69196076e-11, 5.35224936e-11, 7.81020115e-11, 9.19476188e-11])
SPEC_E0 = 9.54629006e-11  # m^-2
SPEC_P0 = 4.43784199e-13  # m^-2
SPEC_XMAX = 12.3081


def spectral_gamma(gam, x):
    return np.exp(np.polyval(np.asarray(gam)[::-1], x))


def spectral_table(gam, n: int = 500) -> tuple[np.ndarray, np.ndarray]:
    """(p, epsilon) in km^-2 of Lindblom's spectral EOS, as LALSuite builds it.

    Gamma(x) = exp(sum_k gamma_k x^k), x = ln(p/p0); epsilon(x) from Lindblom
    (2010) eqs. 7-8, evaluated with the same nested 10-point Gauss-Legendre
    quadrature as LALSuite, stitched above 69 SLy points.
    """
    xg, wg = np.polynomial.legendre.leggauss(10)
    lp = np.log(SPEC_P0) + np.arange(n) * (SPEC_XMAX / n)
    x = lp - np.log(SPEC_P0)
    # all nodes at once: outer abscissae a on [0, x], inner b on [0, a]
    a = 0.5 * x[:, None] * (xg + 1.0)
    b = 0.5 * a[:, :, None] * (xg + 1.0)
    ga = spectral_gamma(gam, a)
    mu = np.exp(-0.5 * x * np.sum(wg / ga, axis=1))
    inner = np.exp(-0.5 * a * np.sum(wg / spectral_gamma(gam, b), axis=2))
    integral = 0.5 * x * np.sum(wg * np.exp(a) * inner / ga, axis=1)
    eps = SPEC_E0 / mu + SPEC_P0 / mu * integral
    p = np.concatenate([_SPEC_P_LOW[1:], np.exp(lp)]) * LAL_SI_TO_KM
    e = np.concatenate([_SPEC_E_LOW[1:], eps]) * LAL_SI_TO_KM
    return p, e


def make_spectral(gam, name="spectral") -> EOS:
    p, e = spectral_table(gam)
    return make_table(p, e, name=name)


# --- Oppenheimer & Volkoff's free neutron gas, and an incompressible fluid ------------------

def make_fermi_gas() -> EOS:
    """Ideal T = 0 neutron Fermi gas: the EOS of Oppenheimer & Volkoff (1939).

    epsilon = (m^4 c^5 / 8 pi^2 hbar^3) [x(2x^2+1)sqrt(1+x^2) - asinh x],
    p = (m^4 c^5 / 24 pi^2 hbar^3) [x(2x^2-3)sqrt(1+x^2) + 3 asinh x],
    with x = p_F/(m c) = sqrt(e^{2h} - 1) because the chemical potential is
    mu = m c^2 e^h.
    """
    hbar = 1.054571817e-27
    m = cfg.M_NEUTRON_G
    scale_cgs = m**4 * cfg.C_CGS**5 / (8 * np.pi**2 * hbar**3)  # erg/cm^3
    return EOS(name="Free neutron gas (OV 1939)", kind=KIND_FERMI,
               par=np.array([scale_cgs * P_CGS_TO_KM]), h_max=3.0)


def make_incompressible(e0_km: float) -> EOS:
    return EOS(name="incompressible", kind=KIND_INCOMPRESSIBLE, par=np.array([e0_km]),
               h_max=5.0)


# --- helpers for plots -----------------------------------------------------------------

def curve(eos: EOS, n: int = 400, h_lo: float = 1e-4, h_hi: float | None = None):
    """Arrays (rho [g/cm^3], p [dyn/cm^2], epsilon [erg/cm^3], c_s^2) along h."""
    h_hi = h_hi or eos.h_max
    hs = np.geomspace(h_lo, h_hi, n)
    out = np.array([eos_eval(h, eos.kind, eos.par) for h in hs])
    p, e, cs2, rho = out.T
    return dict(h=hs, rho=rho / RHO_CGS_TO_KM, p=p / P_CGS_TO_KM, e=e / P_CGS_TO_KM, cs2=cs2)


def read2009_table(path: Path | None = None) -> dict:
    """Parse Read et al. (2009) Table III from the arXiv TeX source."""
    import re
    import tarfile

    path = path or cfg.RAW_DIR / "eos" / "read2009" / "0812.2163.tar.gz"
    with tarfile.open(path) as tf:
        tex = tf.extractfile("pppaper.tex").read().decode("latin-1")
    start = tex.index(r"\label{tab:constraints}")
    body = tex[start: tex.index(r"\end{tabular}", start)]
    rows = {}
    cols = ("logp1", "g1", "g2", "g3", "residual", "vs", "vs_pct", "mmax", "mmax_pct",
            "zmax", "zmax_pct", "fmax", "fmax_pct", "i1338", "i1338_pct", "r14", "r14_pct")
    for line in body.splitlines():
        line = line.strip().rstrip("\\").strip()
        if "&" not in line or line.startswith(("EOS", r"\multicolumn", r"$\log")):
            continue
        cells = [c.strip() for c in line.split("&")]
        name = re.sub(r"\\footnotemark\[\d\]", "", cells[0]).strip()
        vals = []
        try:
            for c in cells[1:]:
                c = re.sub(r"\\footnotemark\[\d\]", "", c).strip()
                vals.append(float(c) if c else np.nan)
        except ValueError:  # a header row
            continue
        if len(vals) == len(cols):
            rows[name] = dict(zip(cols, vals))
    return rows
