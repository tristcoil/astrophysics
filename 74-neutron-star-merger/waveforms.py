"""TaylorF2: the post-Newtonian inspiral waveform, written out in full.

Two neutron stars spiralling together radiate gravitational waves at twice
their orbital frequency. Far from merger the orbit is slow (v/c ~ 0.1 at 30 Hz),
and general relativity's equations can be expanded in powers of v/c: the
"post-Newtonian" (PN) expansion. Each power of (v/c)^2 is one PN order.

TaylorF2 writes the waveform directly in the frequency domain using the
stationary-phase approximation: each frequency f is emitted at one moment t(f),
so the Fourier transform (convention h(f) = integral h(t) e^(-2 pi i f t) dt) is::

    h(f) = A f^(-7/6) exp(-i Psi(f))

with the phase::

    Psi(f) = 2 pi f t_c - 2 phi_ref - pi/4
             + 3 / (128 eta v^5) * sum_k (a_k + b_k ln v) v^k,     v = (pi M f)^(1/3)

M is the total mass (detector frame, in seconds: G M / c^3), eta = m1 m2 / M^2
the symmetric mass ratio, t_c the coalescence time and phi_ref the orbital
phase at coalescence.

- k = 0 is the Newtonian term. It depends on the masses only through the chirp
  mass, Mc = eta^(3/5) M -- which is why Mc is measured so precisely.
- k = 2, 3, ... add relativistic corrections: the mass ratio enters at 1PN,
  the "tail" of waves scattering off the curved spacetime at 1.5PN (the -16 pi),
  spin-orbit coupling from 1.5PN, spin-spin from 2PN, and so on up to 3.5PN
  (k = 7), the highest order known completely.
- k = 10 and 12 are the neutron stars' tidal deformation (Flanagan & Hinderer
  2008; Vines, Flanagan & Hinderer 2011): each star is stretched by the other's
  gravity, which drains orbital energy faster. Formally 5PN and 6PN, they are
  multiplied by the tidal deformability Lambda ~ 100-1000 for neutron stars.
  k = 13, 14, 15 are later, partly incomplete additions (Damour, Nagar &
  Villain 2012; Agathos et al. 2015; Narikawa et al. 2021), off by default.

The coefficients are LALSimulation's (XLALSimInspiralPNPhasing_F2, the reference
code the LIGO/Virgo analyses use) term by term; ``crosscheck_lal.py`` compares
them, and whole waveforms, with LALSuite.

Defaults reproduce the "TaylorF2" model of the GW170817 analyses (Abbott et al.
2019, PRX 9, 011001, Table I): 3.5PN point-particle and aligned-spin phase,
5PN + 6PN tides, black-hole-like spin-induced quadrupole (kappa = 1), the
leading-order ("restricted") amplitude, and an end at the innermost stable
circular orbit of a test mass, f_ISCO = 1 / (6^(3/2) pi M), ~1.6 kHz here.
Present-day LALSimulation instead sets kappa from Lambda through a universal
relation and stops at the stars' contact frequency when tides are on; both are
available here as options.

Units: masses in solar masses, frequencies in Hz, distance in Mpc, times in s.
"""

from __future__ import annotations

import numpy as np

# Constants exactly as LALSuite defines them (LALConstants.h), so that cross-checks
# against LALSimulation test our formulas and not a constant's last digit.
MTSUN_SI = 4.925490947641266978197229498498379006e-6   # G Msun / c^3 (s)
MRSUN_SI = 1.476625038050124729627979840144936351e3    # G Msun / c^2 (m)
MPC_SI = 3.085677581491367278913937957796471611e22     # m
C_SI = 299792458.0
GAMMA_E = 0.577215664901532860606512090082402431

#: Highest point-particle/spin PN order, as twice the PN order (power of v).
MAX_PN = 7
#: Length of the coefficient arrays: powers v^0 ... v^15.
N_COEFF = 16
#: Tidal orders (powers of v) understood by ``phasing_coefficients``.
TIDAL_ORDERS = (0, 10, 12, 13, 14, 15)


# --------------------------------------------------------------------------- masses

def masses_from_mchirp_eta(mc, eta):
    """Component masses (m1 >= m2) from chirp mass and symmetric mass ratio."""
    mc, eta = np.asarray(mc, float), np.asarray(eta, float)
    m = mc * eta ** -0.6
    root = np.sqrt(np.clip(1.0 - 4.0 * eta, 0.0, None))
    return 0.5 * m * (1.0 + root), 0.5 * m * (1.0 - root)


def masses_from_mchirp_q(mc, q):
    """Component masses from chirp mass and mass ratio q = m2/m1 <= 1."""
    mc, q = np.asarray(mc, float), np.asarray(q, float)
    m1 = mc * (1.0 + q) ** 0.2 / q ** 0.6
    return m1, q * m1


def mchirp_eta(m1, m2):
    m1, m2 = np.asarray(m1, float), np.asarray(m2, float)
    m = m1 + m2
    eta = m1 * m2 / m ** 2
    return eta ** 0.6 * m, eta


def lambda_tilde(m1, m2, lam1, lam2):
    """Effective tidal deformability Lambda-tilde (Favata 2014; Wade et al. 2014).

    The combination of the two stars' deformabilities that the leading (5PN)
    tidal phase depends on: 16/13 * sum_i (m_i + 12 m_j) m_i^4 Lambda_i / M^5.
    For equal masses it is just their common Lambda.
    """
    m1, m2 = np.asarray(m1, float), np.asarray(m2, float)
    m = m1 + m2
    return 16.0 / 13.0 * ((m1 + 12 * m2) * m1 ** 4 * lam1 + (m2 + 12 * m1) * m2 ** 4 * lam2) / m ** 5


def chi_eff(m1, m2, chi1, chi2):
    """Mass-weighted aligned spin (m1 chi1 + m2 chi2) / M."""
    return (m1 * chi1 + m2 * chi2) / (m1 + m2)


# ------------------------------------------------------- neutron-star universal relations

def quadmon_from_lambda(lam):
    """Spin-induced quadrupole parameter kappa(Lambda) of a neutron star.

    Yagi & Yunes (2013, PRD 88, 023009) "I-Love-Q" fit, as LALSimulation
    applies it (XLALSimInspiralEOSQfromLambda): ln kappa is a quartic in
    ln Lambda; below Lambda = 0.5 the black-hole value kappa = 1 is used.
    """
    lam = np.asarray(lam, float)
    x = np.log(np.where(lam < 0.5, 1.0, lam))
    q = np.exp(0.194 + 0.0936 * x + 0.0474 * x ** 2 - 0.00421 * x ** 3 + 0.000123 * x ** 4)
    return np.where(lam < 0.5, 1.0, q)


def ns_compactness(lam):
    """Compactness G m / (R c^2) from Lambda (Maselli et al. 2013, PRD 88, 023007).

    C = 0.371 - 0.0391 ln Lambda + 0.001056 (ln Lambda)^2, capped at 0.5 (a black
    hole), as in LALSimulation's XLALSimInspiralNSRadiusOfLambdaM.
    """
    lam = np.asarray(lam, float)
    x = np.log(np.where(lam > 1e-15, lam, 1.0))
    c = 0.371 - 0.0391 * x + 0.001056 * x ** 2
    return np.where(lam > 1e-15, np.minimum(c, 0.5), 0.5)


def contact_frequency(m1, m2, lam1, lam2):
    """GW frequency (Hz) of a Keplerian orbit with separation R1 + R2: the stars touch."""
    r_tot = (m1 / ns_compactness(lam1) + m2 / ns_compactness(lam2)) * MTSUN_SI   # in seconds
    return np.sqrt((m1 + m2) * MTSUN_SI / r_tot ** 3) / np.pi


def f_isco(m_total):
    """GW frequency at the test-mass innermost stable circular orbit (Hz)."""
    return 1.0 / (6.0 ** 1.5 * np.pi * np.asarray(m_total, float) * MTSUN_SI)


# --------------------------------------------------------------------------- phase

def phasing_coefficients(m1, m2, chi1=0.0, chi2=0.0, lam1=0.0, lam2=0.0, *, pn_order=MAX_PN,
                         spin_order=MAX_PN, tidal_order=12, kappa1=1.0, kappa2=1.0):
    """TaylorF2 phase coefficients ``(a, b)`` with Psi = sum_k (a_k + b_k ln v) v^(k-5).

    Arrays have length ``N_COEFF`` (powers v^0 ... v^15) and include the
    3/(128 eta) prefactor, the convention of LALSimulation's ``PNPhasingSeries``.

    pn_order    twice the PN order kept for the point-particle *and* spin terms
                together (0 = Newtonian ... 7 = 3.5PN), truncated as LAL does.
    spin_order  twice the PN order of spin terms (0 = none, 3 = spin-orbit only,
                4 = adds 2PN spin-spin, ... 7 = all; LAL's default is all).
    tidal_order 0 (no tides), 10 (5PN), 12 (5PN + 6PN, the GW170817 TaylorF2),
                13, 14, 15 (adding the 6.5PN, 7PN, 7.5PN tidal terms).
    kappa1/2    spin-induced quadrupole parameters: 1 for black holes,
                ~5-10 for neutron stars, or "universal" for quadmon_from_lambda.
    Spins chi1, chi2 are dimensionless components along the orbital angular
    momentum; Lambda1, Lambda2 the dimensionless tidal deformabilities.
    """
    if tidal_order not in TIDAL_ORDERS:
        raise ValueError(f"tidal_order must be one of {TIDAL_ORDERS}")
    if kappa1 == "universal":
        kappa1 = float(quadmon_from_lambda(lam1))
    if kappa2 == "universal":
        kappa2 = float(quadmon_from_lambda(lam2))
    m = m1 + m2
    x1, x2 = m1 / m, m2 / m
    eta = x1 * x2
    pi = np.pi
    a = np.zeros(N_COEFF)
    b = np.zeros(N_COEFF)

    # Expressions are written exactly as LALSimInspiralPNCoefficients.c writes them
    # (e.g. 74.3/8.4 for 743/84), so that the comparison with LAL is bit-for-bit.

    # --- point particles (Buonanno, Iyer, Ochsner, Pan & Sathyaprakash 2009, eq. 3.18)
    a[0] = 1.0
    a[2] = 5.0 * (74.3 / 8.4 + 11.0 * eta) / 9.0
    a[3] = -16.0 * pi
    a[4] = 5.0 * (3058.673 / 7.056 + 5429.0 / 7.0 * eta + 617.0 * eta * eta) / 72.0
    a[5] = 5.0 / 9.0 * (772.9 / 8.4 - 13.0 * eta) * pi
    b[5] = 5.0 / 3.0 * (772.9 / 8.4 - 13.0 * eta) * pi
    b[6] = -684.8 / 2.1
    a[6] = (11583.231236531 / 4.694215680 - 640.0 / 3.0 * pi * pi - 684.8 / 2.1 * GAMMA_E
            + eta * (-15737.765635 / 3.048192 + 225.5 / 1.2 * pi * pi)
            + eta * eta * 76.055 / 1.728 - eta * eta * eta * 127.825 / 1.296
            + b[6] * np.log(4.0))
    a[7] = pi * (770.96675 / 2.54016 + 378.515 / 1.512 * eta - 740.45 / 7.56 * eta * eta)

    # --- aligned spins: spin-orbit per body (Bohe, Marsat, Faye & Blanchet 2013),
    #     spin-spin, self-spin and spin-induced quadrupole (Mikoczi, Vasuth & Gergely
    #     2005; Arun et al. 2009; Bohe, Faye, Marsat & Porter 2015). LAL's 2PN
    #     numbers carry a factor 10 (247/4.8 = 10 * 247/48).
    s1s2 = chi1 * chi2
    bodies = ((x1, chi1, kappa1), (x2, chi2, kappa2))
    if spin_order >= 7:
        for xi, chi, _ in bodies:
            e = xi * (1.0 - xi)
            a[7] += xi * (-17097.8035 / 4.8384 + e * 28764.25 / 6.72 + e * e * 47.35 / 1.44
                          + xi * (-7189.233785 / 1.524096 + e * 458.555 / 3.024
                                  - e * e * 534.5 / 7.2)) * chi
    if spin_order >= 6:
        a[6] += (326.75 / 1.12 + 557.5 / 1.8 * eta) * eta * s1s2
        for xi, chi, kappa in bodies:
            a[6] += pi * xi * (1490.0 / 3.0 + xi * 260.0) * chi
            a[6] += ((4703.5 / 8.4 + 2935.0 / 6.0 * xi - 120.0 * xi * xi) * xi * xi * kappa
                     + (-4108.25 / 6.72 - 108.5 / 1.2 * xi + 125.5 / 3.6 * xi * xi) * xi * xi) * chi * chi
    if spin_order >= 5:
        for xi, chi, _ in bodies:
            so = -xi * (1391.5 / 8.4 - xi * (1.0 - xi) * 10.0 / 3.0
                        + xi * (1276.0 / 8.1 + xi * (1.0 - xi) * 170.0 / 9.0)) * chi
            a[5] += so
            b[5] += 3.0 * so
    if spin_order >= 4:
        # for aligned spins chi1.chi2 = (chi1.L)(chi2.L) and |chi_i|^2 = (chi_i.L)^2
        a[4] += 247.0 / 4.8 * eta * s1s2 + -721.0 / 4.8 * eta * s1s2
        for xi, chi, kappa in bodies:
            a[4] += ((-720.0 / 9.6 * xi * xi * kappa + 1.0 / 9.6 * xi * xi)
                     + (240.0 / 9.6 * xi * xi * kappa + -7.0 / 9.6 * xi * xi)) * chi * chi
    if spin_order >= 3:
        for xi, chi, _ in bodies:
            a[3] += xi * (25.0 + 38.0 / 3.0 * xi) * chi

    # keep PN orders up to pn_order (LAL truncates point-particle + spin together)
    a[pn_order + 1:MAX_PN + 1] = 0.0
    b[pn_order + 1:MAX_PN + 1] = 0.0

    # --- tides, per body (Vines, Flanagan & Hinderer 2011 and later work), as in LAL
    for xi, lam in ((x1, lam1), (x2, lam2)):
        x4 = xi ** 4
        if tidal_order >= 10:
            a[10] += (-288.0 + 264.0 * xi) * x4 * lam
        if tidal_order >= 12:
            a[12] += (-15895.0 / 28.0 + 4595.0 / 28.0 * xi + 5715.0 / 14.0 * xi ** 2
                      - 325.0 / 7.0 * xi ** 3) * x4 * lam
        if tidal_order >= 13:
            a[13] += 24.0 * (12.0 - 11.0 * xi) * pi * x4 * lam
        if tidal_order >= 14:
            a[14] += -5.0 * (193986935.0 / 571536.0 - 14415613.0 / 381024.0 * xi
                             - 57859.0 / 378.0 * xi ** 2 - 209495.0 / 1512.0 * xi ** 3
                             + 965.0 / 54.0 * xi ** 4 - 4.0 * xi ** 5) * x4 * lam
        if tidal_order >= 15:
            a[15] += pi / 28.0 * (27719.0 - 22415.0 * xi + 7598.0 * xi ** 2
                                  - 10520.0 * xi ** 3) * x4 * lam

    pfa_n = 3.0 / (128.0 * eta)
    return a * pfa_n, b * pfa_n


def phase_from_coefficients(v, a, b, logv=None):
    """Psi_PN(v) = sum_k (a_k + b_k ln v) v^(k-5) for coefficient arrays (a, b)."""
    if logv is None:
        logv = np.log(v)
    psi = np.zeros_like(v)
    vk = v ** -5
    for k in range(len(a)):
        if a[k] or b[k]:
            psi += (a[k] + b[k] * logv) * vk if b[k] else a[k] * vk
        vk = vk * v
    return psi


def phase(f, m1, m2, chi1=0.0, chi2=0.0, lam1=0.0, lam2=0.0, *, coeffs=None, **orders):
    """TaylorF2 phase Psi_PN(f) without the 2 pi f t_c - 2 phi_ref - pi/4 part (radians)."""
    f = np.asarray(f, float)
    v = np.cbrt(np.pi * (m1 + m2) * MTSUN_SI * f)
    a, b = coeffs if coeffs is not None else phasing_coefficients(
        m1, m2, chi1, chi2, lam1, lam2, **orders)
    return phase_from_coefficients(v, a, b)


# --------------------------------------------------------------------------- amplitude

def amplitude(f, m1, m2, distance_mpc=1.0):
    """Restricted (leading-order) Fourier amplitude |h(f)| of a face-on binary (1/Hz).

    LALSimulation writes it as |amp0| sqrt(-dE/dv / F) v with the Newtonian
    energy E = -eta v^2 / 2 and flux F = 32/5 eta^2 v^10, i.e.
    |amp0| sqrt(5 / (32 eta)) v^(-7/2), amp0 = 4 m1 m2 / r sqrt(pi/12) G^2/c^5.
    That equals the familiar sqrt(5/24) pi^(-2/3) Mc^(5/6) f^(-7/6) c / D.
    """
    f = np.asarray(f, float)
    m = m1 + m2
    eta = m1 * m2 / m ** 2
    v = np.cbrt(np.pi * m * MTSUN_SI * f)
    amp0 = 4.0 * m1 * m2 / (distance_mpc * MPC_SI) * MRSUN_SI * MTSUN_SI * np.sqrt(np.pi / 12.0)
    return amp0 * np.sqrt(5.0 / (32.0 * eta)) * v ** -3.5


# --------------------------------------------------------------------------- polarizations

def frequency_cutoff(m1, m2, lam1=0.0, lam2=0.0, *, rule="isco", tidal_order=12):
    """Where the inspiral waveform stops: "isco" (GW170817-era TaylorF2) or "lal"
    (present-day LALSimulation: min(ISCO, contact frequency) when tides are on)."""
    fi = float(f_isco(m1 + m2))
    if rule == "isco" or tidal_order == 0:
        return fi
    if rule == "lal":
        return min(fi, float(contact_frequency(m1, m2, lam1, lam2)))
    raise ValueError(rule)


def polarizations(f, m1, m2, chi1=0.0, chi2=0.0, lam1=0.0, lam2=0.0, *, distance_mpc=1.0,
                  cos_iota=1.0, phi_ref=0.0, tc=0.0, f_ref=0.0, f_min=0.0, f_max=None,
                  lal_sign=True, **orders):
    """Frequency-domain plus and cross polarizations ``(hp, hc)``.

    Conventions follow LALSimulation's TaylorF2 and ChooseFDWaveform exactly::

        h(f) = -A(f) exp(-i [Psi_PN(f) + 2 pi f t_c - 2 phi_ref - Psi_PN(f_ref) - pi/4])
        hp = (1 + cos^2 i) / 2 * h,      hc = -i cos(i) * h

    The leading minus sign is LAL's (its amplitude prefactor is negative); it
    is the same as shifting phi_ref by pi/2 and is kept so that waveforms
    agree with LAL sample for sample (set ``lal_sign=False`` to drop it).
    In the time domain this means h_+ ~ (1 + cos^2 i)/2 cos(phi) and
    h_x ~ cos(i) sin(phi). ``f_ref = 0`` puts the reference phase at
    coalescence; ``tc`` is the coalescence time relative to the segment start.
    The waveform is zero below f_min, above f_max (default f_ISCO) and at f <= 0.
    """
    f = np.asarray(f, float)
    if f_max is None:
        f_max = float(f_isco(m1 + m2))
    keep = (f > 0) & (f >= f_min) & (f <= f_max)
    fk = f[keep]
    coeffs = phasing_coefficients(m1, m2, chi1, chi2, lam1, lam2, **orders)
    psi = phase(fk, m1, m2, coeffs=coeffs)
    if f_ref:
        psi = psi - phase(np.array([f_ref]), m1, m2, coeffs=coeffs)[0]
    amp = amplitude(fk, m1, m2, distance_mpc)
    h = amp * np.exp(-1j * (psi + 2.0 * np.pi * fk * tc - 2.0 * phi_ref - np.pi / 4.0))
    if lal_sign:
        h = -h
    hp = np.zeros(f.shape, complex)
    hc = np.zeros(f.shape, complex)
    hp[keep] = 0.5 * (1.0 + cos_iota ** 2) * h
    hc[keep] = -1j * cos_iota * h
    return hp, hc


# ---------------------------------------------------------------- time-frequency track

def time_to_merger(f, m1, m2, chi1=0.0, chi2=0.0, lam1=0.0, lam2=0.0, **orders):
    """Seconds before coalescence at which frequency f is emitted: -(1/2pi) dPsi_PN/df.

    In the stationary-phase approximation each frequency belongs to one time,
    t(f) = t_c + (1/2 pi) dPsi_PN/df, so this is how long before merger the
    signal sweeps through f.
    """
    f = np.asarray(f, float)
    a, b = phasing_coefficients(m1, m2, chi1, chi2, lam1, lam2, **orders)
    v = np.cbrt(np.pi * (m1 + m2) * MTSUN_SI * f)
    logv = np.log(v)
    # dPsi/dv = sum_k [ (k-5) (a_k + b_k ln v) + b_k ] v^(k-6);  dv/df = v / (3 f)
    dpsi_dv = np.zeros_like(v)
    for k in range(N_COEFF):
        if a[k] or b[k]:
            dpsi_dv += ((k - 5) * (a[k] + b[k] * logv) + b[k]) * v ** (k - 6)
    return -(dpsi_dv * v / (3.0 * f)) / (2.0 * np.pi)


def frequency_at_time(t_before, m1, m2, chi1=0.0, chi2=0.0, lam1=0.0, lam2=0.0,
                      f_lo=5.0, f_hi=None, **orders):
    """Inverse of ``time_to_merger``: GW frequency (Hz) emitted t_before seconds
    before coalescence (bisection on a log grid; valid below f_ISCO)."""
    t_before = np.atleast_1d(np.asarray(t_before, float))
    f_hi = f_hi or float(f_isco(m1 + m2))
    grid = np.geomspace(f_lo, f_hi, 4000)
    tt = time_to_merger(grid, m1, m2, chi1, chi2, lam1, lam2, **orders)
    # tt decreases monotonically with f in the inspiral regime
    out = np.interp(-t_before, -tt, grid, left=np.nan, right=np.nan)
    return out if out.size > 1 else float(out[0])


def gw_cycles(f_lo, f_hi, m1, m2, chi1=0.0, chi2=0.0, lam1=0.0, lam2=0.0, **orders):
    """Number of GW cycles between two frequencies.

    The time-domain GW phase when f is emitted is phi(t(f)) = 2 pi f t(f) - Psi_PN(f)
    (up to a constant), so the cycles between f_lo and f_hi are the change of
    that quantity over 2 pi.
    """
    def phi(f):
        t = -time_to_merger(f, m1, m2, chi1, chi2, lam1, lam2, **orders)
        return 2 * np.pi * f * t - phase(f, m1, m2, chi1, chi2, lam1, lam2, **orders)
    return float((phi(f_hi) - phi(f_lo)) / (2 * np.pi))
