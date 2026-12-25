"""The physics: two limb-darkened spheres on a Kepler orbit.

Conventions (the usual ones for eclipsing binaries)
---------------------------------------------------
* Star 1 is the star hidden at *primary* eclipse (phase 0). For AI Phoenicis
  that is the hotter, smaller F7 dwarf; star 2 is the K0 subgiant.
* ``omega`` is the argument of periastron of star 1's orbit, ``nu`` the true
  anomaly, ``i`` the inclination (90 deg = edge-on).
* Lengths inside the light-curve model are in units of the semi-major axis a:
  ``r1 = R1/a``, ``r2 = R2/a``.
* Radial velocities: ``V1 = gamma + K1 [cos(nu + omega) + e cos omega]`` and
  ``V2 = gamma - K2 [...]``; positive means receding.

Geometry. The separation of the two centres on the sky is

    delta = d sqrt(1 - sin^2 i sin^2(nu + omega)),   d = (1 - e^2) / (1 + e cos nu).

Star 1 is behind when sin(nu + omega) > 0. We define "mid-eclipse" as the moment
of smallest delta (Lacy 1992). For an inclined eccentric orbit this is not
exactly nu + omega = 90 deg; for AI Phe the two differ by 11 s.

Light travel time. We see each star where it was when its light left it. To
first order in v/c the relative orbit is seen at the time
``t + (f2 - f1) zeta / c``, where zeta is the distance of star 1 behind star 2
and f1, f2 are the stars' distances from the centre of mass in units of their
separation. The effect on the interval between the eclipses is
``P (K2 - K1) / (pi c)`` for a circular orbit: 4.6 s for AI Phe.

Photometry. A star of radius 1 with surface brightness I(mu), mu = sqrt(1 - r^2),
loses the light of every ring r that the other star's disc (radius p, centre at
z) covers:

    lost = int I(mu(r)) 2 kappa(r) r dr,   kappa = arccos[(r^2 + z^2 - p^2) / (2 r z)].

Rings that are fully covered have a closed form. For the others the substitution
r = m - h cos(theta) turns the square-root ends (at the limb and at the
occulter's edge) into smooth functions, and Gauss-Legendre in theta converges
exponentially. Not modelled: tidal distortion and mutual heating (both change
smoothly through an eclipse; the baseline polynomials absorb them, see README).
"""

from __future__ import annotations

import config as cfg  # before numpy: it sets one BLAS thread per process
import numba as nb
import numpy as np


#: limb-darkening laws
QUADRATIC, POWER2 = 0, 1

_N_GL = 48
_X, _W = np.polynomial.legendre.leggauss(_N_GL)
_TH = 0.5 * np.pi * (_X + 1.0)            # nodes on [0, pi]
_CT, _ST = np.cos(_TH), np.sin(_TH)
_WT = 0.5 * np.pi * _W


# --- Limb darkening ---------------------------------------------------------------------

@nb.njit(cache=True)
def intensity(mu, law, a, b):
    """I(mu)/I(1). Quadratic: 1 - a(1-mu) - b(1-mu)^2. Power-2: 1 - a(1 - mu^b)."""
    if law == QUADRATIC:
        s = 1.0 - mu
        return 1.0 - a * s - b * s * s
    return 1.0 - a * (1.0 - mu ** b)


@nb.njit(cache=True)
def flux_within(r, law, a, b):
    """int_0^r I(mu) 2 pi r' dr' for r <= 1 (closed form)."""
    m2 = max(0.0, 1.0 - r * r)
    m = np.sqrt(m2)
    if law == QUADRATIC:
        # in mu: int_m^1 I mu dmu with I = c0 + c1 mu + c2 mu^2
        c0, c1, c2 = 1.0 - a - b, a + 2.0 * b, -b
        return 2.0 * np.pi * (c0 * (1.0 - m2) / 2.0 + c1 * (1.0 - m2 * m) / 3.0
                              + c2 * (1.0 - m2 * m2) / 4.0)
    return 2.0 * np.pi * ((1.0 - a) * (1.0 - m2) / 2.0
                          + a * (1.0 - m2 * m ** b) / (b + 2.0))


def h1h2_to_power2(h1, h2):
    """Maxted (2018): h1 = I(mu=1/2), h2 = h1 - I(mu=0); less correlated than (c, alpha)."""
    c = 1.0 - h1 + h2
    alpha = np.log2(c / h2)
    return c, alpha


def power2_to_h1h2(c, alpha):
    return 1.0 - c * (1.0 - 2.0 ** (-alpha)), c * 2.0 ** (-alpha)


def q_to_u(q1, q2):
    """Kipping (2013): any (q1, q2) in the unit square is a physical quadratic law."""
    s = np.sqrt(q1)
    return 2.0 * s * q2, s * (1.0 - 2.0 * q2)


# --- One star behind another ----------------------------------------------------------------

@nb.njit(cache=True)
def lost_fraction(z, p, law, a, b):
    """Fraction of the light of a star (radius 1) hidden by a dark disc of radius p
    whose centre is at projected distance z."""
    if z >= 1.0 + p:
        return 0.0
    total = flux_within(1.0, law, a, b)
    full = 0.0
    if z < p:                                   # rings r < p - z are covered completely
        r_in = p - z
        if r_in >= 1.0:
            return 1.0
        full = flux_within(r_in, law, a, b)
    lo, hi = abs(z - p), min(1.0, z + p)
    if hi <= lo:
        return full / total
    m, h = 0.5 * (hi + lo), 0.5 * (hi - lo)
    part = 0.0
    zz = z * z - p * p
    for k in range(_N_GL):
        r = m - h * _CT[k]
        c = (r * r + zz) / (2.0 * r * z)
        if c >= 1.0:
            kap = 0.0
        elif c <= -1.0:
            kap = np.pi
        else:
            kap = np.arccos(c)
        mu = np.sqrt(max(0.0, 1.0 - r * r))
        part += _WT[k] * h * _ST[k] * 2.0 * kap * r * intensity(mu, law, a, b)
    return (full + part) / total


# --- Orbit --------------------------------------------------------------------------------------

@nb.njit(cache=True)
def kepler(M, e):
    """Eccentric anomaly for mean anomaly M (radians)."""
    M = np.mod(M + np.pi, 2.0 * np.pi) - np.pi
    E = M + e * np.sin(M) if e < 0.8 else (np.pi if M > 0 else -np.pi)
    for _ in range(60):
        d = (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
        E -= d
        if abs(d) < 1e-14:
            break
    return E


@nb.njit(cache=True)
def _mean_anomaly_of_nu(nu, e):
    E = 2.0 * np.arctan2(np.sqrt(1.0 - e) * np.sin(nu / 2.0), np.sqrt(1.0 + e) * np.cos(nu / 2.0))
    return E - e * np.sin(E)


@nb.njit(cache=True)
def _sep2_and_sin(M, e, omega, sini2):
    """Squared projected separation, sin(nu + omega) and d, in units of a."""
    E = kepler(M, e)
    cE, sE = np.cos(E), np.sin(E)
    d = 1.0 - e * cE
    cnu = (cE - e) / d
    snu = np.sqrt(1.0 - e * e) * sE / d
    s = snu * np.cos(omega) + cnu * np.sin(omega)
    return d * d * (1.0 - sini2 * s * s), s, d


@nb.njit(cache=True)
def mid_eclipse_mean_anomaly(e, omega, inc, which):
    """Mean anomaly of the smallest projected separation; which = 1 primary, 2 secondary."""
    target = 0.5 * np.pi if which == 1 else 1.5 * np.pi
    M = _mean_anomaly_of_nu(target - omega, e)
    s2 = np.sin(inc) ** 2
    h = 1e-4
    for _ in range(12):                         # Newton steps on d(delta^2)/dM = 0
        f0 = _sep2_and_sin(M - h, e, omega, s2)[0]
        f1 = _sep2_and_sin(M, e, omega, s2)[0]
        f2 = _sep2_and_sin(M + h, e, omega, s2)[0]
        curv = (f0 - 2.0 * f1 + f2) / (h * h)
        if curv <= 0.0:
            break
        step = (f2 - f0) / (2.0 * h) / curv
        M -= step
        if abs(step) < 1e-12:
            break
    return M


@nb.njit(cache=True)
def _seen_mean_anomaly(M, e, omega, sini, ltt):
    """Correct the mean anomaly for light travel time.
    ltt = (f2 - f1) a n / c: phase angle of light crossing (radians)."""
    if ltt == 0.0:
        return M
    _, s, d = _sep2_and_sin(M, e, omega, sini * sini)
    return M + ltt * d * s * sini


@nb.njit(cache=True)
def separation(dt, period, e, omega, inc, which, ltt):
    """Projected separation (units of a) at times dt (days) from mid-eclipse ``which``,
    and whether star 1 is behind."""
    n = 2.0 * np.pi / period
    si = np.sin(inc)
    M0 = mid_eclipse_mean_anomaly(e, omega, inc, which)
    # the observed mid-eclipse is where the *seen* mean anomaly equals M0
    _, s0, d0 = _sep2_and_sin(M0, e, omega, si * si)
    Mt = M0 - ltt * d0 * s0 * si
    out = np.empty(dt.size)
    behind = np.empty(dt.size, dtype=np.bool_)
    for j in range(dt.size):
        M = _seen_mean_anomaly(Mt + n * dt[j], e, omega, si, ltt)
        q, s, _ = _sep2_and_sin(M, e, omega, si * si)
        out[j] = np.sqrt(max(q, 0.0))
        behind[j] = s > 0.0
    return out, behind


@nb.njit(cache=True)
def eclipse_flux(dt, period, r1, r2, inc, e, omega, light2, law, a1, b1, a2, b2, which, ltt):
    """Relative flux at times dt (days) from mid-eclipse. ``light2`` is star 2's share of
    the two stars' light; the flux out of eclipse is 1."""
    z, behind = separation(dt, period, e, omega, inc, which, ltt)
    out = np.empty(dt.size)
    for j in range(dt.size):
        if behind[j]:
            out[j] = 1.0 - (1.0 - light2) * lost_fraction(z[j] / r1, r2 / r1, law, a1, b1)
        else:
            out[j] = 1.0 - light2 * lost_fraction(z[j] / r2, r1 / r2, law, a2, b2)
    return out


def eclipse_interval(period, e, omega, inc, ltt=0.0):
    """Time from a primary to the next secondary mid-eclipse (days)."""
    s2 = np.sin(inc) ** 2
    m = []
    for which in (1, 2):
        M = mid_eclipse_mean_anomaly(e, omega, inc, which)
        _, s, d = _sep2_and_sin(M, e, omega, s2)
        m.append(M - ltt * d * s * np.sin(inc))
    return ((m[1] - m[0]) % (2 * np.pi)) / (2 * np.pi) * period


def sterne_interval(period, e, omega):
    """The same interval from the textbook formula for i = 90 deg (Sterne 1940)."""
    x, y = e * np.cos(omega), e * np.sin(omega)
    q = np.sqrt(1 - e * e)
    return period / np.pi * (np.pi / 2 + np.arctan(x / q) + x * q / (1 - y * y))


@nb.njit(cache=True)
def radial_velocity(t, t_peri, period, e, omega, K1, K2, g1, g2):
    """Velocities of both stars (same unit as K)."""
    n = 2.0 * np.pi / period
    v1, v2 = np.empty(t.size), np.empty(t.size)
    for j in range(t.size):
        E = kepler(n * (t[j] - t_peri), e)
        cE, sE = np.cos(E), np.sin(E)
        d = 1.0 - e * cE
        cnu, snu = (cE - e) / d, np.sqrt(1.0 - e * e) * sE / d
        f = cnu * np.cos(omega) - snu * np.sin(omega) + e * np.cos(omega)
        v1[j] = g1 + K1 * f
        v2[j] = g2 - K2 * f
    return v1, v2


def time_of_periastron(t0, period, e, omega, inc):
    """Periastron passage nearest the primary mid-eclipse t0."""
    return t0 - mid_eclipse_mean_anomaly(e, omega, inc, 1) / (2 * np.pi) * period


# --- From measured quantities to solar units ---------------------------------------------------

def masses_radii(period_d, K1, K2, e, inc, r1=None, r2=None):
    """Masses and radii in nominal solar units from the orbit alone.

    a sin i = P (K1 + K2) sqrt(1 - e^2) / 2 pi        (circumference / time)
    M1 sin^3 i = P K2 (K1 + K2)^2 (1 - e^2)^1.5 / (2 pi G)

    K in km/s, period in days, angles in radians. Works on arrays."""
    P = np.asarray(period_d) * cfg.DAY
    k1, k2 = np.asarray(K1) * 1e3, np.asarray(K2) * 1e3
    q = 1.0 - np.asarray(e) ** 2
    si = np.sin(inc)
    a = P * (k1 + k2) * np.sqrt(q) / (2 * np.pi * si)                    # m
    f = P * (k1 + k2) ** 2 * q ** 1.5 / (2 * np.pi * si ** 3) / cfg.GM_SUN
    out = dict(M1=f * k2, M2=f * k1, a_rsun=a / cfg.R_SUN, a_au=a / cfg.AU, q=k1 / k2)
    if r1 is not None:
        out["R1"] = np.asarray(r1) * a / cfg.R_SUN
        out["R2"] = np.asarray(r2) * a / cfg.R_SUN
        out["logg1"] = cfg.LOGG_SUN + np.log10(out["M1"] / out["R1"] ** 2)
        out["logg2"] = cfg.LOGG_SUN + np.log10(out["M2"] / out["R2"] ** 2)
    return out


def light_time_angle(K1, K2, e, inc, period=None):
    """The ``ltt`` parameter: (f2 - f1) a n / c, with f1 = M2/M = K1/(K1+K2)."""
    # a n = (K1 + K2) sqrt(1 - e^2) / sin i; (f2 - f1)(K1 + K2) = K2 - K1
    return (K2 - K1) * 1e3 * np.sqrt(1 - e * e) / np.sin(inc) / cfg.C_LIGHT


def relativistic_precession(period_d, K1, K2, e, inc):
    """General relativity's advance of periastron, radians per orbit: 6 pi G M / [a c^2 (1-e^2)]."""
    m = masses_radii(period_d, K1, K2, e, inc)
    GM = (m["M1"] + m["M2"]) * cfg.GM_SUN
    return 6 * np.pi * GM / (m["a_rsun"] * cfg.R_SUN * cfg.C_LIGHT ** 2 * (1 - e * e))
