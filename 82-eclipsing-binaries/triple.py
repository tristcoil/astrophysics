"""AI Phoenicis, step 2: three stars under gravity.

The eclipsing pair is not alone. As a whole it moves toward and away from us, its eclipses run
minutes early or late over the decades, and the spacing between its two eclipses is slowly
changing. This module integrates the motion of the pair and a third star from 1977 to
2026 and predicts everything that has been observed:

* the middle of every primary and secondary eclipse (ground-based since 1977, TESS since 2018);
* the velocities of both stars from HARPS (our own, ``spectra.py``), UCLES and CHIRON;
* the tilt of the pair's orbit in each TESS sector.

The masses of all three stars come out together.

Forces. Newton's gravity between three points, in Jacobi coordinates (d: star 1 seen from
star 2; D: the pair's centre of mass seen from star 3). The third star's tide is a disturbance
of one part in 10^5 at most, so the motion splits into two exact Kepler orbits plus small
kicks (Wisdom & Holman 1991), applied at the Gauss-Legendre points of each half orbit
(Laskar & Robutel 2001). ``simulate_dop`` integrates the same equations with a general
8th-order Dormand-Prince method, as a check.

One extra term acts inside the pair: general relativity and the stars' tidal and rotational
bulges all turn an eccentric orbit slowly in its own plane. A small extra pull -beta/d^3 does
the same, and

    precession per orbit = pi beta / [G (M1 + M2) a (1 - e^2)],

so one number, the extra precession per orbit, stands for all of them.

Light travel time. We see the pair late by z/c, where z is the distance of its centre of mass
behind that of the whole system, and each star late or early by its own offset. Velocities also
contain the second-order Doppler and gravitational shifts (a few m/s).

Directions: z points away from us; angles as in ``eclipse.py``. The pair's node defines the
zero of position angle, so only the difference of the two nodes enters.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # before numpy: it sets one BLAS thread per process
import numba as nb
import numpy as np
from scipy.integrate._ivp import dop853_coefficients as _dop


GM = cfg.GM_SUN * cfg.DAY ** 2 / cfg.AU ** 3            # AU^3 / day^2 per solar mass
C_AUD = cfg.C_LIGHT * cfg.DAY / cfg.AU                  # AU / day
KMS = cfg.AU / cfg.DAY / 1e3                            # km/s per AU/day
R_SUN_AU = cfg.R_SUN / cfg.AU

_NS = 12
_A = np.ascontiguousarray(_dop.A[:_NS, :_NS])
_B = np.ascontiguousarray(_dop.B[:_NS])


@nb.njit(cache=True, fastmath=False)
def _deriv(s, g1, g2, g3, beta, out):
    """Time derivative of the state (d, D, d', D'); g = G m."""
    M = g1 + g2
    f1, f2 = g2 / M, g1 / M                     # distances from the pair's centre of mass / d
    dx, dy, dz, Dx, Dy, Dz = s[0], s[1], s[2], s[3], s[4], s[5]
    r2 = dx * dx + dy * dy + dz * dz
    r = np.sqrt(r2)
    ax, ay, az = -Dx - f1 * dx, -Dy - f1 * dy, -Dz - f1 * dz           # star 3 seen from star 1
    bx, by, bz = -Dx + f2 * dx, -Dy + f2 * dy, -Dz + f2 * dz           # star 3 seen from star 2
    a2 = ax * ax + ay * ay + az * az
    b2 = bx * bx + by * by + bz * bz
    ia3 = 1.0 / (a2 * np.sqrt(a2))
    ib3 = 1.0 / (b2 * np.sqrt(b2))
    c = -(M / (r2 * r) + beta / (r2 * r2))
    q = 1.0 + g3 / M
    out[0], out[1], out[2], out[3], out[4], out[5] = s[6], s[7], s[8], s[9], s[10], s[11]
    out[6] = c * dx + g3 * (ax * ia3 - bx * ib3)
    out[7] = c * dy + g3 * (ay * ia3 - by * ib3)
    out[8] = c * dz + g3 * (az * ia3 - bz * ib3)
    out[9] = q * (g1 * ax * ia3 + g2 * bx * ib3)
    out[10] = q * (g1 * ay * ia3 + g2 * by * ib3)
    out[11] = q * (g1 * az * ia3 + g2 * bz * ib3)


@nb.njit(cache=True)
def _step(s, h, g1, g2, g3, beta, A, B, K, y, out):
    """One Dormand-Prince 8 step of length h."""
    for i in range(_NS):
        for q in range(12):
            acc = 0.0
            for j in range(i):
                acc += A[i, j] * K[j, q]
            y[q] = s[q] + h * acc
        _deriv(y, g1, g2, g3, beta, K[i])
    for q in range(12):
        acc = 0.0
        for j in range(_NS):
            acc += B[j] * K[j, q]
        out[q] = s[q] + h * acc

@nb.njit(cache=True)
def elements_into(p, M, out):
    """Osculating inclination (rad), e cos w, e sin w and node of the pair. Beyond 90 deg the orbit has
    tipped through edge-on: star 1 then passes on the other side of star 2's centre."""
    x, y, z, u, v, w = p[0], p[1], p[2], p[6], p[7], p[8]
    lx, ly, lz = y * w - z * v, z * u - x * w, x * v - y * u
    L = np.sqrt(lx * lx + ly * ly + lz * lz)
    r = np.sqrt(x * x + y * y + z * z)
    # eccentricity vector
    ex = (v * lz - w * ly) / M - x / r
    ey = (w * lx - u * lz) / M - y / r
    ez = (u * ly - v * lx) / M - z / r
    n = np.sqrt(lx * lx + ly * ly)
    nx, ny = -ly / n, lx / n                        # direction of the node (star 1 receding)
    # third axis: in the orbit's plane, 90 deg ahead of the node
    kx, ky, kz = lx / L, ly / L, lz / L
    qx, qy, qz = ky * 0.0 - kz * ny, kz * nx - kx * 0.0, kx * ny - ky * nx
    out[0] = np.arccos(lz / L)
    out[1] = ex * nx + ey * ny
    out[2] = ex * qx + ey * qy + ez * qz
    out[3] = np.arctan2(ny, nx)


_GX, _GW = np.polynomial.legendre.leggauss(8)
_GX, _GW = 0.5 * (_GX + 1.0), 0.5 * _GW                 # nodes and weights on [0, 1]


@nb.njit(cache=True)
def _drift(s, o, mu, dt):
    """Advance position s[o:o+3] and velocity s[o+6:o+9] along their Kepler ellipse."""
    x, y, z, u, v, w = s[o], s[o + 1], s[o + 2], s[o + 6], s[o + 7], s[o + 8]
    r0 = np.sqrt(x * x + y * y + z * z)
    al = 2.0 / r0 - (u * u + v * v + w * w) / mu                         # 1/a
    a = 1.0 / al
    n = np.sqrt(mu * al) * al
    ec = 1.0 - r0 * al                                                   # e cos E0
    es = (x * u + y * v + z * w) * np.sqrt(al / mu)                      # e sin E0
    dM = n * dt
    E = dM / (1.0 - ec)
    if abs(E) > 1.0:
        E = dM + es * (np.cos(dM) - 1.0) + ec * np.sin(dM)
    sE = cE = 0.0
    for _ in range(12):
        sE, cE = np.sin(E), np.cos(E)
        f0 = E - ec * sE + es * (1.0 - cE) - dM
        f1 = 1.0 - ec * cE + es * sE
        f2 = ec * sE + es * cE
        d = -f0 / f1
        d = -f0 / (f1 + 0.5 * d * f2)
        E += d
        if abs(d) < 1e-7:                    # third-order method: the next error is ~d^3
            break
    sE, cE = np.sin(E), np.cos(E)
    r = a * (1.0 - ec * cE + es * sE)
    f = 1.0 - (1.0 - cE) * a / r0
    g = dt + (sE - E) / n
    fd = -n * a * a * sE / (r * r0)
    gd = 1.0 - (1.0 - cE) * a / r
    s[o], s[o + 1], s[o + 2] = f * x + g * u, f * y + g * v, f * z + g * w
    s[o + 6], s[o + 7], s[o + 8] = fd * x + gd * u, fd * y + gd * v, fd * z + gd * w


@nb.njit(cache=True)
def _kick(s, h, g1, g2, g3, beta, a):
    """The disturbing accelerations: everything except the two Kepler pulls."""
    _deriv(s, g1, g2, g3, beta, a)
    M = g1 + g2
    r2 = s[0] * s[0] + s[1] * s[1] + s[2] * s[2]
    R2 = s[3] * s[3] + s[4] * s[4] + s[5] * s[5]
    c = M / (r2 * np.sqrt(r2))
    q = (M + g3) / (R2 * np.sqrt(R2))
    for k in range(3):
        s[6 + k] += h * (a[6 + k] + c * s[k])
        s[9 + k] += h * (a[9 + k] + q * s[3 + k])


@nb.njit(cache=True)
def _advance(s, h, g1, g2, g3, beta, X, W, a):
    """Kepler drifts with kicks at the Gauss points of an interval of length h."""
    M, Mt = g1 + g2, g1 + g2 + g3
    last = 0.0
    for i in range(X.size):
        _drift(s, 0, M, (X[i] - last) * h)
        _drift(s, 3, Mt, (X[i] - last) * h)
        _kick(s, W[i] * h, g1, g2, g3, beta, a)
        last = X[i]
    _drift(s, 0, M, (1.0 - last) * h)
    _drift(s, 3, Mt, (1.0 - last) * h)


@nb.njit(cache=True)
def _run(s0, tref, h, g1, g2, g3, beta, X, W, t_ecl, which, t_rv, t_inc):
    """Integrate outward from tref in both directions and evaluate all observables."""
    M, Mt = g1 + g2, g1 + g2 + g3
    f1, f2, f3 = g2 / M, g1 / M, g3 / Mt
    ecl = np.empty(t_ecl.size)
    rv = np.empty((t_rv.size, 2))
    inc = np.empty((t_inc.size, 12))
    a, p = np.empty(12), np.empty(12)
    # one time-ordered list of requests: (time, kind, index)
    nq = t_ecl.size + t_rv.size + t_inc.size
    T = np.empty(nq)
    T[:t_ecl.size] = t_ecl
    T[t_ecl.size:t_ecl.size + t_rv.size] = t_rv
    T[t_ecl.size + t_rv.size:] = t_inc
    order = np.argsort(T)
    first = nq
    for k in range(nq):
        if T[order[k]] >= tref:
            first = k
            break
    for sign in (1, -1):
        hs = h * sign
        s = s0.copy()
        n = 0
        k = first if sign == 1 else first - 1
        while (k < nq) if sign == 1 else (k >= 0):
            j = order[k]
            m = int((T[j] - tref) * sign / h)
            while n < m:
                _advance(s, hs, g1, g2, g3, beta, X, W, a)
                n += 1
            t = tref + n * hs
            p[:] = s
            if j < t_ecl.size:
                te = T[j] - f3 * s[5] / C_AUD
                _advance(p, te - t, g1, g2, g3, beta, X, W, a)
                for _ in range(8):           # Newton steps to the smallest projected separation
                    _deriv(p, g1, g2, g3, beta, a)
                    Vx, Vy = f3 * p[9], f3 * p[10]
                    rx, ry = p[0] - Vx * p[2] / C_AUD, p[1] - Vy * p[2] / C_AUD
                    vx, vy = p[6] - Vx * p[8] / C_AUD, p[7] - Vy * p[8] / C_AUD
                    dt = -(rx * vx + ry * vy) / (vx * vx + vy * vy + rx * a[6] + ry * a[7])
                    dt = min(1.0, max(-1.0, dt))
                    _drift(p, 0, M, dt)
                    _drift(p, 3, Mt, dt)
                    te += dt
                    if abs(dt) < 1e-8:
                        break
                if (p[2] > 0) == (which[j] == 1):          # star 1 is behind at primary eclipse
                    ecl[j] = te + (f1 - f2) * p[2] / C_AUD + f3 * p[5] / C_AUD
                else:
                    ecl[j] = np.nan
            elif j < t_ecl.size + t_rv.size:
                te = T[j] - f3 * s[5] / C_AUD
                _advance(p, te - t, g1, g2, g3, beta, X, W, a)
                dt = (T[j] - f3 * p[5] / C_AUD) - te
                _drift(p, 0, M, dt)
                _drift(p, 3, Mt, dt)
                _deriv(p, g1, g2, g3, beta, a)
                r = np.sqrt(p[0] ** 2 + p[1] ** 2 + p[2] ** 2)
                for q in range(2):
                    f = f1 if q == 0 else -f2                # star's position = f d
                    gj = g2 if q == 0 else g1
                    vz = f * p[8] + f3 * p[11]
                    v2 = 0.0
                    for i in range(3):
                        v2 += (f * p[6 + i] + f3 * p[9 + i]) ** 2
                    rv[j - t_ecl.size, q] = (vz - f * a[8] * f * p[2] / C_AUD + v2 / (2 * C_AUD)
                                             + gj / (r * C_AUD)) * KMS
            else:
                _advance(p, T[j] - t, g1, g2, g3, beta, X, W, a)
                inc[j - t_ecl.size - t_rv.size] = p
            k += sign
    return ecl, rv, inc


@nb.njit(cache=True)
def _run_dop(s0, tref, h, g1, g2, g3, beta, A, B, t_ecl, which, t_rv, t_inc):
    """Integrate outward from tref in both directions and evaluate all observables."""
    M, Mt = g1 + g2, g1 + g2 + g3
    f1, f2 = g2 / M, g1 / M
    K, y = np.empty((_NS, 12)), np.empty(12)
    ecl = np.empty(t_ecl.size)
    rv = np.empty((t_rv.size, 2))
    inc = np.empty((t_inc.size, 12))
    a = np.empty(12)
    p = np.empty(12)
    for sign in (1.0, -1.0):
        hs = h * sign
        nmax = 0
        for arr in (t_ecl, t_rv, t_inc):
            for t in arr:
                x = (t - tref) * sign
                if x >= 0:
                    nmax = max(nmax, int(x / h))
        ne = np.full(t_ecl.size, -1)
        nr = np.full(t_rv.size, -1)
        ni = np.full(t_inc.size, -1)
        for j in range(t_ecl.size):
            if (t_ecl[j] - tref) * sign >= 0:
                ne[j] = int((t_ecl[j] - tref) * sign / h)
        for j in range(t_rv.size):
            if (t_rv[j] - tref) * sign >= 0:
                nr[j] = int((t_rv[j] - tref) * sign / h)
        for j in range(t_inc.size):
            if (t_inc[j] - tref) * sign >= 0:
                ni[j] = int((t_inc[j] - tref) * sign / h)
        s = s0.copy()
        for n in range(nmax + 1):
            t = tref + n * hs
            for j in range(t_ecl.size):
                if ne[j] != n:
                    continue
                # Newton steps to the smallest projected separation of the *seen* discs
                te = t_ecl[j]
                te -= g3 / Mt * s[5] / C_AUD
                for _ in range(6):
                    _step(s, te - t, g1, g2, g3, beta, A, B, K, y, p)
                    _deriv(p, g1, g2, g3, beta, a)
                    Vx, Vy = g3 / Mt * p[9], g3 / Mt * p[10]
                    rx, ry = p[0] - Vx * p[2] / C_AUD, p[1] - Vy * p[2] / C_AUD
                    vx, vy = p[6] - Vx * p[8] / C_AUD, p[7] - Vy * p[8] / C_AUD
                    gg = rx * vx + ry * vy
                    dg = vx * vx + vy * vy + rx * a[6] + ry * a[7]
                    dt = -gg / dg
                    if dt > 1.0:
                        dt = 1.0
                    elif dt < -1.0:
                        dt = -1.0
                    te += dt
                    if abs(dt) < 1e-9:
                        break
                ok = (p[2] > 0) == (which[j] == 1)          # star 1 behind at primary eclipse
                ecl[j] = (te + (f1 - f2) * p[2] / C_AUD + g3 / Mt * p[5] / C_AUD) if ok else np.nan
            for j in range(t_rv.size):
                if nr[j] != n:
                    continue
                te = t_rv[j]
                zz = g3 / Mt * s[5]
                for _ in range(2):
                    _step(s, te - zz / C_AUD - t, g1, g2, g3, beta, A, B, K, y, p)
                    zz = g3 / Mt * p[5]
                _deriv(p, g1, g2, g3, beta, a)
                r = np.sqrt(p[0] ** 2 + p[1] ** 2 + p[2] ** 2)
                for q in range(2):
                    f = f1 if q == 0 else -f2                # star's position = f d
                    gj = g2 if q == 0 else g1
                    vz = f * p[8] + g3 / Mt * p[11]
                    az = f * a[8]
                    v2 = 0.0
                    for m in range(3):
                        v2 += (f * p[6 + m] + g3 / Mt * p[9 + m]) ** 2
                    rv[j, q] = (vz - az * f * p[2] / C_AUD + v2 / (2 * C_AUD)
                                + gj / (r * C_AUD)) * KMS
            for j in range(t_inc.size):
                if ni[j] != n:
                    continue
                _step(s, t_inc[j] - t, g1, g2, g3, beta, A, B, K, y, p)
                inc[j] = p
            _step(s, hs, g1, g2, g3, beta, A, B, K, y, a)
            for q in range(12):
                s[q] = a[q]
    return ecl, rv, inc


def _kepler_state(a, e, inc, node, omega, M, gm):
    """Position and velocity (AU, AU/day) on a Kepler ellipse."""
    E = M + e * np.sin(M)
    for _ in range(100):
        d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E -= d
        if abs(d) < 1e-15:
            break
    n = np.sqrt(gm / a ** 3)
    q = np.sqrt(1 - e * e)
    x, y = a * (np.cos(E) - e), a * q * np.sin(E)
    u = n * a / (1 - e * np.cos(E))
    vx, vy = -u * np.sin(E), u * q * np.cos(E)
    cw, sw, cn, sn, ci, si = (np.cos(omega), np.sin(omega), np.cos(node), np.sin(node),
                              np.cos(inc), np.sin(inc))
    P = np.array([cn * cw - sn * sw * ci, sn * cw + cn * sw * ci, sw * si])
    Q = np.array([-cn * sw - sn * cw * ci, -sn * sw + cn * cw * ci, cw * si])
    return P * x + Q * y, P * vx + Q * vy


#: Parameters of the three-body model. T0: middle of primary eclipse number 0 minus the published
#: time, seconds (the light travel time inside the pair, 1.9 s, comes on top). P: osculating
#: period, days, minus the published one (1e-6 d).
NAMES = ["T0", "P", "ecosw", "esinw", "cosi", "M1", "M2", "m3", "lnP3", "se3c", "se3s", "T3",
         "cosi3", "node3", "prec"]
P_REF = 24.5921766
T_REF = 2459100.59349


def initial_state(p: dict) -> tuple[np.ndarray, float, float, float, float]:
    """State at T_REF from the parameters; returns also G m and beta."""
    g1, g2, g3 = GM * p["M1"], GM * p["M2"], GM * p["m3"]
    P1 = P_REF + p["P"] * 1e-6
    e1, w1 = np.hypot(p["ecosw"], p["esinw"]), np.arctan2(p["esinw"], p["ecosw"])
    a1 = (g1 + g2) ** (1 / 3) * (P1 / (2 * np.pi)) ** (2 / 3)
    i1 = np.arccos(p["cosi"])
    beta = p["prec"] * 1e-6 * (g1 + g2) * a1 * (1 - e1 ** 2) / np.pi
    # outer orbit
    P3 = np.exp(p["lnP3"]) * 365.25
    e3 = p["se3c"] ** 2 + p["se3s"] ** 2
    w3 = np.arctan2(p["se3s"], p["se3c"])
    a3 = (g1 + g2 + g3) ** (1 / 3) * (P3 / (2 * np.pi)) ** (2 / 3)
    M3 = 2 * np.pi * (T_REF - (2451545.0 + (p["T3"] - 2000.0) * 365.25)) / P3
    M3 = (M3 + np.pi) % (2 * np.pi) - np.pi
    D, Dv = _kepler_state(a3, e3, np.arccos(p["cosi3"]), p["node3"], w3, M3, g1 + g2 + g3)
    # inner orbit: at the *emission* time of the reference eclipse star 1 is at conjunction
    from eclipse import mid_eclipse_mean_anomaly
    zab = g3 / (g1 + g2 + g3) * D[2]
    Mc = mid_eclipse_mean_anomaly(e1, w1, i1, 1)
    t_em = T_REF + p["T0"] / 86400.0 - zab / C_AUD
    M1 = Mc + 2 * np.pi * (T_REF - t_em) / P1
    d, dv = _kepler_state(a1, e1, i1, 0.0, w1, M1, g1 + g2)
    return np.concatenate([d, D, dv, Dv]), g1, g2, g3, beta


def elements(states: np.ndarray, p: dict) -> np.ndarray:
    """Osculating elements of the pair: inclination (rad), e cos w, e sin w, node (rad)."""
    out = np.empty((len(states), 4))
    for j, s in enumerate(states):
        elements_into(s, GM * (p["M1"] + p["M2"]), out[j])
    return out


def simulate(p: dict, t_ecl, which, t_rv, t_state=(), step: float = P_REF / 3):
    """Seen eclipse times (BJD), velocities (km/s) of stars 1 and 2 about the centre of mass
    of the whole system, and the full state (d, D, d', D'; AU, AU/day) at ``t_state``."""
    s0, g1, g2, g3, beta = initial_state(p)
    return _run(s0, T_REF, step, g1, g2, g3, beta, _GX, _GW, np.asarray(t_ecl, float),
                np.asarray(which, np.int64), np.asarray(t_rv, float), np.asarray(t_state, float))


def simulate_dop(p: dict, t_ecl, which, t_rv, t_state=(), step: float = 0.15):
    """The same with the general integrator: about 100 times slower."""
    s0, g1, g2, g3, beta = initial_state(p)
    return _run_dop(s0, T_REF, step, g1, g2, g3, beta, _A, _B, np.asarray(t_ecl, float),
                    np.asarray(which, np.int64), np.asarray(t_rv, float), np.asarray(t_state, float))
