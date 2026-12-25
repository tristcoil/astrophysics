"""Fit many emission lines in many spectra at once.

The model for one spectrum in one wavelength window is a smooth continuum plus Gaussian lines
at known wavelengths. All lines of a window share one velocity and one width, because MUSE's
own blur (about 2.5-2.9 A) is much wider than the gas motions. Each Gaussian is averaged over
the 1.25 A pixels, so its coefficient is the flux of the line.

* ``free=True`` finds velocity and width as well (Gauss-Newton steps);
* ``free=False`` keeps them at given values, which leaves a linear problem. That is the way to
  measure faint lines: the bright ones tell where to look and how wide.

Missing channels are skipped, and a spectrum that lacks more than a fifth of them gets no value.

``line_sum`` is the simpler alternative for a line that stands alone: add up the light above a
straight continuum. It does not care about the shape of the line.
"""

from __future__ import annotations

import sys
from math import erf, exp, sqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402,F401  (sets the number of threads before numba loads)
import numpy as np  # noqa: E402
from numba import njit  # noqa: E402

C_KMS = 299792.458


@njit(cache=True)
def _solve(a, b):
    """Solve a x = b in place for a small matrix (Gaussian elimination with pivoting)."""
    n, m = b.shape
    for i in range(n):
        p = i
        for r in range(i + 1, n):
            if abs(a[r, i]) > abs(a[p, i]):
                p = r
        if not abs(a[p, i]) > 1e-300:
            return False
        if p != i:
            for c in range(n):
                a[i, c], a[p, c] = a[p, c], a[i, c]
            for c in range(m):
                b[i, c], b[p, c] = b[p, c], b[i, c]
        for r in range(i + 1, n):
            f = a[r, i] / a[i, i]
            if f != 0.0:
                for c in range(i, n):
                    a[r, c] -= f * a[i, c]
                for c in range(m):
                    b[r, c] -= f * b[i, c]
    for i in range(n - 1, -1, -1):
        for c in range(m):
            s = b[i, c]
            for k in range(i + 1, n):
                s -= a[i, k] * b[k, c]
            b[i, c] = s / a[i, i]
    return True


@njit(cache=True)
def _design(x, wave, centres, group, weight, n_group, n_poly, v, sg, amp, slopes):
    """Fill the columns: one per line group, the polynomial, and (if slopes) d/dv, d/dsigma."""
    nw = wave.size
    dw = wave[1] - wave[0]
    mid, half = 0.5 * (wave[0] + wave[-1]), 0.5 * (wave[-1] - wave[0])
    x[:, :] = 0.0
    for k in range(centres.size):
        g, lam = group[k], centres[k]
        mu = lam * (1.0 + v / 299792.458)
        for j in range(nw):
            a = (wave[j] - 0.5 * dw - mu) / sg
            b = (wave[j] + 0.5 * dw - mu) / sg
            if b < -7.0 or a > 7.0:
                continue
            x[j, g] += weight[k] * 0.5 * (erf(b / 1.4142135623730951)
                                          - erf(a / 1.4142135623730951)) / dw
            if slopes:
                ea, eb = exp(-0.5 * a * a), exp(-0.5 * b * b)
                f = weight[k] * amp[g] / (2.5066282746310002 * dw * sg)
                x[j, n_group + n_poly] += f * (ea - eb) * lam / 299792.458
                x[j, n_group + n_poly + 1] += f * (a * ea - b * eb)
    for j in range(nw):
        u, p = (wave[j] - mid) / half, 1.0
        for q in range(n_poly):
            x[j, n_group + q] = p
            p *= u


@njit(cache=True)
def _normal(x, d, use):
    a, b = np.zeros((use, use)), np.zeros((use, 1))
    for j in range(x.shape[0]):
        if np.isfinite(d[j]):
            for c in range(use):
                xc = x[j, c]
                if xc != 0.0:
                    b[c, 0] += xc * d[j]
                    for e in range(use):
                        a[c, e] += xc * x[j, e]
    return a, b


@njit(cache=True)
def _fit_many(wave, data, var, centres, group, weight, v0, s0, free, n_poly, rounds, s_lo, s_hi,
              v_max):
    ns, nw = data.shape
    ng = group.max() + 1
    nl = ng + n_poly                       # linear parameters
    n_all = nl + (2 if free else 0)
    flux, err = np.full((ns, ng), np.nan), np.full((ns, ng), np.nan)
    cont = np.full(ns, np.nan)
    vel, sig, rms = np.full(ns, np.nan), np.full(ns, np.nan), np.full(ns, np.nan)
    x, amp = np.zeros((nw, n_all)), np.zeros(ng)
    for s in range(ns):
        d = data[s]
        there = np.isfinite(d).sum()            # with big gaps, a line may stand where nothing was seen
        if there < max(n_all + 2, 0.8 * nw) or not (np.isfinite(v0[s]) and np.isfinite(s0[s])):
            continue
        v, sg, good = v0[s], s0[s], True
        sol = np.zeros((n_all, 1))
        for it in range(rounds if free else 1):
            slopes = free and it > 0
            _design(x, wave, centres, group, weight, ng, n_poly, v, sg, amp, slopes)
            use = n_all if slopes else nl
            a, b = _normal(x, d, use)
            good = _solve(a, b)
            if not good:
                break
            sol[:use, 0] = b[:, 0]
            amp[:] = b[:ng, 0]
            if slopes:
                dv = min(max(b[nl, 0], -60.0), 60.0)
                ds = min(max(b[nl + 1, 0], -0.3 * sg), 0.3 * sg)
                v, sg = v + dv, min(max(sg + ds, s_lo), s_hi)
                if abs(v - v0[s]) > v_max:
                    good = False
                    break
                if abs(dv) < 0.02 and abs(ds) < 5e-4 * sg:
                    break
        if not good:
            continue
        # Last solution at the converged velocity and width, with its covariance:
        # inv(X'X) X' V X inv(X'X), V being the variance of each channel. If velocity and
        # width were free, their columns stay in, so their uncertainty enters the flux errors.
        _design(x, wave, centres, group, weight, ng, n_poly, v, sg, amp, free)
        a, b = _normal(x, d, n_all)
        inv = np.eye(n_all)
        a2 = a.copy()
        if not (_solve(a, b) and _solve(a2, inv)):
            continue
        square, count, noise = 0.0, 0, np.zeros(ng)
        for j in range(nw):
            if not np.isfinite(d[j]):
                continue
            r = d[j]
            for c in range(n_all):
                r -= x[j, c] * b[c, 0]
            square += r * r
            count += 1
            for g in range(ng):
                h = 0.0
                for c in range(n_all):
                    h += inv[g, c] * x[j, c]
                noise[g] += h * h * var[s, j]
        for g in range(ng):
            flux[s, g], err[s, g] = b[g, 0], sqrt(noise[g])
        cont[s], vel[s], sig[s] = b[ng, 0], v, sg
        rms[s] = sqrt(square / max(count - n_all, 1))
    return flux, err, cont, vel, sig, rms


def fit(wave, data, lines, *, var=None, velocity=0.0, sigma=1.15, free=False, n_poly=2,
        rounds=25, sigma_range=(0.8, 2.2), v_max=250.0) -> dict:
    """Fit a window of many spectra.

    ``data`` is [spectrum, channel]. ``lines`` maps a name to a wavelength (air, Angstrom), or
    to a list of (wavelength, relative flux) for lines tied together at fixed ratios (which
    should add up to 1 if the flux of the whole group is wanted). ``var`` is the variance of
    each channel; without it, the scatter around the fit is used and errors are approximate.
    Returns flux and err (dicts by name), cont, velocity (km/s), sigma (A) and rms arrays.
    """
    wave = np.asarray(wave, float)
    data = np.ascontiguousarray(np.asarray(data, float))
    names = list(lines)
    centres, group, weight = [], [], []
    for g, name in enumerate(names):
        members = lines[name] if isinstance(lines[name], (list, tuple)) else [(lines[name], 1.0)]
        for lam, share in members:
            centres.append(lam)
            group.append(g)
            weight.append(share)
    ns = len(data)
    v0 = np.broadcast_to(np.asarray(velocity, float), (ns,)).copy()
    s0 = np.broadcast_to(np.asarray(sigma, float), (ns,)).copy()
    unit = var is None
    v = np.ones((1, 1)) if unit else np.ascontiguousarray(np.asarray(var, float))
    if unit:
        v = np.broadcast_to(v, data.shape).copy()
    flux, err, cont, vel, sig, rms = _fit_many(
        wave, data, v, np.array(centres, float), np.array(group), np.array(weight, float),
        v0, s0, free, n_poly, rounds, *sigma_range, v_max)
    if unit:
        err = err * rms[:, None]
    return {"flux": {n: flux[:, g] for g, n in enumerate(names)},
            "err": {n: err[:, g] for g, n in enumerate(names)},
            "cont": cont, "velocity": vel, "sigma": sig, "rms": rms}


def line_sum(wave, data, centre: float, half: float, cont: tuple, *, velocity=0.0) -> np.ndarray:
    """Light within +-half of the line above a straight line through the continuum windows.

    ``cont`` is a list of (low, high) windows. Pixels cut by the edge of the summing window
    count with the fraction inside, so the result does not jump with the velocity.
    """
    wave, data = np.asarray(wave, float), np.asarray(data, float)
    dw = wave[1] - wave[0]
    shift = np.broadcast_to(1 + np.asarray(velocity, float) / C_KMS, (len(data),))
    mask = np.zeros(len(wave), bool)
    for lo, hi in cont:
        mask |= (wave >= lo) & (wave <= hi)
    u = wave - centre
    coeff = np.linalg.pinv(np.stack([np.ones(mask.sum()), u[mask]], 1)) @ data[:, mask].T
    excess = data - coeff[0][:, None] - coeff[1][:, None] * u
    mu = centre * shift[:, None]
    inside = np.clip((np.minimum(wave + dw / 2, mu + half) - np.maximum(wave - dw / 2, mu - half))
                     / dw, 0.0, 1.0)
    return (excess * inside).sum(axis=1) * dw
