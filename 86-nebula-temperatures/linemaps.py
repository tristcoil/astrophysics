"""From a spectral cube to maps of line fluxes, the same way for Orion and for NGC 7009.

A faint line cannot tell its own velocity and width. So both are measured once per pixel on a
bright line of the same kind of gas (H beta, or [N II] 6584 for weakly ionized gas) and then
held fixed. Small offsets between lines are taken from a few co-added spectra.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import linefit as L  # noqa: E402
import numpy as np  # noqa: E402
from scipy.ndimage import gaussian_filter  # noqa: E402

SLAB = 60000          # spectra fitted at a time, to keep memory low


def lsf(wave):
    """Typical Gaussian width (A) of a line in MUSE, fitted to the strong lines."""
    x = (np.asarray(wave, float) - 7000.0) / 1000.0
    return 1.030 - 0.012 * x + 0.0165 * x ** 2


def _fit(wave, data, lines, var, velocity, sigma, **kw) -> dict:
    """``linefit.fit`` in slabs."""
    parts = []
    for a in range(0, len(data), SLAB):
        s = slice(a, a + SLAB)
        pick = lambda q: q[s] if np.ndim(q) else q                        # noqa: E731
        parts.append(L.fit(wave, data[s], lines, var=None if var is None else var[s],
                           velocity=pick(velocity), sigma=pick(sigma), **kw))
    out = {k: np.concatenate([p[k] for p in parts]) for k in ("cont", "velocity", "sigma", "rms")}
    for k in ("flux", "err"):
        out[k] = {n: np.concatenate([p[k][n] for p in parts]) for n in parts[0][k]}
    return out


def _clean(cube, r: dict, line: str, sigma_max: float) -> tuple:
    """Velocity and width maps, smoothed a little, with a wide average where the line is faint."""
    sn = r["flux"][line] / r["err"][line]
    ok = np.isfinite(sn) & (sn > 15) & (r["sigma"] > 0.85) & (r["sigma"] < sigma_max)
    weight = np.where(ok, np.minimum(sn, 200.0), 0.0) ** 2
    out = []
    for key in ("velocity", "sigma"):
        x = np.where(ok, r[key], 0.0)
        near = [gaussian_filter(cube.map(q), 0.7) for q in (weight * x, weight)]
        wide = [gaussian_filter(cube.map(q), 6.0) for q in (weight * x, weight)]
        with np.errstate(invalid="ignore", divide="ignore"):
            m = np.where(near[1] > 15 ** 2, near[0] / near[1], wide[0] / wide[1])
        out.append(m.ravel())
    return tuple(out)


def reference(cube, systemic: float, hb_window=(4850, 4872), sigma_max: float = 2.1) -> dict:
    """Velocity and width in every pixel from H beta ("high") and [N II] 6584 ("low")."""
    ref = {}
    w, d, v = cube.window(*hb_window)
    r = _fit(w, d, {"Hb": 4861.33}, v, systemic, 1.1, free=True)
    ref["high"] = _clean(cube, r, "Hb", sigma_max) + (4861.33,)
    w, d, v = cube.window(6536, 6599)
    r = _fit(w, d, {"a": 6548.05, "Ha": 6562.80, "b": 6583.45}, v, systemic, 1.05, free=True)
    # The [N II] line alone, starting from the common solution
    k = (w > 6572) & (w < 6598)
    start = np.where(np.isfinite(r["velocity"]), r["velocity"], systemic)
    r = _fit(w[k], d[:, k], {"b": 6583.45}, None if v is None else v[:, k], start, 1.05, free=True)
    ref["low"] = _clean(cube, r, "b", sigma_max) + (6583.45,)
    return ref


def fit_window(cube, window: tuple, ref: dict, labels: np.ndarray) -> tuple:
    """Fluxes and errors of one window, with velocity and width borrowed from bright lines.

    ``labels`` (0, 1, ... or -1) says which pixels are added up into the high-quality spectra
    that reveal how far this window's lines sit from the reference line. Returns the fit, that
    offset (km/s), the width relative to the expected one, and the factor by which the errors
    had to be scaled.
    """
    lo, hi, n_poly, which, lines = window
    wave, data, var = cube.window(lo, hi)
    v_ref, s_ref, lam_ref = ref[which]
    s_guess = s_ref * lsf(0.5 * (lo + hi)) / lsf(lam_ref)
    ok = np.isfinite(data).all(1) & np.isfinite(v_ref) & (labels >= 0)
    groups = [np.flatnonzero(ok & (labels == k)) for k in range(labels.max() + 1)]
    groups = [g for g in groups if len(g)]
    vk = np.array([np.median(v_ref[g]) for g in groups])
    sk = np.array([np.median(s_guess[g]) for g in groups])
    free = L.fit(wave, np.stack([data[g].sum(0, dtype=float) for g in groups]), lines,
                 velocity=vk, sigma=sk, free=True, n_poly=n_poly)
    dv, ds = float(np.nanmedian(free["velocity"] - vk)), float(np.nanmedian(free["sigma"] / sk))
    good = np.isfinite(v_ref)
    v = np.where(good, v_ref, np.nanmedian(v_ref)) + dv
    s = np.where(good, s_guess, np.nanmedian(s_guess)) * ds
    out = _fit(wave, data, lines, var, v, s, n_poly=n_poly)
    scale = 1.0
    if var is not None:
        # The archive's errors ignore that resampling correlates neighbouring pixels: rescale
        # them to match the scatter around the fit where the nebula is faint
        faint = np.isfinite(out["rms"]) & (out["cont"] < np.nanmedian(out["cont"]))
        scale = max(1.0, float(np.sqrt(np.nanmedian(out["rms"][faint] ** 2
                                                    / var[faint].mean(1)))))
    for name in out["err"]:
        out["err"][name] = out["err"][name] * scale
    return out, dv, ds, scale


def adaptive(maps: dict, errors: dict, target: dict, widths=(0.0, 0.7, 1.1, 1.7, 2.6, 4.0, 6.0),
             mask=None) -> tuple:
    """Smooth several maps together, in each pixel just as much as the faintest lines need.

    ``target`` = {line: wanted signal-to-noise}. For each Gaussian width all maps are smoothed;
    each pixel then keeps the narrowest width at which every target is met. All maps use the same
    width in the same pixel, so their ratios stay fair. Returns the smoothed maps, their errors
    and the width used (NaN where no width is enough).
    """
    names = list(maps)
    good = np.logical_and.reduce([np.isfinite(maps[n]) for n in names])
    if mask is not None:
        good &= mask
    shape = good.shape
    out = {n: np.full(shape, np.nan) for n in names}
    err = {n: np.full(shape, np.nan) for n in names}
    used = np.full(shape, np.nan)
    for width in widths:
        if width == 0.0:
            smooth = lambda q: q                                          # noqa: E731
            share = good.astype(float)
        else:
            smooth = lambda q, w=width: gaussian_filter(q, w, mode="constant")     # noqa: E731
            share = smooth(good.astype(float))
        with np.errstate(invalid="ignore", divide="ignore"):
            now = {n: smooth(np.where(good, maps[n], 0.0)) / share for n in names}
            if width == 0.0:
                noise = {n: errors[n] for n in names if n in errors}
            else:
                # variance of a weighted mean: weights squared, i.e. a Gaussian sqrt(2) narrower
                sq = lambda q, w=width: (gaussian_filter(q, w / np.sqrt(2), mode="constant")
                                         / (4 * np.pi * w ** 2))          # noqa: E731
                noise = {n: np.sqrt(sq(np.where(good, errors[n], 0.0) ** 2)) / share
                         for n in names if n in errors}
            enough = np.logical_and.reduce([now[n] / noise[n] > sn for n, sn in target.items()])
        take = good & np.isnan(used) & enough
        used[take] = width
        for n in names:
            out[n][take] = now[n][take]
            if n in noise:
                err[n][take] = noise[n][take]
    return out, err, used
