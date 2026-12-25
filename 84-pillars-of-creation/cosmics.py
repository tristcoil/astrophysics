"""Tell cosmic rays from sky by comparing exposures of the same field.

A cosmic ray is a charged particle that dumps electrons in a few pixels during one exposure. Two ways:

* `clean_pair`: 1995 took two exposures at the same pointing, so the same pixel saw the same sky twice.
  Whatever is much brighter in one of them is a cosmic ray (and its fainter skirts are removed too).
* `flag_against`: 2014 and 2022 moved the telescope between exposures. The median of all exposures on a
  common grid is projected back onto each detector, and pixels that stand out from it are flagged.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

import exposures as E

BOX = ndi.generate_binary_structure(2, 2)


def clean_pair(a: E.Frame, b: E.Frame, hi: float = 5.0, lo: float = 2.5) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Average of two exposures at one pointing without their cosmic rays.

    Returns (image, sigma, bad, (cr_a, cr_b)). Pixels hit in both exposures are caught later, by their
    sharpness, in `sharp_pixels`.
    """
    base = np.fmin(np.where(a.bad, np.nan, a.data), np.where(b.bad, np.nan, b.data))
    base = np.where(np.isfinite(base), base, 0)
    crs = []
    for f in (a, b):
        s = f.sigma(base)
        # 3% of the local range of the light: pointing jitter of a few hundredths of a pixel moves steep edges
        jitter = 0.03 * (ndi.maximum_filter(base, 3) - ndi.minimum_filter(base, 3))
        z = (f.data - base) / np.hypot(s, jitter)
        core = z > hi
        crs.append(core | (ndi.binary_dilation(core, BOX) & (z > lo)))
    wa, wb = a.exptime * ~(crs[0] | a.bad), b.exptime * ~(crs[1] | b.bad)
    w = wa + wb
    img = np.where(w > 0, (wa * a.data + wb * b.data) / np.maximum(w, 1e-9), np.nan)
    v = (wa**2 * a.sigma(base) ** 2 + wb**2 * b.sigma(base) ** 2) / np.maximum(w, 1e-9) ** 2
    return img.astype(np.float32), np.sqrt(v).astype(np.float32), w == 0, (crs[0], crs[1])


def sharp_pixels(img: np.ndarray, sig: np.ndarray, bad: np.ndarray, k: float = 6.0, ratio: float = 2.0) -> np.ndarray:
    """Isolated pixels too sharp to be starlight: hot pixels, or hits by two cosmic rays in one place.

    A star's light always spills into neighbours; a hot pixel's does not. Flag a pixel that rises k sigma
    over the median of the ring around it while its brightest side neighbour rises `ratio` times less.
    """
    f = np.where(bad | ~np.isfinite(img), np.nan, img)
    fill = np.where(np.isfinite(f), f, np.nanmedian(f))
    ring = np.ones((5, 5), bool)
    ring[1:4, 1:4] = False
    med = ndi.median_filter(fill, footprint=ring)
    up = fill - med
    side = np.zeros((3, 3), bool)
    side[0, 1] = side[2, 1] = side[1, 0] = side[1, 2] = True
    near = ndi.maximum_filter(up, footprint=side)
    second = ndi.percentile_filter(up, 50, footprint=side)
    return (up > k * sig) & (up > ratio * np.maximum(near, sig)) & (second < 0.25 * up)


def flag_against(f: E.Frame, model: np.ndarray, snr: tuple[float, float] = (4.0, 3.0),
                 slope: tuple[float, float] = (1.2, 0.7), extra_sigma: np.ndarray | float = 0.0) -> np.ndarray:
    """Pixels of one exposure that stand out from the expected sky `model` (projected to the detector).

    The tolerance includes the local slope of the model, because a small misregistration or a slightly
    different blur changes steep places most; the second, looser pass takes the skirts of what the first
    found. Both signs are flagged: dead pixels are as wrong as cosmic rays.
    """
    m = np.where(np.isfinite(model), model, f.data)
    s = np.hypot(f.sigma(m), extra_sigma)
    d = np.zeros_like(m)
    for ax in (0, 1):
        g = np.abs(np.diff(m, axis=ax))
        pad = [(0, 0), (0, 0)]
        for side in ((1, 0), (0, 1)):
            pad[ax] = side
            d = np.maximum(d, np.pad(g, pad))
    r = np.abs(f.data - m)
    first = r > snr[0] * s + slope[0] * d
    second = r > snr[1] * s + slope[1] * d
    return (first | (ndi.binary_dilation(first, BOX) & second)) & np.isfinite(model) & ~f.bad


def lacosmic(f: E.Frame, sigclip: float = 4.5, sigfrac: float = 0.3, objlim: float = 5.0, iters: int = 3) -> np.ndarray:
    """Cosmic rays on a single exposure, from their sharp edges (van Dokkum 2001, "L.A.Cosmic").

    The telescope blurs every point of the sky over neighbouring pixels; a cosmic ray never passed through
    it, so its edges are sharper than any star's. A Laplacian (second derivative) on 2x finer pixels
    responds to such edges; a star is spared because its light also shows in a smoother "fine structure" image.
    """
    img = np.where(f.bad, np.nan, f.data)
    img = np.where(np.isfinite(img), img, ndi.median_filter(np.nan_to_num(img, nan=np.nanmedian(img)), 5))
    crs = np.zeros(img.shape, bool)
    lap = np.array([[0, -1, 0], [-1, 4, -1], [0, -1, 0]], np.float32) / 4
    work = img.copy()
    for _ in range(iters):
        fine = np.repeat(np.repeat(work, 2, 0), 2, 1)
        pos = np.clip(ndi.convolve(fine, lap, mode="nearest"), 0, None)
        L = pos.reshape(work.shape[0], 2, work.shape[1], 2).mean((1, 3)) * 4
        smooth = ndi.median_filter(work, 5)
        noise = f.sigma(smooth)
        S = L / (2 * noise)
        S = S - ndi.median_filter(S, 5)
        med3 = ndi.median_filter(work, 3)
        F = np.clip(med3 - ndi.median_filter(med3, 7), 0.01 * noise, None)
        core = (S > sigclip) & (L / F > objlim)
        grown = ndi.binary_dilation(core, BOX) & (S > sigclip)
        grown = ndi.binary_dilation(grown, BOX) & (S > sigclip * sigfrac)
        new = (core | grown) & ~crs
        crs |= new
        if not new.any():
            break
        work = np.where(crs, ndi.median_filter(np.where(crs, smooth, work), 5), work)
    return crs & ~f.bad
