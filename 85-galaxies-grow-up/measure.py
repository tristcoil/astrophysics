"""From a position on the mosaic to a galaxy's size and shape.

For every galaxy and band: cut a stamp, find the sources in it (seeded with the positions
of the published CEERS catalogue, so "the galaxy" means the same thing for everybody),
measure the local sky and noise, fit the target together with neighbours that overlap it,
mask everything else, and grade the result.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: F401,E402  (one BLAS thread per process, before numpy)
import numpy as np  # noqa: E402
from scipy import ndimage as ndi  # noqa: E402
from skimage.segmentation import watershed  # noqa: E402

import mosaics as M  # noqa: E402
import sersic as S  # noqa: E402

PIX = M.PIXEL
# Electrons collected per 10 nJy of source flux: (10 nJy / (PHOTMJSR x pixel solid angle))
# DN/s x detector gain x exposure time. CEERS exposed 2835 s per filter, twice that in F115W.
# PHOTMJSR and PIXAR_SR from the mosaic headers; gain 2.05 (short), 1.82 (long wave) e-/DN.
EXPOSURE_S = {"F115W": 5670.0}
GAIN = {"F115W": 2.05, "F150W": 2.05, "F200W": 2.05}
PSF_FLOOR = 0.02                # relative model error added in quadrature (PSF mismatch)
MAX_NEIGHBOURS = 4


def electrons_per_unit(band: str) -> float:
    h = M.mosaic(band).header
    dn = 1e-8 / (h["PHOTMJSR"] * 1e6 * h["PIXAR_SR"])
    return dn * GAIN.get(band, 1.82) * EXPOSURE_S.get(band, 2835.0)


# --- Sources in a stamp -----------------------------------------------------------------------------

def segment(img: np.ndarray, bad: np.ndarray, seeds: np.ndarray, *, width: float = 1.6,
            thresh: float = 1.5):
    """Split a stamp into sources. ``seeds`` are (x, y) of catalogue entries; seed i gets
    label i + 1. Significant light that belongs to no seed gets labels above that."""
    filled = np.where(bad, 0.0, img)
    sm = ndi.gaussian_filter(filled, width)
    v = sm[~bad]
    lo = np.median(v)
    sig = 1.4826 * np.median(np.abs(v[v < lo] - lo)) if (v < lo).sum() > 50 else M.robust_sigma(v)
    # one refinement without the bright pixels
    faint = v[v < lo + 3 * sig]
    lo = np.median(faint) - 0.3 * (np.mean(faint) - np.median(faint))
    sig = M.robust_sigma(faint[faint < lo + 2.5 * sig]) * 1.05
    det = (sm > lo + thresh * sig) & ~bad
    lab, n = ndi.label(det)
    if n:
        area = ndi.sum_labels(det, lab, np.arange(1, n + 1))
        det &= ~np.isin(lab, 1 + np.flatnonzero(area < 12))
    marks = np.zeros(img.shape, int)
    ny, nx = img.shape
    for i, (x, y) in enumerate(seeds):
        ix, iy = int(round(x)), int(round(y))
        if 0 <= ix < nx and 0 <= iy < ny:
            y0, y1, x0, x1 = max(iy - 1, 0), min(iy + 2, ny), max(ix - 1, 0), min(ix + 2, nx)
            patch = det[y0:y1, x0:x1] & (marks[y0:y1, x0:x1] == 0)
            marks[y0:y1, x0:x1][patch] = i + 1
    labels = watershed(-sm, marks, mask=det) if marks.any() else np.zeros(img.shape, int)
    rest, n = ndi.label(det & (labels == 0))
    labels = np.where(rest > 0, rest + len(seeds), labels)
    return labels, float(lo), float(sig), sm


def first_guess(img: np.ndarray, seg: np.ndarray, x: float, y: float):
    """Flux, half-light radius, axis ratio and angle from the pixels of one segment."""
    yy, xx = np.nonzero(seg)
    v = np.maximum(img[seg], 0.0)
    flux = float(v.sum())
    if flux <= 0 or v.size < 5:
        return None
    dx, dy = xx - x, yy - y
    ixx, iyy, ixy = (v * dx * dx).sum() / flux, (v * dy * dy).sum() / flux, (v * dx * dy).sum() / flux
    th = 0.5 * math.atan2(2 * ixy, ixx - iyy)
    root = math.sqrt(((ixx - iyy) / 2) ** 2 + ixy ** 2)
    big, small = (ixx + iyy) / 2 + root, max((ixx + iyy) / 2 - root, 0.3)
    q = min(max(math.sqrt(small / max(big, 0.3)), 0.15), 1.0)
    c, s = math.cos(th), math.sin(th)
    r = np.hypot(dx * c + dy * s, (-dx * s + dy * c) / q)
    o = np.argsort(r)
    cum = np.cumsum(v[o])
    r50 = float(np.interp(0.5 * flux, cum, r[o]))
    return {"flux": flux, "r50": max(r50, 0.7), "q": q, "theta": th}


# --- One galaxy, one band --------------------------------------------------------------------------------

def prepare(mo: M.Mosaic, x: float, y: float, cat_x: np.ndarray, cat_y: np.ndarray,
            half: int | None = None, image: np.ndarray | None = None):
    """Stamp, masks, sky, noise and the list of sources to fit. ``cat_x, cat_y`` hold all
    catalogue sources of the field; the entry nearest (x, y) is the target. ``image``
    replaces the mosaic cut-out (used for injected galaxies, whose half is given)."""
    def cut(h):
        if image is not None:
            c = image.shape[0] // 2
            return image[c - h:c + h + 1, c - h:c + h + 1].copy(), (x - int(round(x)) + h, y - int(round(y)) + h)
        return mo.cut(x, y, h)

    def analyse(h):
        img, (tx, ty) = cut(h)
        bad = ~np.isfinite(img)
        x0, y0 = int(round(x)) - h, int(round(y)) - h
        near = np.flatnonzero((np.abs(cat_x - x) < h + 2) & (np.abs(cat_y - y) < h + 2))
        d = np.hypot(cat_x[near] - x, cat_y[near] - y)
        order = np.argsort(d)
        near, d = near[order], d[order]
        if near.size == 0 or d[0] > 3:                       # target not in the list: add it
            seeds = np.vstack([[tx, ty], np.c_[cat_x[near] - x0, cat_y[near] - y0]])
        else:
            seeds = np.c_[cat_x[near] - x0, cat_y[near] - y0]
            seeds[0] = tx, ty
        labels, lo, sig, sm = segment(img, bad, seeds)
        return img, bad, seeds, labels, lo, sig, sm

    h = half or 75
    img, bad, seeds, labels, lo, sig, sm = analyse(h)
    if bad.mean() > 0.35 or bad[h - 3:h + 4, h - 3:h + 4].any():
        return {"status": "off image"}
    if not (labels == 1).any():
        return {"status": "not detected"}
    g = first_guess(img - lo, labels == 1, *seeds[0])
    if g is None:
        return {"status": "not detected"}
    want = int(min(max(8.0 * g["r50"] + 25, 52), 170))
    if half is None and (want > h * 1.15 or want < h * 0.8):
        h = want
        img, bad, seeds, labels, lo, sig, sm = analyse(h)
        if not (labels == 1).any():
            return {"status": "not detected"}
        g = first_guess(img - lo, labels == 1, *seeds[0]) or g

    # Sky level and noise: pixels without sources, away from the target
    yy, xx = np.mgrid[:img.shape[0], :img.shape[1]]
    r = np.hypot(xx - seeds[0][0], yy - seeds[0][1])
    empty = ~ndi.binary_dilation(labels > 0, iterations=4) & ~bad
    far = empty & (r > min(max(3.5 * g["r50"], 30), 0.75 * h))
    if far.sum() < 400:
        far = empty
    if far.sum() < 100:
        return {"status": "crowded"}
    v = img[far]
    m = np.median(v)
    s = 1.4826 * np.median(np.abs(v - m))
    v = v[np.abs(v - m) < 3 * s]
    sky, sigma = float(np.mean(v)), float(np.std(v) * 1.015)
    img = img - sky

    # Neighbours: fit those that overlap the target and are not much fainter, mask the rest
    target = labels == 1
    f_t = max(img[target].sum(), 1e-3)
    grown = ndi.binary_dilation(target, iterations=3)
    mask = bad.copy()
    fit_list, neighbour_flux = [], 0.0
    for lab in np.unique(labels):
        if lab <= 1:
            continue
        seg = labels == lab
        f = float(img[seg].sum())
        touching = bool((grown & seg).any())
        if touching:
            neighbour_flux += max(f, 0.0)
        cy, cx = ((seeds[lab - 1][1], seeds[lab - 1][0]) if lab <= len(seeds)
                  else ndi.center_of_mass(np.maximum(sm, 0) * seg))
        inside = 2 < cx < img.shape[1] - 3 and 2 < cy < img.shape[0] - 3
        if touching and inside and f > 0.05 * f_t:
            gg = first_guess(img, seg, cx, cy)
            if gg is not None:
                fit_list.append((f, cx, cy, gg, seg))
                continue
        mask |= ndi.binary_dilation(seg, iterations=3 if not touching else 1) & ~target
    fit_list.sort(key=lambda t: -t[0])
    for extra in fit_list[MAX_NEIGHBOURS:]:
        mask |= extra[4]
    fit_list = fit_list[:MAX_NEIGHBOURS]
    return {"status": "ok", "img": img, "bad": bad, "mask": mask, "labels": labels, "sky": sky,
            "sigma": sigma, "half": h, "guess": g, "seeds": seeds, "neighbours": fit_list,
            "touch_ratio": neighbour_flux / f_t, "sm": sm - sky}


def _start_row(x, y, g, n=1.5):
    return [x, y, math.log(max(g["flux"], 1e-3) * 1.15), math.log(max(g["r50"], 0.7)), math.log(n),
            min(max(g["q"], 0.1), 0.98), g["theta"]]


def noise_map(model: np.ndarray, sigma: float, gain: float) -> np.ndarray:
    m = np.maximum(model, 0.0)
    return np.sqrt(sigma ** 2 + m / gain + (PSF_FLOOR * m) ** 2)


def fit_galaxy(p: dict, psf: S.PSF, gain: float, *, starts=(1.5, 4.0, 0.8)) -> dict:
    """Fit a prepared stamp. Weights come from the model, not from the noisy data. The later
    starting points (elliptical-like, disc-like) are only used when the first solution looks
    suspicious: a parameter at its limit, no convergence, or n > 5."""
    img, mask, sigma = p["img"], p["mask"], p["sigma"]
    x0, y0 = p["seeds"][0]
    data = np.where(p["bad"], 0.0, img)
    smooth = ndi.gaussian_filter(np.where(mask, 0.0, data), 1.0)
    nb = [_start_row(cx, cy, gg) for _, cx, cy, gg, _ in p["neighbours"]]
    size = img.shape[0]
    best = None
    for n0 in starts:
        sig = noise_map(smooth, sigma, gain)
        f = S.fit(data, sig, mask, np.array([_start_row(x0, y0, p["guess"], n0)] + nb), psf,
                  max_iter=30, tol=1.0, patience=1)
        sig = noise_map(f.model, sigma, gain)
        f = S.fit(data, sig, mask, f.params, psf, max_iter=60, tol=0.1)
        # compare both solutions with the same weights: background noise only
        c = float((((data - f.model)[~mask] / sigma) ** 2).sum())
        if best is None or c < best[0] - 1e-6:
            best = (c, f, n0)
        main = [a for a in f.at_limit if a.endswith("0")]
        if f.converged and not main and math.exp(f.params[0, 4]) < 5:
            break
    _, f, n0 = best
    t = f.params[0]
    err = np.sqrt(np.maximum(np.diag(f.cov)[:7], 0))
    yy, xx = np.mgrid[:size, :size]
    re, q = math.exp(t[3]), t[5]
    c, s = math.cos(t[6]), math.sin(t[6])
    ell = np.hypot((xx - t[0]) * c + (yy - t[1]) * s, (-(xx - t[0]) * s + (yy - t[1]) * c) / q)
    only = S.render(t, img.shape, psf, m=S.fft_even(int(1.75 * size)))
    inner = (ell < max(2 * re, 3.0)) & ~mask
    resid = (data - f.model)
    # residual flux fraction inside 2 R_e, noise-corrected (Hoyos et al. 2012)
    rff = float((np.abs(resid[inner]).sum() - 0.8 * noise_map(f.model, sigma, gain)[inner].sum())
                / max(only[inner].sum(), 1e-6))
    seg = p["labels"] == 1
    seg_flux = float(img[seg].sum())
    snr = seg_flux / math.sqrt(seg.sum() * sigma ** 2 + max(seg_flux, 0) / gain)
    flag = 0
    if any(a in f.at_limit for a in ("lnRe0", "lnn0", "q0", "x0", "y0", "lnF0")):
        flag |= 1                                                   # parameter at a limit
    if not f.converged:
        flag |= 2
    if abs(t[2] - math.log(max(seg_flux, 1e-3))) > 0.9:            # total vs segment, ~1 mag
        flag |= 4
    if re > 0.5 * p["half"]:
        flag |= 8                                                   # larger than the stamp allows
    if p["touch_ratio"] > 1.0:
        flag |= 16                                                  # neighbours outshine it
    return {"x": t[0], "y": t[1], "mag": M.ZEROPOINT - 2.5 / math.log(10) * t[2],
            "re": re * PIX, "n": math.exp(t[4]), "q": q, "theta": t[6],
            "mag_err": 2.5 / math.log(10) * err[2], "re_err": err[3] * re * PIX,
            "n_err": err[4] * math.exp(t[4]), "q_err": err[5], "snr": snr, "sky": p["sky"],
            "sigma": sigma, "chi2nu": f.chi2 / max(f.dof, 1), "rff": rff, "flag": flag,
            "n_fit": len(f.params), "touch": p["touch_ratio"], "half": p["half"], "start_n": n0,
            "seg_mag": M.ZEROPOINT - 2.5 * math.log10(max(seg_flux, 1e-3)),
            "r50_seg": p["guess"]["r50"] * PIX, "params": f.params, "model": f.model}


def measure(band: str, x: float, y: float, cat_x, cat_y, psf: S.PSF, gain: float,
            image=None, half=None, keep_images: bool = False) -> dict:
    mo = M.mosaic(band)
    p = prepare(mo, x, y, cat_x, cat_y, image=image, half=half)
    if p["status"] != "ok":
        return {"status": p["status"]}
    out = fit_galaxy(p, psf, gain)
    out["status"] = "ok"
    ix, iy = int(round(x)) - p["half"], int(round(y)) - p["half"]
    out["pa_sky"] = M.sky_pa(out["theta"], mo.wcs, out["x"] + ix, out["y"] + iy)
    out["dx"], out["dy"] = out["x"] + ix - x, out["y"] + iy - y
    if keep_images:
        out["stamp"] = p
    else:
        out.pop("model"), out.pop("params")
    return out
