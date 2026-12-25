"""Measured point-spread functions (J. Anderson's STDPSF library, STScI) and star fits with them.

An "effective PSF" answers directly what a detector sees: psf(dx, dy) is the fraction of a star's light
that lands in a pixel whose centre is (dx, dy) pixels from the star. It is tabulated on a grid four times
finer than the pixels, at several places on the detector. Because it was measured from real star fields it
already contains the optics, the pixel's own size and the charge that leaks into neighbouring pixels.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from astropy.io import fits
from scipy import ndimage as ndi

import config as C

OVER, HALF = 4, 50                          # 101 x 101 samples, centre at index 50
# Chip -> quadrant of the 1600 x 1600 layout in which the WFPC2 library stores its PSFs (x0, y0)
WFPC2_QUADRANT = {1: (0, 0), 2: (800, 0), 3: (800, 800), 4: (0, 800)}
LIBRARY = {                                 # nearest measured filter for each of ours
    ("WFPC2", "F439W"): "WFPC2_F555W", ("WFPC2", "F502N"): "WFPC2_F555W", ("WFPC2", "F675W"): "WFPC2_F675W",
    ("WFPC2", "F656N"): "WFPC2_F658N", ("WFPC2", "F658N"): "WFPC2_F658N",
    ("HRC", "F435W"): "ACSHRC_F435W", ("HRC", "F502N"): "ACSHRC_F475W", ("HRC", "F625W"): "ACSHRC_F625W",
    ("HRC", "F658N"): "ACSHRC_F625W",
    ("UVIS", "F438W"): "WFC3UV_F438W", ("UVIS", "F502N"): "WFC3UV_F467M", ("UVIS", "F625W"): "WFC3UV_F621M",
    ("UVIS", "F657N"): "WFC3UV_F621M",
}


@lru_cache(maxsize=None)
def library(name: str):
    with fits.open(C.DATA / "psf" / f"STDPSF_{name}.fits", ignore_missing_end=True) as h:
        d = np.array(h[0].data, dtype=float)
        q = h[0].header
    xs = np.array([q[f"IPSFX{i:02d}"] for i in range(1, q["NXPSFS"] + 1)], float) - 1   # 0-based pixels
    ys = np.array([q[f"JPSFY{i:02d}"] for i in range(1, q["NYPSFS"] + 1)], float) - 1
    return d.reshape(len(ys), len(xs), 101, 101), xs, ys


def library_name(instrument: str, filt: str) -> str | None:
    return LIBRARY.get((instrument, filt))


def at(name: str, x: float, y: float) -> np.ndarray:
    """The PSF at a detector position, interpolated between the four nearest library positions."""
    d, xs, ys = library(name)
    i = int(np.clip(np.searchsorted(xs, x) - 1, 0, len(xs) - 2))
    j = int(np.clip(np.searchsorted(ys, y) - 1, 0, len(ys) - 2))
    u = float(np.clip((x - xs[i]) / max(xs[i + 1] - xs[i], 1), 0, 1))
    v = float(np.clip((y - ys[j]) / max(ys[j + 1] - ys[j], 1), 0, 1))
    return (1 - v) * ((1 - u) * d[j, i] + u * d[j, i + 1]) + v * ((1 - u) * d[j + 1, i] + u * d[j + 1, i + 1])


class Model:
    """One star's PSF with its derivatives, ready to be evaluated at pixel offsets."""

    def __init__(self, psf: np.ndarray):
        gy, gx = np.gradient(psf)
        self.c = [ndi.spline_filter(a, order=3) for a in (psf, gx * OVER, gy * OVER)]

    def __call__(self, dx: np.ndarray, dy: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        pos = [HALF + OVER * dy, HALF + OVER * dx]
        return tuple(ndi.map_coordinates(c, pos, order=3, prefilter=False, mode="nearest") for c in self.c)


def position_in_library(instrument: str, chip: int, x: float, y: float) -> tuple[float, float]:
    if instrument == "WFPC2":
        qx, qy = WFPC2_QUADRANT[chip]
        return x + qx, y + qy
    if instrument == "UVIS":                         # detector 2 is the lower half of the camera's focal plane
        return x, y + (2048 if chip == 1 else 0)
    return x, y


def fit(img: np.ndarray, sig: np.ndarray, bad: np.ndarray, x0, y0, instrument: str, name: str, chip: int,
        half: int = 3, iters: int = 20, plane: bool = True, offset=(0.0, 0.0)) -> dict[str, np.ndarray]:
    """PSF-fit positions (0-based) and fluxes. Free: x, y, flux and a (tilted) background plane.

    offset: detector position of this image's first pixel, for exposures that read out only part of the detector.
    """
    ny, nx = img.shape
    keys = ("x", "y", "flux", "bkg", "ex", "ey", "e_flux", "chi2", "peak", "qfit")
    out = {k: np.full(len(x0), np.nan) for k in keys}
    out["ok"] = np.zeros(len(x0), bool)
    gy, gx = np.mgrid[-half:half + 1, -half:half + 1].astype(float)
    for n, (x, y) in enumerate(zip(np.asarray(x0, float), np.asarray(y0, float))):
        ix, iy = int(round(x)), int(round(y))
        if not (half <= ix < nx - half and half <= iy < ny - half):
            continue
        s = np.s_[iy - half:iy + half + 1, ix - half:ix + half + 1]
        d, e = img[s].astype(float), sig[s].astype(float)
        b = bad[s] | ~np.isfinite(d) | ~np.isfinite(e) | (e <= 0)
        if b[half - 1:half + 2, half - 1:half + 2].any() or b.mean() > 0.3:
            continue
        w = np.where(b, 0.0, 1 / np.where(b, 1.0, e))
        d = np.where(b, 0.0, d)
        model = Model(at(name, *position_in_library(instrument, chip, x + offset[0], y + offset[1])))
        scale = float(np.median(e[~b]))
        cols0 = [np.full_like(d, scale)] + ([gx * scale, gy * scale] if plane else [])
        cx, cy, lam, best = x - ix, y - iy, 1e-3, None

        def solve(cx, cy):
            p, px, py = model(gx - cx, gy - cy)
            A = np.stack([p * scale] + cols0, -1).reshape(-1, 1 + len(cols0)) * w.reshape(-1, 1)
            c, *_ = np.linalg.lstsq(A, (d * w).ravel(), rcond=None)
            r = (d * w).ravel() - A @ c
            J = np.stack([-px * scale * c[0], -py * scale * c[0], p * scale] + cols0, -1).reshape(-1, 3 + len(cols0)) * w.reshape(-1, 1)
            return float(r @ r), r, J, c

        best = solve(cx, cy)
        for _ in range(iters):
            chi2, r, J, c = best
            H = J.T @ J
            D = np.sqrt(np.diag(H)) + 1e-30
            step = np.linalg.solve(H / D[:, None] / D[None, :] + lam * np.eye(len(D)), J.T @ r / D) / D
            tx = float(np.clip(cx + np.clip(step[0], -0.4, 0.4), -1.6, 1.6))
            ty = float(np.clip(cy + np.clip(step[1], -0.4, 0.4), -1.6, 1.6))
            new = solve(tx, ty)
            if new[0] <= chi2:
                done = chi2 - new[0] < 1e-4 and abs(tx - cx) + abs(ty - cy) < 1e-4
                cx, cy, best, lam = tx, ty, new, lam * 0.3
                if done:
                    break
            else:
                lam *= 10
                if lam > 1e6:
                    break
        chi2, r, J, c = best
        try:
            err = np.sqrt(np.diag(np.linalg.inv(J.T @ J)))
        except np.linalg.LinAlgError:
            continue
        flux = c[0] * scale
        res = np.abs(r / np.maximum(w.ravel(), 1e-300) * (w.ravel() > 0))
        out["x"][n], out["y"][n], out["flux"][n], out["bkg"][n] = ix + cx, iy + cy, flux, c[1] * scale
        out["ex"][n], out["ey"][n], out["e_flux"][n] = err[0], err[1], err[2] * scale
        out["chi2"][n], out["qfit"][n] = chi2 / max((w > 0).sum() - len(D), 1), res.sum() / max(abs(flux), 1e-300)
        out["peak"][n] = d[half - 1:half + 2, half - 1:half + 2].max()
        out["ok"][n] = flux > 0 and np.isfinite(err).all() and abs(cx) < 1.5 and abs(cy) < 1.5
    return out
