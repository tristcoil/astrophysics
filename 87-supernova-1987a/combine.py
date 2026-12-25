"""Several exposures of one visit -> one image on the common grid, without cosmic rays.

    1. drizzle every exposure alone onto the grid
    2. match their zero levels (the sky glow changes from orbit to orbit)
    3. take the median, or the fainter one of two: a cosmic ray hits only one of them
    4. project that image back onto each detector ("blot") and flag what stands out
    5. drizzle again, all exposures together, without the flagged pixels

"Drizzling" (Fruchter & Hook 2002) drops each detector pixel's light onto the finer output pixels it overlaps on the
sky; `pixfrac` shrinks the drop a little so that exposures taken a fraction of a pixel apart regain resolution. It
keeps the light: a star has the same total brightness before and after.
"""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from drizzle.resample import Drizzle
from scipy import ndimage as ndi
from scipy.interpolate import RectBivariateSpline

import align as A
import config as C
import cosmics
import exposures as E
import grid

N = C.NPIX


def pixmap(f: E.Frame, al: A.Alignment, step: int = 16) -> np.ndarray:
    """Grid position (X, Y) of every pixel of a frame. Exact on a coarse net, cubic splines between."""
    ny, nx = f.data.shape
    gx, gy = np.arange(0, nx + step, step, float), np.arange(0, ny + step, step, float)
    a, b = np.meshgrid(gx, gy)
    X, Y = al(*A.to_grid(f, a.ravel(), b.ravel()))
    out = np.empty((ny, nx, 2))
    for k, v in enumerate((X, Y)):
        out[..., k] = RectBivariateSpline(gy, gx, v.reshape(a.shape), kx=3, ky=3)(np.arange(ny), np.arange(nx))
    return out


def _drizzle(items, pixfrac: float, var: bool = False):
    """Drizzle [(data, weight, variance, pixmap), ...] onto the grid -> image, weight, sigma."""
    d = Drizzle(kernel="square", out_shape=(N, N), fillval="NAN", disable_ctx=True, **({"fillval2": "NAN"} if var else {}))
    for data, wht, v, pm in items:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            d.add_image(np.where(wht > 0, data, 0).astype(np.float32), exptime=1.0, pixmap=pm, weight_map=wht.astype(np.float32),
                        pixfrac=pixfrac, in_units="cps", **({"data2": np.where(wht > 0, v, 0).astype(np.float32)} if var else {}))
    img, w = d.out_img, d.out_wht
    img = np.where(w > 0, img, np.nan).astype(np.float32)
    if not var:
        return img, w, None
    o2 = d.out_img2[0] if isinstance(d.out_img2, list) else d.out_img2
    return img, w, np.sqrt(np.where(w > 0, o2, np.nan)).astype(np.float32)


def blot(model: np.ndarray, pm: np.ndarray) -> np.ndarray:
    """Look up a grid image at the position of every detector pixel."""
    ok = np.isfinite(model)
    pos = [pm[..., 1], pm[..., 0]]
    v = ndi.map_coordinates(np.where(ok, model, 0).astype(np.float32), pos, order=1, mode="constant", cval=0)
    w = ndi.map_coordinates(ok.astype(np.float32), pos, order=1, mode="constant", cval=0)
    return np.where(w > 0.999, v, np.nan)


def zero_levels(singles: list[np.ndarray], block: int = 20) -> np.ndarray:
    """Additive offset of each exposure that makes them all agree (mean offset zero)."""
    m = N // block
    ref = np.stack([s[: m * block, : m * block].reshape(m, block, m, block).transpose(0, 2, 1, 3).reshape(m, m, -1) for s in singles])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        med = np.nanmedian(ref, -1)
    med = np.where(np.isfinite(ref).mean(-1) > 0.7, med, np.nan)
    ok = np.isfinite(med).all(0)
    if ok.sum() < 12:
        return np.zeros(len(singles))
    d = med[:, ok] - med[:, ok].mean(0)
    o = np.median(d, 1)
    return o - o.mean()


def middle(stack: np.ndarray) -> np.ndarray:
    """Median of the exposures; of two, the fainter."""
    s = np.sort(stack, 0)                                       # NaNs go to the end
    n = np.isfinite(s).sum(0)
    lo, hi = np.maximum((n - 1) // 2, 0), np.maximum(n // 2, 0)
    hi = np.where(n == 2, 0, hi)
    med = 0.5 * (np.take_along_axis(s, lo[None], 0)[0] + np.take_along_axis(s, np.minimum(hi, len(s) - 1)[None], 0)[0])
    return np.where(n > 0, med, np.nan)


def noise_floor(f: E.Frame, res: np.ndarray) -> float:
    """Factor that brings the assumed noise of a frame to the scatter actually seen."""
    z = (res / f.sigma())[~f.bad & np.isfinite(res)]
    return float(1.4826 * np.median(np.abs(z - np.median(z))))


def combine(frames: list[E.Frame], aligns: list[A.Alignment], pixfrac: float = 0.8, passes: int = 2, log=print) -> dict:
    """The five steps above -> the image, its weight (seconds) and noise, and the mask of each exposure."""
    pms = [pixmap(f, a) for f, a in zip(frames, aligns)]
    masks = [np.zeros(f.data.shape, bool) for f in frames]
    scale, offs = [1.0] * len(frames), np.zeros(len(frames))
    for it in range(passes):
        singles = np.stack([_drizzle([(f.data, (~(f.bad | m)).astype(np.float32), None, pm)], 1.0)[0] for f, pm, m in zip(frames, pms, masks)])
        offs = zero_levels(list(singles))
        med = middle(singles - offs[:, None, None])
        for i, (f, pm) in enumerate(zip(frames, pms)):
            model = blot(med, pm) + offs[i]
            scale[i] = noise_floor(f, f.data - model)
            masks[i] = cosmics.flag_against(f, model, extra_sigma=f.sigma(model) * np.sqrt(max(scale[i] ** 2 - 1, 0)))
    ring = [np.hypot((pm[..., 0] - grid.MID) * C.SCALE, (pm[..., 1] - grid.MID) * C.SCALE) < 1.3 for pm in pms]
    hit = [float(np.mean([m[~f.bad].mean() for m, f in zip(masks, frames)])), float(np.mean([m[r & ~f.bad].mean() for m, f, r in zip(masks, frames, ring)]))]
    log(f"zero levels {offs.min():+.1e}..{offs.max():+.1e}, flagged {hit[0] * 100:.2f}% of all pixels, {hit[1] * 100:.2f}% around the ring, noise x{np.median(scale):.2f}")
    items = [(f.data - o, f.exptime * ~(f.bad | m), (f.sigma() * max(s, 1.0)) ** 2, pm) for f, o, m, s, pm in zip(frames, offs, masks, scale, pms)]
    img, wht, err = _drizzle(items, pixfrac, var=True)
    return dict(img=img, wht=wht, err=err, masks=masks, offsets=offs, scale=scale, flagged=hit)


def path(epoch: str, band: str) -> Path:
    return C.WORK / "mosaics" / f"{epoch}_{band}.fits"


def save(p: Path, img, wht, err, **cards) -> None:
    h = grid.header(**cards)
    h["BUNIT"] = "erg/s/cm2/A/arcsec2"
    p.parent.mkdir(parents=True, exist_ok=True)
    fits.HDUList([fits.PrimaryHDU(img.astype(np.float32), h), fits.ImageHDU(wht.astype(np.float32), name="WHT"),
                  fits.ImageHDU(err.astype(np.float32), name="ERR")]).writeto(p, overwrite=True)


def load(epoch: str, band: str, ext: int | str = 0) -> np.ndarray:
    with fits.open(path(epoch, band)) as h:
        return h[ext].data.astype(np.float32)
