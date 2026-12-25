"""Many exposures -> one mosaic on the common grid.

    1. drizzle every exposure alone onto the grid
    2. match their zero levels in the overlaps (the sky glow changes from orbit to orbit)
    3. take the median: moving the telescope between exposures puts each cosmic ray somewhere else
    4. project the median back onto each detector ("blot") and flag what stands out
       (Webb only: what is left, averaged along each detector row, is the read-out's 1/f striping: remove it)
    5. drizzle again, all exposures together, without the flagged pixels

Where only one Hubble exposure covers the sky there is nothing to compare with. There, and only there, cosmic
rays are found by their sharp edges instead (cosmics.lacosmic). Webb's need no such care: its detectors are read
out many times during one exposure, and the pipeline has already removed the jumps cosmic rays leave.

"Drizzling" (Fruchter & Hook 2002) drops each detector pixel's light onto the finer output pixels it
overlaps on the sky; `pixfrac` shrinks the drop a little so that dithered exposures regain resolution.
"""

from __future__ import annotations

import warnings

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
    """Grid position (X, Y) of every pixel of a frame. Exact on a coarse net, cubic splines between
    (good to 0.005 mas rms)."""
    ny, nx = f.data.shape
    gx, gy = np.arange(0, nx + step, step, float), np.arange(0, ny + step, step, float)
    a, b = np.meshgrid(gx, gy)
    X, Y = al(*grid.sky_to_grid(*f.wcs.all_pix2world(a.ravel(), b.ravel(), 0)))
    out = np.empty((ny, nx, 2))
    for k, v in enumerate((X, Y)):
        out[..., k] = RectBivariateSpline(gy, gx, v.reshape(a.shape), kx=3, ky=3)(np.arange(ny), np.arange(nx))
    return out


def _drizzle(items, pixfrac: float, var: bool = False):
    """Drizzle [(data, weight, variance, pixmap), ...] onto the grid -> image, weight, sigma."""
    d = Drizzle(kernel="square", out_shape=(N, N), fillval="NAN", disable_ctx=True,
                **({"fillval2": "NAN"} if var else {}))
    for data, wht, v, pm in items:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            d.add_image(np.where(wht > 0, data, 0).astype(np.float32), exptime=1.0, pixmap=pm,
                        weight_map=wht.astype(np.float32), pixfrac=pixfrac, in_units="cps",
                        **({"data2": np.where(wht > 0, v, 0).astype(np.float32)} if var else {}))
    img, w = d.out_img, d.out_wht
    img = np.where(w > 0, img, np.nan).astype(np.float32)
    if not var:
        return img, w, None
    o2 = d.out_img2[0] if isinstance(d.out_img2, list) else d.out_img2
    return img, w, np.sqrt(np.where(w > 0, o2, np.nan)).astype(np.float32)


def box_of(pm: np.ndarray) -> tuple[slice, slice]:
    x0, x1 = int(max(0, np.floor(pm[..., 0].min()) - 2)), int(min(N, np.ceil(pm[..., 0].max()) + 3))
    y0, y1 = int(max(0, np.floor(pm[..., 1].min()) - 2)), int(min(N, np.ceil(pm[..., 1].max()) + 3))
    return slice(y0, max(y1, y0)), slice(x0, max(x1, x0))


def zero_levels(singles: list[tuple], block: int = 20) -> np.ndarray:
    """Additive offset of each exposure that makes overlapping exposures agree (mean offset zero)."""
    m = N // block
    coarse = []
    for box, img in singles:
        full = np.full((N, N), np.nan, np.float32)
        full[box] = img
        c = full[: m * block, : m * block].reshape(m, block, m, block).transpose(0, 2, 1, 3).reshape(m, m, -1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            med = np.nanmedian(c, -1)
        coarse.append(np.where(np.isfinite(c).mean(-1) > 0.7, med, np.nan))
    n = len(coarse)
    rows, rhs, w = [], [], []
    for i in range(n):
        for j in range(i):
            d = coarse[i] - coarse[j]
            k = np.isfinite(d).sum()
            if k >= 12:
                r = np.zeros(n)
                r[i], r[j] = 1, -1
                rows.append(r)
                rhs.append(np.nanmedian(d))
                w.append(np.sqrt(k))
    if not rows:
        return np.zeros(n)
    M = np.array(rows) * np.array(w)[:, None]
    # lstsq picks the smallest offsets, i.e. a mean of zero within every connected group of exposures
    return np.linalg.lstsq(M, np.array(rhs) * np.array(w), rcond=None)[0]


def blot(model: np.ndarray, pm: np.ndarray, order: int = 1) -> np.ndarray:
    """Look up a grid image at the position of every detector pixel."""
    ok = np.isfinite(model)
    fill = np.where(ok, model, 0).astype(np.float32)
    pos = [pm[..., 1], pm[..., 0]]
    v = ndi.map_coordinates(fill, pos, order=order, mode="constant", cval=0, prefilter=order > 1)
    w = ndi.map_coordinates(ok.astype(np.float32), pos, order=1, mode="constant", cval=0)
    return np.where(w > 0.999, v, np.nan)


def stripes(res: np.ndarray, bad: np.ndarray, amps: int = 4, clip: float = 3.0) -> np.ndarray:
    """1/f noise of a NIRCam detector: the clipped mean of each row, separately for each of the four
    read-out channels. `res` must already have the sky removed, or the nebula itself would be 'cleaned'."""
    ny, nx = res.shape
    r = np.where(bad | ~np.isfinite(res), np.nan, res).reshape(ny, amps, nx // amps)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(3):
            med = np.nanmedian(r, -1, keepdims=True)
            s = 1.4826 * np.nanmedian(np.abs(r - med), -1, keepdims=True)
            r = np.where(np.abs(r - med) > clip * np.nanmedian(s), np.nan, r)
        n = np.isfinite(r).sum(-1)
        row = np.where(n > nx // amps // 8, np.nanmean(r, -1), 0.0)
    row = row - np.median(row, 0, keepdims=True)
    return np.repeat(row[:, :, None], nx // amps, -1).reshape(ny, nx).astype(np.float32)


def noise_floor(f: E.Frame, res: np.ndarray) -> float:
    """Scale factor that brings the assumed noise of a frame to the scatter actually seen."""
    z = (res / f.sigma())[~f.bad & np.isfinite(res)]
    return float(1.4826 * np.median(np.abs(z - np.median(z))))


def combine(frames: list[E.Frame], aligns: list[A.Alignment], pixfrac: float = 0.9, destripe: bool = False,
            passes: int = 2, log=print) -> dict:
    """The five steps above. Returns the mosaic, its weight (seconds) and noise, and the per-exposure masks."""
    keep = []
    pms = []
    for f, a in zip(frames, aligns):
        pm = pixmap(f, a)
        b = box_of(pm)
        if b[0].stop > b[0].start and b[1].stop > b[1].start:
            keep.append((f, a))
            pms.append(pm.astype(np.float32))
    frames = [f for f, _ in keep]
    corr = [np.zeros((), np.float32) for _ in frames]
    masks = [np.zeros(f.data.shape, bool) for f in frames]
    scale = [1.0] * len(frames)
    offs = np.zeros(len(frames))
    cover = np.zeros((N, N), np.uint8)                    # how many exposures see each grid pixel
    for it in range(passes):
        singles = []
        for f, pm, c, m in zip(frames, pms, corr, masks):
            img, _, _ = _drizzle([(f.data - c, (~(f.bad | m)).astype(np.float32), None, pm.astype(float))], 1.0)
            b = box_of(pm)
            singles.append((b, img[b]))
            if it == 0:
                cover[b] += np.isfinite(img[b])
        offs = zero_levels(singles)
        med = median_stack(singles, offs)
        for i, (f, pm) in enumerate(zip(frames, pms)):
            model = blot(med, pm) + offs[i]
            res = f.data - corr[i] - model
            if destripe:
                corr[i] = corr[i] + stripes(res, f.bad | masks[i])
                res = f.data - corr[i] - model
            scale[i] = noise_floor(f, res)
            g = E.Frame(**{**f.__dict__, "data": f.data - corr[i]})
            masks[i] = cosmics.flag_against(g, model, extra_sigma=f.sigma(model) * np.sqrt(max(scale[i] ** 2 - 1, 0)))
        log(f"   pass {it + 1}: zero levels {offs.min():+.2e}..{offs.max():+.2e}, flagged {np.mean([m[~f.bad].mean() for m, f in zip(masks, frames)]) * 100:.2f}%, noise x{np.median(scale):.2f}")
    for f, pm, m in zip(frames, pms, masks):
        if f.instrument == "WFC3/UVIS":
            alone = ndi.map_coordinates(cover, [pm[..., 1], pm[..., 0]], order=0, mode="constant", cval=0) == 1
            m |= alone & sharp_hits(f, alone)
    items = [(f.data - c - o, f.exptime * ~(f.bad | m), (f.sigma() * max(s, 1.0)) ** 2, pm.astype(float))
             for f, c, o, m, s, pm in zip(frames, corr, offs, masks, scale, pms)]
    img, wht, err = _drizzle(items, pixfrac, var=True)
    return dict(img=img, wht=wht, err=err, frames=frames, masks=masks, offsets=offs, stripes=corr, scale=scale)


def sharp_hits(f: E.Frame, where: np.ndarray, tile: int = 256, rim: int = 16) -> np.ndarray:
    """cosmics.lacosmic on those tiles of a frame that contain pixels of `where`."""
    out = np.zeros(where.shape, bool)
    ny, nx = where.shape
    for y in range(0, ny, tile):
        for x in range(0, nx, tile):
            if where[y:y + tile, x:x + tile].sum() < 5:
                continue
            a = np.s_[max(0, y - rim):y + tile + rim, max(0, x - rim):x + tile + rim]
            g = E.Frame(**{**f.__dict__, "data": f.data[a], "bad": f.bad[a]})
            r = cosmics.lacosmic(g)
            i, j = y - a[0].start, x - a[1].start
            out[y:y + tile, x:x + tile] = r[i:i + tile, j:j + tile]
    return out


def median_stack(singles: list[tuple], offs: np.ndarray, rows: int = 250) -> np.ndarray:
    """Median of the single images, strip by strip to save memory. With only two exposures: the fainter one."""
    out = np.full((N, N), np.nan, np.float32)
    for y0 in range(0, N, rows):
        y1 = min(N, y0 + rows)
        layer = []
        for (b, img), o in zip(singles, offs):
            a, z = max(y0, b[0].start), min(y1, b[0].stop)
            if z <= a:
                continue
            q = np.full((y1 - y0, N), np.nan, np.float32)
            q[a - y0:z - y0, b[1]] = img[a - b[0].start:z - b[0].start] - o
            layer.append(q)
        if not layer:
            continue
        s = np.sort(np.stack(layer), 0)                   # NaNs go to the end
        n = np.isfinite(s).sum(0)
        lo, hi = np.maximum((n - 1) // 2, 0), np.maximum(n // 2, 0)
        hi = np.where(n == 2, 0, hi)
        med = 0.5 * (np.take_along_axis(s, lo[None], 0)[0] + np.take_along_axis(s, np.minimum(hi, len(s) - 1)[None], 0)[0])
        out[y0:y1] = np.where(n > 0, med, np.nan)
    return out


def save(path, img, wht, err, **cards) -> None:
    h = grid.header(**cards)
    h["BUNIT"] = "erg/s/cm2/A/arcsec2"
    path.parent.mkdir(parents=True, exist_ok=True)
    fits.HDUList([fits.PrimaryHDU(img.astype(np.float32), h), fits.ImageHDU(wht.astype(np.float32), name="WHT"),
                  fits.ImageHDU(err.astype(np.float32), name="ERR")]).writeto(path, overwrite=True)


def load(epoch: str, filt: str, ext: int | str = 0) -> np.ndarray:
    with fits.open(C.WORK / "mosaics" / f"{epoch}_{filt}.fits") as h:
        return h[ext].data.astype(np.float32)


def fill_gaps(img: np.ndarray, reach: int = 5, keep: np.ndarray | None = None) -> np.ndarray:
    """For pictures only: fill lines and spots without data from their neighbours, at most `reach` pixels
    deep. Measurements always use the untouched mosaics, where those pixels are NaN."""
    out = img.copy()
    for _ in range(reach):
        hole = ~np.isfinite(out)
        if not hole.any():
            break
        v = ndi.gaussian_filter(np.where(hole, 0, out).astype(np.float64), 1.0, truncate=2.0)
        w = ndi.gaussian_filter((~hole).astype(np.float64), 1.0, truncate=2.0)
        edge = hole & (w > 0.12)
        out[edge] = (v[edge] / w[edge]).astype(np.float32)
    return out
