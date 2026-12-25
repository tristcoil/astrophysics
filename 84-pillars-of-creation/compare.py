"""Our mosaics against the official ones: where the stars are, how bright the nebula is, how sharp it looks.

    python compare.py
"""

from __future__ import annotations

import json
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage as ndi

import align as A
import combine as M
import config as C
import exposures as E
import grid
import mosaics
import stars

# file, ours, unit, width of a star (Gaussian sigma, in the product's pixels), maker
PRODUCTS = {
    "Heritage 2014 F657N": ("heritage_f657n.fits", ("2014", "F657N"), "e/s", 0.85, "Hubble Heritage Team, 2015"),
    "MAST 1995 F656N": ("mast_wfpc2_f656n.fits", ("1995", "F656N"), "cts/s", 1.4, "MAST pipeline (HAP)"),
    "MAST 2022 F187N": ("mast_f187n.fits", ("2022", "F187N"), "MJy/sr", 0.95, "Webb pipeline, stage 3"),
    "MAST 2022 F470N": ("mast_f470n.fits", ("2022", "F470N"), "MJy/sr", 1.1, "Webb pipeline, stage 3"),
    "MAST 2022 F770W": ("mast_f770w.fits", ("2022", "F770W"), "MJy/sr", 1.05, "Webb pipeline, stage 3"),
}


def official(name: str) -> tuple[np.ndarray, WCS, float]:
    """An official mosaic in our unit (erg/s/cm2/A/arcsec2), its coordinates and its pixel size (arcsec)."""
    file, (epoch, filt), unit, _, _ = PRODUCTS[name]
    with fits.open(C.OFFICIAL / file) as h:
        x = next(q for q in h if q.data is not None)
        d, q = x.data.astype(np.float32), x.header
        w = WCS(q, naxis=2)
    scale = float(np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))) * 3600
    if unit == "MJy/sr":
        k = E.MJYSR_TO_CGS * E.C_ANGSTROM / (C.FILTER_INFO[filt]["wave"] * 1e4) ** 2
    else:
        k = float(q["PHOTFLAM"]) / scale**2
    return np.where(d == 0, np.nan, d * k).astype(np.float32), w, scale


def rough_offset(img: np.ndarray, X, Y, mag, reach: int = 50, n: int = 40) -> tuple[int, int]:
    """Whole-pixel offset of an image, by vote: the brightest pixels around where each star should be."""
    ny, nx = img.shape
    k = np.where((X > reach + 1) & (X < nx - reach - 2) & (Y > reach + 1) & (Y < ny - reach - 2))[0]
    votes = np.zeros((2 * reach + 1, 2 * reach + 1))
    for i in k[np.argsort(mag[k])][3:3 + n]:
        x, y = int(round(X[i])), int(round(Y[i]))
        c = img[y - reach:y + reach + 1, x - reach:x + reach + 1]
        if np.isfinite(c).mean() > 0.9:
            votes += np.nan_to_num(c, nan=np.nanmedian(c)) > np.nanpercentile(c, 99.8)
    j, i = np.unravel_index(ndi.uniform_filter(votes, 3).argmax(), votes.shape)
    return int(i - reach), int(j - reach)


def star_offsets(img, X, Y, dx, dy, err_star, width: float, scale: float, half: int = 4, first=(0, 0)) -> dict:
    """Stars of a list found on an image: median offset from the list (mas, right/up), scatter and width.

    X, Y: where the stars should be, in the image's own pixels; dx, dy: function turning an offset in those
    pixels into right/up arcsec."""
    ny, nx = img.shape
    ok = (X > half + 2) & (X < nx - half - 3) & (Y > half + 2) & (Y < ny - half - 3)
    i = np.where(ok)[0]
    hi = np.diff(img, axis=1)
    sig = float(1.4826 * np.nanmedian(np.abs(hi - np.nanmedian(hi))) / np.sqrt(2))
    r = stars.fit(np.nan_to_num(img), np.sqrt(sig**2 + (0.03 * np.nan_to_num(img)) ** 2), ~np.isfinite(img),
                  X[i] + first[0], Y[i] + first[1], width, half=half, free_width=True)
    k = r["ok"] & (r["flux"] > 25 * r["e_flux"]) & (np.abs(r["width"] / width - 1) < 0.5)
    k &= np.hypot(r["x"] - X[i] - first[0], r["y"] - Y[i] - first[1]) < 3
    ox, oy = (r["x"] - X[i])[k], (r["y"] - Y[i])[k]
    right, up = dx * ox + dy[0] * oy, dx * 0 + dy[1] * oy + dy[2] * ox
    med = np.array([np.median(right), np.median(up)])
    s = np.hypot(right - med[0], up - med[1])
    c = s < 4 * np.median(s)
    med = np.array([np.median(right[c]), np.median(up[c])])
    return dict(offset=(med * 1e3).round(1).tolist(), scatter=round(float(np.std(np.r_[right[c] - med[0], up[c] - med[1]])) * 1e3, 1),
                err=round(float(1.25 * np.std(np.r_[right[c] - med[0], up[c] - med[1]]) / np.sqrt(c.sum())) * 1e3, 2),
                stars=int(c.sum()), fwhm=round(float(np.median(r["width"][k][c])) * 2.355 * scale, 3))


def _axes(w: WCS, x: float, y: float):
    """How one pixel to the right / up on an official image translates into right / up arcsec on our grid."""
    ra, dec = w.all_pix2world([x, x + 1, x], [y, y, y + 1], 0)
    X, Y = grid.sky_to_grid(ra, dec)
    s = C.SCALE
    return (X[1] - X[0]) * s, ((X[2] - X[0]) * s, (Y[2] - Y[0]) * s, (Y[1] - Y[0]) * s)


def resample(img: np.ndarray, w: WCS, shift=(0.0, 0.0), step: int = 40) -> np.ndarray:
    """An official mosaic looked up on our grid (after moving it by `shift` arcsec right, up)."""
    g = np.arange(0, C.NPIX + step, step, float)
    a, b = np.meshgrid(g, g)
    x, y = w.all_world2pix(*grid.grid_to_sky(a.ravel() - shift[0] / C.SCALE, b.ravel() - shift[1] / C.SCALE), 0)
    from scipy.interpolate import RectBivariateSpline
    n = np.arange(C.NPIX)
    xx = RectBivariateSpline(g, g, x.reshape(a.shape))(n, n)
    yy = RectBivariateSpline(g, g, y.reshape(a.shape))(n, n)
    ok = np.isfinite(img)
    v = ndi.map_coordinates(np.where(ok, img, 0), [yy, xx], order=1, cval=0)
    m = ndi.map_coordinates(ok.astype(np.float32), [yy, xx], order=1, cval=0)
    return np.where(m > 0.99, v, np.nan).astype(np.float32)


def blocks(img: np.ndarray, n: int = 25) -> np.ndarray:
    """Medians of n x n pixel blocks (25 = 1 arcsec): stars and noise drop out, the nebula stays."""
    m = C.NPIX // n
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        q = img[: m * n, : m * n].reshape(m, n, m, n).transpose(0, 2, 1, 3).reshape(m, m, -1)
        return np.where(np.isfinite(q).mean(-1) > 0.95, np.nanmedian(q, -1), np.nan)


def brightness(ours: np.ndarray, theirs: np.ndarray) -> dict:
    """theirs = slope * ours + offset, over 1-arcsec blocks; offset in % of the median nebula."""
    a, b = blocks(ours).ravel(), blocks(theirs).ravel()
    k = np.isfinite(a) & np.isfinite(b)
    a, b = a[k], b[k]
    use = np.ones(len(a), bool)
    for _ in range(8):
        s, o = np.polyfit(a[use], b[use], 1)
        r = b - s * a - o
        use = np.abs(r) < 4 * 1.4826 * np.median(np.abs(r[use]))
    med = float(np.median(a))
    return dict(slope=round(float(s), 4), offset_percent=round(float(o) / med * 100, 2),
                scatter_percent=round(float(1.4826 * np.median(np.abs(r[use]))) / med * 100, 2),
                correlation=round(float(np.corrcoef(a, b)[0, 1]), 5), blocks=int(k.sum()))


def seams(ours: np.ndarray, theirs: np.ndarray, b: dict, least: float = 0.15) -> dict:
    """Where the difference between the two mosaics jumps, which of them has the jump? In units of the median nebula.

    Blocks 4 arcsec apart are compared wherever the smoothed difference changes by more than `least`."""
    a, t = blocks(ours), blocks(theirs)
    med = float(np.nanmedian(a[np.isfinite(t)]))
    d = ndi.generic_filter(np.nan_to_num((t - b["slope"] * a) / med - b["offset_percent"] / 100, nan=-9), np.median, size=5)
    mine, other, step = [], [], []
    for cut in (np.s_[:, 4:], np.s_[4:, :]):
        back = np.s_[:, :-4] if cut[0] == np.s_[:] else np.s_[:-4, :]
        k = (d[cut] > -5) & (d[back] > -5) & (np.abs(d[cut] - d[back]) > least) & np.isfinite((a + t)[cut] + (a + t)[back])
        sign = np.sign(d[cut] - d[back])[k]
        mine += list(sign * (a[cut] - a[back])[k] / med)
        other += list(sign * (t[cut] - t[back])[k] / med)
        step += list(np.abs(d[cut] - d[back])[k])
    if len(step) < 100:
        return dict(places=len(step))
    return dict(places=len(step), step=round(float(np.median(step)), 3), theirs=round(float(np.median(other)), 3), ours=round(float(np.median(mine)), 3))


def one(name: str, keep: bool = False) -> dict:
    _, (epoch, filt), _, width, who = PRODUCTS[name]
    img, w, scale = official(name)
    ours = M.load(epoch, filt)
    with fits.open(mosaics.path(epoch, filt)) as h:
        year = float(h[0].header["EPOCH"])
    g = mosaics.gaia_stars("dr4", 20.0)
    ra, dec, err = A.star_positions(g, year)
    k = err < 3
    ra, dec, err, mag = ra[k], dec[k], err[k], g.g[k]
    x, y = w.all_world2pix(ra, dec, 0)
    ny, nx = img.shape
    right, rest = _axes(w, nx / 2, ny / 2)
    th = star_offsets(img, x, y, right, rest, err, width, scale, first=rough_offset(img, x, y, mag))
    X, Y = grid.sky_to_grid(ra, dec)
    mine = width * scale / C.SCALE                                  # the same star width, in our pixels
    us = star_offsets(ours, X, Y, C.SCALE, (0.0, C.SCALE, 0.0), err, mine, C.SCALE, half=max(4, int(np.ceil(2.2 * mine))))
    moved = resample(img, w, shift=(-th["offset"][0] / 1e3, -th["offset"][1] / 1e3))
    out = dict(maker=who, epoch=epoch, filter=filt, theirs=th, ours=us, brightness=brightness(ours, moved))
    out["seams"] = seams(ours, moved, out["brightness"])
    if keep:
        out["image"] = moved
        out["blocks"] = np.stack([blocks(ours), blocks(moved)]).astype(np.float32)
    return out


def old_pointing() -> list[float]:
    """Where the telescope itself thought it was pointing in 2014, before anybody fitted stars: median offset from the archive's
    later Gaia solution, arcsec east and north. The archive keeps the original coordinates in the headers (name "OPUS")."""
    off = []
    for e in C.exposures("2014", "F657N"):
        with fits.open(e.path) as h:
            for q in (x.header for x in h if x.header.get("WCSNAMEO") == "OPUS" and "GAIA" in x.header.get("WCSNAME", "")):
                off.append([(q["CRVAL1O"] - q["CRVAL1"]) * np.cos(np.radians(q["CRVAL2"])) * 3600, (q["CRVAL2O"] - q["CRVAL2"]) * 3600])
    return np.median(off, 0).round(2).tolist()


def run(log=print) -> dict:
    out, save = {}, {}
    for name in PRODUCTS:
        if not mosaics.path(*PRODUCTS[name][1]).exists():
            continue
        out[name] = r = one(name, keep=True)
        r.pop("image")
        save[name] = r.pop("blocks")
        log(f"{name}: stars off Gaia by {r['theirs']['offset']} mas (theirs, {r['theirs']['stars']} stars, scatter {r['theirs']['scatter']}) and "
            f"{r['ours']['offset']} (ours, {r['ours']['stars']}, {r['ours']['scatter']}); star width {r['theirs']['fwhm']}\" vs {r['ours']['fwhm']}\"; "
            f"nebula: theirs = {r['brightness']['slope']} x ours {r['brightness']['offset_percent']:+} %, scatter {r['brightness']['scatter_percent']} %; steps: {r['seams']}")
    if (r := out.get("Heritage 2014 F657N")):
        r["east_north_arcsec"] = [round(float(v), 2) for v in np.array(grid.unrotate(*np.array(r["theirs"]["offset"]))) / 1e3]
        r["old_pointing_east_north_arcsec"] = old_pointing()
        log(f"the Heritage mosaic lies {r['east_north_arcsec']} arcsec east and north of Gaia; the telescope's own pointing, kept in the headers: {r['old_pointing_east_north_arcsec']}")
    (C.WORK / "compare.json").write_text(json.dumps(out, indent=1))
    np.savez_compressed(C.WORK / "compare_blocks.npz", **save)
    return out


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    run(lambda s: print(s, flush=True))
