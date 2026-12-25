"""Hubble's first pictures of the ring: the Faint Object Camera, 1990-1994.

Until December 1993 Hubble's main mirror had the wrong shape, and every star came with a wide halo. The images are
usable all the same: each one contains Star 2, which shows what a point looks like, and that shape goes into the fit
(ringfit.py). The camera's scale we take from the images themselves: the stars in them have positions from Gaia,
wound back to 1990-94. That matters: the archive's headers of 1993 and 1994 give scales 5% and 3% too small, and the
ring would come out too small by as much.
"""

from __future__ import annotations

import csv
import warnings
from dataclasses import dataclass

import numpy as np
from astropy.io import fits
from scipy import ndimage as ndi

import config as C
import stars
from gaia import GaiaStars


@dataclass
class FocImage:
    name: str
    filter: str
    mjd: float
    exptime: float
    data: np.ndarray                 # counts
    bad: np.ndarray
    cd: np.ndarray                   # header's matrix, deg per pixel
    crpix: np.ndarray
    crval: np.ndarray

    @property
    def day(self) -> float:
        return C.day_of(self.mjd)

    @property
    def year(self) -> float:
        return C.year_of(self.day)


def load() -> list[FocImage]:
    out = []
    with open(C.HERE / "foc_images.csv", newline="") as f:
        for r in csv.DictReader(f):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                with fits.open(C.RAW / "foc" / f"{r['name']}_c1f.fits") as h:
                    q, d = h[0].header, h[0].data.squeeze().astype(float)
            edge = ndi.binary_dilation(ndi.uniform_filter((d <= 0).astype(float), 9) > 0.95, iterations=6)
            out.append(FocImage(r["name"], r["filter"], 0.5 * (q["EXPSTART"] + q["EXPEND"]), float(q["EXPTIME"]), d, edge,
                                np.array([[q["CD1_1"], q["CD1_2"]], [q["CD2_1"], q["CD2_2"]]]),
                                np.array([q["CRPIX1"], q["CRPIX2"]]) - 1, np.array([q["CRVAL1"], q["CRVAL2"]])))
    return out


@dataclass
class Plate:
    """East, north (arcsec, from the grid's centre) -> pixel: p = p0 + A (e, n)."""
    A: np.ndarray
    p0: np.ndarray
    scale: float                     # arcsec per pixel
    e_scale: float
    n: int
    rms_mas: float
    stars: list

    def pixel(self, e, n):
        return self.p0[0] + self.A[0, 0] * e + self.A[0, 1] * n, self.p0[1] + self.A[1, 0] * e + self.A[1, 1] * n


def solve_plate(im: FocImage, g: GaiaStars, e_true: np.ndarray, n_true: np.ndarray, gmax: float = 20.0) -> Plate:
    """Match the image to Gaia. The brightest thing in view is Star 2 or, when that is cut off, Star 3: try both."""
    s2 = int(np.argmin(np.hypot(e_true + 1.90, n_true - 2.17)))
    s3 = int(np.argmin(np.hypot(e_true - 1.48, n_true + 0.78)))
    for turns in (np.arange(-8, 8.01, 0.25), np.arange(-180, 180, 0.5)):          # near the header's roll angle, then anywhere
        both = [p for p in (_solve(im, g, e_true, n_true, s, gmax, turns) for s in (s2, s3)) if p is not None]
        if both:
            return max(both, key=lambda p: (p.n >= 2 and p.rms_mas < 40, p.n, -p.rms_mas))
    raise ValueError(f"{im.name}: no match with Gaia")


def _solve(im: FocImage, g: GaiaStars, e_true, n_true, anchor: int, gmax: float, turns: np.ndarray) -> Plate | None:
    A = np.linalg.inv(im.cd) / 3600                                    # arcsec east/north -> pixels, from the header
    sm = ndi.gaussian_filter(np.where(im.bad, 0, im.data), 2.0)
    y0, x0 = np.unravel_index(np.argmax(sm), sm.shape)
    # The header's roll angle can be off by a degree or two and its scale by 5%: turn and stretch the star chart until
    # the brightest stars land on light.
    top = np.where((g.g < 19.3) & (np.hypot(e_true, n_true) > 1.2) & (np.hypot(e_true, n_true) < 12))[0]
    en = np.stack([e_true[top] - e_true[anchor], n_true[top] - n_true[anchor]])
    light = np.log1p(np.clip(sm - np.median(sm[~im.bad]), 0, None))
    best = (-1.0, A)
    for turn in np.radians(turns):
        for stretch in np.arange(0.94, 1.041, 0.01):
            B = np.array([[np.cos(turn), -np.sin(turn)], [np.sin(turn), np.cos(turn)]]) @ A * stretch
            q = B @ en + np.array([[x0], [y0]])
            v = ndi.map_coordinates(light, [q[1], q[0]], order=1, cval=0).sum()
            if v > best[0]:
                best = (v, B)
    A = best[1]
    p0 = np.array([x0, y0], float) - A @ np.array([e_true[anchor], n_true[anchor]])
    sig = np.sqrt(np.maximum(ndi.uniform_filter(im.data, 7), 0.3) + 0.2)
    use = np.where((g.g < gmax) & (np.hypot(e_true, n_true) > 1.2))[0]      # not the ring, which is in Gaia's list too
    ny, nx = im.data.shape
    flip = np.linalg.det(A) < 0                                        # the sky is mirrored in the pixel frame, or not
    out = None
    for it in range(8):
        X, Y = p0[0] + A[0] @ np.stack([e_true[use], n_true[use]]), p0[1] + A[1] @ np.stack([e_true[use], n_true[use]])
        near = (X > 12) & (X < nx - 13) & (Y > 12) & (Y < ny - 13)
        i = use[near]
        if len(i) < 2:
            return out
        with np.errstate(all="ignore"):
            r = stars.fit(im.data, sig, im.bad, X[near], Y[near], 1.6, half=5 if it > 1 else 9, free_width=True)
        far = np.hypot(X[near] - p0[0], Y[near] - p0[1])                 # pixels from the supernova
        reach = (14.0, 8.0, 3.0)[min(it, 2)] + 0.015 * far
        ok = r["ok"] & (r["flux"] > 8 * r["e_flux"]) & (np.hypot(r["x"] - X[near], r["y"] - Y[near]) < reach) & (r["width"] < 3.6)
        i = i[ok]
        if len(i) < 2:
            return out
        # the archive's distortion map leaves errors that grow outward, to 2-3 pixels at the edge: near stars weigh most
        x, y, w = r["x"][ok], r["y"][ok], 1 / np.hypot(np.hypot(r["ex"], r["ey"])[ok], 0.1 + 0.006 * far[ok])
        e, n = e_true[i], n_true[i]
        o, z = np.ones(len(i)), np.zeros(len(i))
        M = np.concatenate([np.stack([o, z, e, n], 1), np.stack([z, o, -n, e], 1) if flip else np.stack([z, o, n, -e], 1)])
        ww = np.r_[w, w]
        c, *_ = np.linalg.lstsq(M * ww[:, None], np.r_[x, y] * ww, rcond=None)
        A = np.array([[c[2], c[3]], [c[3], -c[2]]]) if flip else np.array([[c[2], c[3]], [-c[3], c[2]]])
        p0 = c[:2]
        d = np.r_[x, y] - M @ c
        scale = 1 / np.hypot(c[2], c[3])
        dof = 2 * len(i) - 4
        cov = np.linalg.inv((M * ww[:, None]).T @ (M * ww[:, None])) * max(float(((d * ww) ** 2).sum()) / max(dof, 1), 1.0)
        out = Plate(A, p0, scale, float(scale * np.sqrt(cov[2, 2]) * scale), len(i), float(np.sqrt((d**2).sum() / max(dof, 1))) * scale * 1e3,
                    [(int(a), float(b), float(v)) for a, b, v in zip(i, x, y)])
    return out


# --- What a star looks like, and the ring ------------------------------------------------------------
HALF = 70                                    # half size of the star image, pixels


def star_shape(images: list[FocImage], plates: list[Plate], star: int, others: list[int], half: int = HALF) -> np.ndarray:
    """The camera's image of a point: Star 2, averaged over all images that show it well away from the edge.

    The aberration is fixed to the telescope, not to the sky, so images taken at different roll angles can be averaged
    in the camera's own pixels.
    """
    stack = []
    for im, p in zip(images, plates):
        q = {i: (x, y) for i, x, y in p.stars}
        if star not in q:
            continue
        x, y = q[star]
        ny, nx = im.data.shape
        if min(x, y, nx - 1 - x, ny - 1 - y) < half + 8:
            continue
        yy, xx = np.mgrid[-half:half + 1, -half:half + 1].astype(float)
        cut = ndi.map_coordinates(im.data, [y + yy, x + xx], order=3, mode="nearest")
        hide = np.zeros(cut.shape, bool)
        for i in others:                     # leave out neighbours
            if i in q and i != star:
                hide |= np.hypot(xx - q[i][0] + x, yy - q[i][1] + y) < 14
        ring = np.hypot(xx, yy) > half - 4
        cut = cut - np.median(cut[ring & ~hide])
        cut[hide] = np.nan
        stack.append(cut / np.nansum(cut))
    out = np.nanmean(stack, 0) if len(stack) > 1 else np.nan_to_num(stack[0])
    r = np.hypot(*np.mgrid[-half:half + 1, -half:half + 1])
    out = np.nan_to_num(out) * np.clip((half - r) / 6, 0, 1)
    return np.clip(out, 0, None) / np.clip(out, 0, None).sum()
