"""Load calibrated Hubble exposures as `Frame`s: one detector, its bad pixels, and its map to the sky.

Every Frame carries surface brightness, not counts per pixel. A flat-fielded image gives the same value for the
same patch of sky wherever the (distorted) pixels are large or small, so dividing by one reference pixel area
per camera puts three cameras of three decades on the same footing:

    electrons (or data numbers) -> counts/s/arcsec^2 -> erg/s/cm^2/A/arcsec^2 with the header's PHOTFLAM

PHOTFLAM assumes a source with a smooth, flat spectrum. The ring shines in lines, so the same ring gives slightly
different values through each camera's version of a filter; lightcurves.py measures and removes that.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

import config as C

warnings.filterwarnings("ignore", category=FITSFixedWarning)
READ_NOISE = {"WFPC2": 5.2, "HRC": 4.7, "UVIS": 3.1}       # electrons
# Data-quality bits we reject: hot, warm, unstable, saturated, bad column ... (not the archive's own cosmic-ray flags)
BAD_BITS = {"WFPC2": 1 | 2 | 4 | 8 | 16 | 32 | 128 | 256,
            "HRC": 1 | 2 | 4 | 8 | 16 | 128 | 256 | 512,
            "UVIS": 1 | 2 | 4 | 8 | 16 | 32 | 128 | 256 | 512}


@dataclass
class Frame:
    epoch: str
    instrument: str                              # WFPC2, HRC or UVIS
    filter: str
    name: str
    chip: int
    data: np.ndarray                             # erg/s/cm^2/A/arcsec^2
    bad: np.ndarray
    wcs: WCS
    mjd: float                                   # middle of the exposure
    exptime: float
    var0: float                                  # variance of a pixel with no light (data units squared)
    gain: float                                  # data units per detected photo-electron
    pixscale: float                              # arcsec
    photflam: float = 0.0
    origin: tuple[float, float] = (0.0, 0.0)     # place of the first pixel on the full detector

    @property
    def id(self) -> str:
        return self.name

    @property
    def year(self) -> float:
        return C.year_of(C.day_of(self.mjd))

    def sigma(self, model: np.ndarray | None = None) -> np.ndarray:
        """1-sigma noise of each pixel, for the light in `model` (default: the data themselves)."""
        m = self.data if model is None else model
        return np.sqrt(self.var0 + self.gain * np.clip(m, 0, None))


class CutWCS:
    """The sky map of a whole chip, for a piece of it that starts at pixel (x0, y0)."""

    def __init__(self, w: WCS, x0: int, y0: int):
        self.w, self.x0, self.y0 = w, x0, y0
        self.wcs = w.wcs

    def all_pix2world(self, x, y, o):
        return self.w.all_pix2world(np.asarray(x) + self.x0, np.asarray(y) + self.y0, o)

    def all_world2pix(self, a, d, o, **k):
        x, y = self.w.all_world2pix(a, d, o, **k)
        return x - self.x0, y - self.y0

    def wcs_world2pix(self, a, d, o):
        x, y = self.w.wcs_world2pix(a, d, o)
        return x - self.x0, y - self.y0


def load(e: C.Exposure) -> Frame:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(e.path) as h:
            p = h[0].header
            s = h["SCI", e.chip]
            q = s.header
            d = h["DQ", e.chip].data.astype(np.int32)
            w = WCS(q, h, relax=True)
            x0, y0 = int(q.get("X0", 0)), int(q.get("Y0", 0))
            if "X0" in q:
                w = CutWCS(w, x0, y0)
            origin = (x0 - float(q.get("LTV1") or 0), y0 - float(q.get("LTV2") or 0))
            scale = float(q["IDCSCALE"])                 # the reference pixel size that PHOTFLAM refers to
            t = float(p["EXPTIME"])
            flam = float(q["PHOTFLAM"] if "PHOTFLAM" in q else p["PHOTFLAM"])
            el = float(p["ATODGAIN"]) if e.camera == "WFPC2" else 1.0      # electrons per data unit
            img = s.data.astype(np.float32) / t
            k = flam / scale**2                          # (counts/s/pixel) -> erg/s/cm^2/A/arcsec^2
            bad = (d & BAD_BITS[e.camera]) > 0
            if e.camera == "WFPC2":                      # the shadow of the pyramid mirror's edges, flagged row by row
                ex = int(np.argmax(bad[200:700].mean(0) < 0.5)) + 2
                ey = int(np.argmax(bad[:, 200:700].mean(1) < 0.5)) + 2
                bad[:ey, :] = bad[:, :ex] = bad[-2:, :] = bad[:, -2:] = True
            rn = READ_NOISE[e.camera]
            chip = int(q.get("CCDCHIP") or e.chip)
            return Frame(e.epoch, e.camera, e.filter, e.name, chip, img * k, bad | ~np.isfinite(img), w,
                         e.mjd, t, (rn / el / t * k) ** 2, k / (el * t), scale, flam, origin)
