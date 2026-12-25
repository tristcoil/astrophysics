"""Load calibrated exposures as `Frame`s: one detector chip, its bad pixels, and its map to the sky.

Every Frame carries surface brightness, not counts per pixel: a flat-fielded image already gives the
same value for the same patch of nebula wherever the (distorted) pixels are large or small, so dividing
by one reference pixel area per chip puts all chips, cameras and telescopes on the same footing.

HST:  electrons (or data numbers) -> counts/s/arcsec^2 -> erg/s/cm^2/A/arcsec^2 with the header's PHOTFLAM
JWST: MJy/sr already; converted to the same units with the filter's pivot wavelength
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning

import config as C

warnings.filterwarnings("ignore", category=FITSFixedWarning)
C_ANGSTROM = 2.99792458e18                       # speed of light, A/s
MJYSR_TO_CGS = 1e-17 / 4.254517e10               # 1 MJy/sr in erg/s/cm^2/Hz/arcsec^2
WFPC2_RN, WFC3_RN, IR_RN = 5.2, 3.1, 12.0        # read noise, electrons
WFPC2_BAD = 1 | 2 | 4 | 8 | 16 | 32 | 128 | 256  # data-quality bits we reject
UVIS_BAD = 1 | 2 | 4 | 8 | 16 | 32 | 128 | 256 | 512   # hot, unstable, bad column, saturated ... (not MAST's own CR flag 4096)
IR_BAD = 1 | 2 | 4 | 8 | 16 | 32 | 128 | 256 | 512


@dataclass
class Frame:
    epoch: str
    instrument: str
    filter: str
    name: str
    chip: int
    data: np.ndarray                             # erg/s/cm^2/A/arcsec^2
    bad: np.ndarray
    wcs: WCS
    year: float                                  # decimal year of mid-exposure
    exptime: float
    var0: float                                  # variance of a pixel with no light (data units squared)
    gain: float                                  # data units per detected photo-electron
    pixscale: float                              # arcsec
    photflam: float = 0.0

    @property
    def id(self) -> str:
        return f"{self.name}_{self.chip}"

    def sigma(self, model: np.ndarray | None = None) -> np.ndarray:
        """1-sigma noise of each pixel, for the light in `model` (default: the data themselves)."""
        m = self.data if model is None else model
        return np.sqrt(self.var0 + self.gain * np.clip(m, 0, None))


def decimal_year(mjd: float) -> float:
    return float(Time(mjd, format="mjd").jyear)


def _pixscale(w: WCS) -> float:
    return float(np.sqrt(abs(np.linalg.det(w.wcs.cd if w.wcs.has_cd() else w.pixel_scale_matrix)))) * 3600


def load_hst(e: C.Exposure) -> list[Frame]:
    out = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(e.path) as h:
            p = h[0].header
            year = decimal_year(0.5 * (p["EXPSTART"] + p["EXPEND"]))
            t = float(p["EXPTIME"])
            for c in e.chips:
                s = h["SCI", c]
                q = s.header
                d = h["DQ", c].data.astype(np.int32)
                w = WCS(q, h, relax=True)
                scale = _pixscale(w)
                flam = float(q.get("PHOTFLAM", p.get("PHOTFLAM")))
                if e.instrument == "WFPC2":      # data numbers, 7 electrons each
                    el, rn, bits = float(p["ATODGAIN"]), WFPC2_RN, WFPC2_BAD
                    img = s.data.astype(np.float32) / t
                elif e.instrument == "WFC3/UVIS":  # electrons
                    el, rn, bits = 1.0, WFC3_RN, UVIS_BAD
                    img = s.data.astype(np.float32) / t
                else:                            # WFC3/IR: electrons per second
                    el, rn, bits = 1.0, IR_RN, IR_BAD
                    img = s.data.astype(np.float32)
                k = flam / scale**2              # (counts/s/pixel) -> erg/s/cm^2/A/arcsec^2
                bad = (d & bits) > 0
                if e.instrument == "WFPC2":      # the shadow of the pyramid mirror's edges, flagged row by row
                    ex = int(np.argmax(bad[200:700].mean(0) < 0.5)) + 2
                    ey = int(np.argmax(bad[:, 200:700].mean(1) < 0.5)) + 2
                    bad[:ey, :] = bad[:, :ex] = bad[-2:, :] = bad[:, -2:] = True
                out.append(Frame(e.epoch, e.instrument, e.filter, e.name, c, img * k, bad | ~np.isfinite(img), w,
                                 year, t, (rn / el / t * k) ** 2, k / (el * t), scale, flam))
    return out


def load_jwst(e: C.Exposure) -> list[Frame]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(e.path) as h:
            p, q = h[0].header, h["SCI"].header
            img = h["SCI"].data.astype(np.float32)
            w = WCS(q, relax=True)
            wave = C.FILTER_INFO[e.filter]["wave"] * 1e4
            k = MJYSR_TO_CGS * C_ANGSTROM / wave**2        # MJy/sr -> erg/s/cm^2/A/arcsec^2
            dn = float(q["PHOTMJSR"])                      # MJy/sr per DN/s
            el = 2.05 if e.instrument == "NIRCam" and "long" not in e.name else 1.82 if e.instrument == "NIRCam" else 4.0
            t = float(p["EFFEXPTM"])
            scale = float(np.sqrt(q["PIXAR_A2"]))
            noise = 0.02 * dn * k                          # refined from the data themselves in combine.py
            bad = ~np.isfinite(img)
            if e.instrument == "MIRI":
                bad[280:320, 285:362] = True               # the slit of the spectrograph: a window on the sky, but no image
            return [Frame(e.epoch, e.instrument, e.filter, e.name, 1, img * k, bad, w,
                          decimal_year(float(p["EXPMID"])), t, noise**2, dn * k / (el * t), scale, dn * k * scale**2)]


def load(e: C.Exposure) -> list[Frame]:
    return load_jwst(e) if e.epoch == "2022" else load_hst(e)
