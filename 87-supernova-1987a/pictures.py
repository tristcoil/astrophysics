"""Colour pictures of the ring, all visits on one scale.

Red light goes into the red channel, blue light into the blue one, their mean into green. Every picture has its sky
removed, its camera's response evened out (lightcurves.py) and the same sharpness; the same brightness gets the same
colour in every frame. The scale is compressed (asinh), so that the faint debris and the bright ring both show.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy import ndimage as ndi

import beads
import combine as M
import config as C
import lightcurves
import mosaics
import necklace as N
import photometry as P

HALF = 1.30                                     # arcsec: half side of the pictures
TOP = {"R": 6.2e-15, "B": 5.6e-15}              # erg/s/cm^2/A/arcsec^2, without dust dimming: white
SOFT = 0.045                                    # part of TOP at which the scale turns from straight to compressed


@lru_cache(maxsize=4)
def factors(band: str) -> dict[str, float]:
    """Camera factor (and dust correction) of every visit of a band."""
    s = lightcurves.series(band, "ring")
    key = {round(v["day"], 2): k for k, v in mosaics.info().items() if k.endswith("_" + band)}
    f = s["flux"] / (s["raw"] / s["red"]) * P.deredden(dict(B="F438W", R="F625W", O="F502N")[band])
    return {key[round(d, 2)]: float(x) for d, x in zip(s["day"], f)}


@lru_cache(maxsize=200)
def frame(key: str, sharp: bool = False) -> np.ndarray:
    """One visit in one band around the centre: surface brightness on the common scale."""
    v = mosaics.info()[key]
    img = M.load(key[:10], key[-1])
    half = int(round(HALF / C.SCALE)) + 6
    d, o = N.filled(img, half + 20)
    d = d - P.background(img)[0]
    if v["camera"] == "HRC" and not sharp:
        d = ndi.gaussian_filter(d, beads.HRC_BLUR / C.SCALE)
    c = int(round(N.grid.MID)) - o
    return (d[c - half + 6:c + half - 5, c - half + 6:c + half - 5] * factors(key[-1])[key]).astype(np.float32)


def keys(band: str) -> list[str]:
    return [k for k in mosaics.info() if k.endswith("_" + band)]


def at(band: str, day: float) -> np.ndarray:
    """The picture on any day: a blend of the two visits on either side."""
    ks = keys(band)
    d = np.array([mosaics.info()[k]["day"] for k in ks])
    j = int(np.clip(np.searchsorted(d, day), 1, len(ks) - 1))
    w = float(np.clip((day - d[j - 1]) / (d[j] - d[j - 1]), 0, 1))
    return (1 - w) * frame(ks[j - 1]) + w * frame(ks[j])


def level(x: np.ndarray, top: float) -> np.ndarray:
    return np.clip(np.arcsinh(np.clip(x, 0, None) / top / SOFT) / np.arcsinh(1 / SOFT), 0, 1)


def colour(red: np.ndarray, blue: np.ndarray) -> np.ndarray:
    """-> (y, x, 3) in 0..1, north up."""
    r, b = level(red, TOP["R"]), level(blue, TOP["B"])
    return np.stack([r, 0.55 * np.minimum(r, b) + 0.45 * 0.5 * (r + b), b], -1)


def on(day: float) -> np.ndarray:
    return colour(at("R", day), at("B", day))
