"""Tell cosmic rays from sky by comparing exposures of the same field.

A cosmic ray is a charged particle that dumps electrons in a few pixels during one exposure. All exposures of a visit are
combined into a picture of the sky without them (combine.py); that picture is projected back onto each detector, and
the pixels that stand out from it are flagged.
"""

from __future__ import annotations

import numpy as np
from scipy import ndimage as ndi

import exposures as E

BOX = ndi.generate_binary_structure(2, 2)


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
