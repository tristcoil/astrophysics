"""Limb darkening: how much fainter a star's edge is than its centre, from model atmospheres.

We look deeper (hotter, brighter) into a star at the middle of its disc than at the edge.
Eclipses are sensitive to it, but not enough to fix it completely, so the tables give
priors and the light curves decide within them.

* Power-2 law I(mu) = 1 - c (1 - mu^alpha), written as h1 = I(1/2) and h2 = h1 - I(0):
  Maxted (2018) from 3-D STAGGER atmospheres, TESS band.
* Quadratic law: Claret (2017), ATLAS (warm stars) and PHOENIX (red dwarfs), TESS band.
"""

from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # before numpy: it sets one BLAS thread per process
import numpy as np
from scipy.interpolate import LinearNDInterpolator

from velocities import _tsv


@lru_cache(maxsize=None)
def _maxted():
    rows = _tsv(cfg.RAW_DIR / "vizier" / "maxted2018_table2.tsv")
    g = lambda c: np.array([float(r[c]) for r in rows])
    x = np.column_stack([g("Teff") / 250, g("logg") / 0.5, g("[Fe/H]")])
    return LinearNDInterpolator(x, np.column_stack([g("h1"), g("h2")]))


def power2(teff: float, logg: float, feh: float) -> tuple[float, float]:
    """(h1, h2) for the TESS band."""
    h1, h2 = _maxted()([[teff / 250, logg / 0.5, feh]])[0]
    return float(h1), float(h2)


@lru_cache(maxsize=None)
def _claret(which: str):
    if which == "atlas":
        rows = [r for r in _tsv(cfg.RAW_DIR / "vizier" / "claret2017_table25.tsv") if r["Mod"] == "A"]
        rows = [r for r in rows if 4000 <= float(r["Teff"]) <= 7000 and 3 <= float(r["logg"]) <= 5]
        x = np.array([[float(r["Teff"]) / 250, float(r["logg"]) / 0.5, float(r["Z"])] for r in rows])
    else:
        # two grids share this table: PC (PHOENIX-COND, 3000 K and up) and PD (DRIFT, cooler).
        # They overlap at 3000 K and disagree there, so take one of them.
        rows = [r for r in _tsv(cfg.RAW_DIR / "vizier" / "claret2017_tableab.tsv")
                if r["Type"].strip() == "q" and r["Mod"].strip() == "PC" and float(r["Teff"]) <= 4000]
        x = np.array([[float(r["Teff"]) / 100, float(r["logg"]) / 0.5] for r in rows])
    y = np.array([[float(r["aLSM"]), float(r["bLSM"])] for r in rows])
    return LinearNDInterpolator(x, y)


def quadratic(teff: float, logg: float, feh: float = 0.0) -> tuple[float, float]:
    """(u1, u2) for the TESS band, least-squares coefficients."""
    if teff > 4200:
        a, b = _claret("atlas")([[teff / 250, logg / 0.5, feh]])[0]
    else:
        a, b = _claret("phoenix")([[teff / 100, logg / 0.5]])[0]
    return float(a), float(b)


if __name__ == "__main__":
    print("AI Phe star 1 (6199 K, 4.002, -0.12): h1, h2 = %.3f %.3f;  u1, u2 = %.3f %.3f"
          % (*power2(6199, 4.002, -0.12), *quadratic(6199, 4.002, -0.12)))
    print("AI Phe star 2 (5094 K, 3.598, -0.12): h1, h2 = %.3f %.3f;  u1, u2 = %.3f %.3f"
          % (*power2(5094, 3.598, -0.12), *quadratic(5094, 3.598, -0.12)))
    print("CM Dra (3130 K, 5.0): u1, u2 = %.3f %.3f" % quadratic(3130, 5.0))
