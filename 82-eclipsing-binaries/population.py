"""Gaia's eclipsing-binary candidates: where they are and how long their orbits take.

The Gaia archive counted them for us (``fetch_data.gaia_queries``): stars per patch of sky and
per interval of period, for DR3 (June 2022) and DR4 (December 2026). No star list is needed.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # before numpy: it sets one BLAS thread per process
import numpy as np


NSIDE = 2 ** cfg.HPX_LEVEL
RELEASES = ("dr3", "dr4")


def _rows(name: str) -> list[dict]:
    with open(cfg.RAW_DIR / "gaia" / name) as f:
        return list(csv.DictReader(f))


def total(rel: str) -> int:
    return int(_rows(f"eb_total_{rel}.csv")[0]["n"])


def sky(rel: str) -> np.ndarray:
    """Candidates per HEALPix pixel (nested, equatorial)."""
    m = np.zeros(12 * NSIDE ** 2)
    for r in _rows(f"eb_sky_{rel}.csv"):
        m[int(r["hpx"])] = int(r["n"])
    return m


def periods(rel: str) -> tuple[np.ndarray, np.ndarray]:
    """Left edges of the bins in log10(days), 0.02 wide, and the counts."""
    a = np.array([[int(r["bin"]), int(r["n"])] for r in _rows(f"eb_period_{rel}.csv")])
    lo, hi = a[:, 0].min(), a[:, 0].max()
    n = np.zeros(hi - lo + 1)
    n[a[:, 0] - lo] = a[:, 1]
    return np.arange(lo, hi + 1) / 50.0, n


def share(rel: str, lo: float, hi: float) -> float:
    e, n = periods(rel)
    p = 10 ** (e + 0.01)
    return float(n[(p >= lo) & (p < hi)].sum() / n.sum())


def galactic_image(m: np.ndarray, nx: int = 1600) -> np.ndarray:
    """The map in Galactic coordinates on a Mollweide grid (rows from south to north, longitude
    growing to the left, Galactic centre in the middle), counts per square degree; nan outside."""
    import healpy as hp
    from astropy import units as u
    from astropy.coordinates import SkyCoord

    ny = nx // 2
    x = np.linspace(-2, 2, nx) * np.sqrt(2)
    y = np.linspace(-1, 1, ny) * np.sqrt(2)
    X, Y = np.meshgrid(x, y)
    th = np.arcsin(np.clip(Y / np.sqrt(2), -1, 1))
    inside = (X / (2 * np.sqrt(2))) ** 2 + (Y / np.sqrt(2)) ** 2 < 1
    b = np.arcsin(np.clip((2 * th + np.sin(2 * th)) / np.pi, -1, 1))
    lon = -np.pi * X / (2 * np.sqrt(2) * np.maximum(np.cos(th), 1e-9))
    out = np.full(X.shape, np.nan)
    c = SkyCoord(l=(np.degrees(lon[inside]) % 360) * u.deg, b=np.degrees(b[inside]) * u.deg,
                 frame="galactic").icrs
    ip = hp.ang2pix(NSIDE, c.ra.deg, c.dec.deg, nest=True, lonlat=True)
    out[inside] = m[ip] / hp.nside2pixarea(NSIDE, degrees=True)
    return out


def galactic_profile(m: np.ndarray, width: float = 5.0) -> tuple[np.ndarray, np.ndarray]:
    """Mean number per square degree in bands of Galactic latitude."""
    import healpy as hp
    from astropy import units as u
    from astropy.coordinates import SkyCoord

    ra, dec = hp.pix2ang(NSIDE, np.arange(m.size), nest=True, lonlat=True)
    b = SkyCoord(ra * u.deg, dec * u.deg).galactic.b.deg
    e = np.arange(-90, 90 + width, width)
    k = np.digitize(b, e) - 1
    area = hp.nside2pixarea(NSIDE, degrees=True)
    return 0.5 * (e[1:] + e[:-1]), np.array([m[k == i].mean() / area for i in range(e.size - 1)])


def own_targets() -> dict:
    """What Gaia's table says about the two binaries we fitted."""
    out = {}
    for rel in RELEASES:
        for r in _rows(f"targets_eb_{rel}.csv"):
            name = next(k for k, s in cfg.SYSTEMS.items() if str(s["gaia"]) == r["source_id"])
            out[f"{name} {rel}"] = 1 / float(r["frequency"])
    return out


def summary() -> dict:
    out = {"targets": own_targets()}
    for rel in RELEASES:
        e, n = periods(rel)
        b, d = galactic_profile(sky(rel))
        out[rel] = dict(n=total(rel), counted_on_sky=int(sky(rel).sum()), counted_periods=int(n.sum()),
                        peak_period=float(10 ** (e[np.argmax(n)] + 0.01)), below_half_day=share(rel, 0, 0.5),
                        below_1=share(rel, 0, 1), from_1_to_10=share(rel, 1, 10), above_10=share(rel, 10, 1e4),
                        above_100=share(rel, 100, 1e4),
                        within_10deg=float(np.average(np.abs(b) < 10, weights=d * np.cos(np.radians(b)))))
    return out


if __name__ == "__main__":
    import json
    print(json.dumps(summary(), indent=1))
