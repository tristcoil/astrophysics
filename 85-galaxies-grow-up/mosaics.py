"""The CEERS mosaics as memory-mapped arrays, with world coordinates and noise maps.

DJA serves gzipped FITS. Each band is unpacked once to a plain float32 ``.npy`` in
data/scratch/ (1.8 GB each; safe to delete, it is rebuilt from data/raw/).

Units are 10 nJy per 40-mas pixel, so AB magnitude = 28.9 - 2.5 log10(flux).
"""

from __future__ import annotations

import gzip
import json
import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.wcs import WCS  # noqa: E402

import config as C  # noqa: E402

BLOCK = 2880
MOSAIC_DIR = C.DATA_DIR / "scratch" / "mosaics"
ZEROPOINT = 28.9
PIXEL = 0.04                    # arcsec


def raw_path(band: str) -> Path:
    return C.RAW_DIR / "ceers" / C.ceers_mosaic_url(band).rsplit("/", 1)[1]


def available(band: str) -> bool:
    return raw_path(band).exists() or (MOSAIC_DIR / f"{band}.npy").exists()


def unpack(band: str) -> Path:
    """gz -> little-endian float32 .npy plus the FITS header as text."""
    out = MOSAIC_DIR / f"{band}.npy"
    if out.exists():
        return out
    MOSAIC_DIR.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".part.npy")
    with gzip.open(raw_path(band), "rb") as f:
        cards = b""
        while True:
            cards += f.read(BLOCK)
            if any(cards[i:i + 80].rstrip() == b"END" for i in range(0, len(cards), 80)):
                break
        hdr = fits.Header.fromstring(cards.decode("ascii"))
        nx, ny = hdr["NAXIS1"], hdr["NAXIS2"]
        if hdr["BITPIX"] != -32:
            raise RuntimeError(f"{band}: BITPIX {hdr['BITPIX']}")
        arr = np.lib.format.open_memmap(tmp, mode="w+", dtype="<f4", shape=(ny, nx))
        rows = 256
        for y in range(0, ny, rows):
            k = min(rows, ny - y)
            buf = f.read(4 * nx * k)
            if len(buf) != 4 * nx * k:
                raise RuntimeError(f"{band}: truncated at row {y}")
            arr[y:y + k] = np.frombuffer(buf, ">f4").reshape(k, nx)
        arr.flush()
        del arr
    (MOSAIC_DIR / f"{band}.hdr.txt").write_text(hdr.tostring(sep="\n"))
    tmp.replace(out)
    return out


class Mosaic:
    """One band: ``data`` (memory map), ``wcs`` and helpers to cut stamps."""

    def __init__(self, band: str):
        self.band = band
        self.data = np.load(unpack(band), mmap_mode="r")
        self.header = fits.Header.fromstring((MOSAIC_DIR / f"{band}.hdr.txt").read_text(), sep="\n")
        self.wcs = WCS(self.header)

    def xy(self, ra, dec):
        """0-based pixel coordinates."""
        return self.wcs.all_world2pix(np.asarray(ra, float), np.asarray(dec, float), 0)

    def cut(self, x: float, y: float, half: int):
        """(2 half + 1)^2 stamp centred on the pixel nearest (x, y); NaN off the image.
        Returns the stamp and the target position inside it."""
        ix, iy = int(round(float(x))), int(round(float(y)))
        size = 2 * half + 1
        out = np.full((size, size), np.nan, np.float64)
        ny, nx = self.data.shape
        y0, y1 = max(iy - half, 0), min(iy + half + 1, ny)
        x0, x1 = max(ix - half, 0), min(ix + half + 1, nx)
        if y1 > y0 and x1 > x0:
            out[y0 - iy + half:y1 - iy + half, x0 - ix + half:x1 - ix + half] = \
                self.data[y0:y1, x0:x1]
        out[out == 0.0] = np.nan                       # grizli writes 0 where nothing was seen
        return out, (float(x) - ix + half, float(y) - iy + half)


@lru_cache(maxsize=8)
def mosaic(band: str) -> Mosaic:
    return Mosaic(band)


def sky_pa(theta: float, wcs: WCS, x: float, y: float) -> float:
    """Position angle on the sky (degrees east of north) of a direction ``theta``
    (radians, from +x towards +y) at pixel (x, y)."""
    r0, d0 = wcs.all_pix2world(x, y, 0)
    r1, d1 = wcs.all_pix2world(x + np.cos(theta), y + np.sin(theta), 0)
    east = (r1 - r0) * np.cos(np.radians(d0))
    return float(np.degrees(np.arctan2(east, d1 - d0)) % 180.0)


def robust_sigma(v: np.ndarray) -> float:
    v = v[np.isfinite(v)]
    return float(1.4826 * np.median(np.abs(v - np.median(v)))) if v.size else float("nan")


if __name__ == "__main__":
    for b in sys.argv[1:] or C.CEERS_BANDS:
        if available(b):
            m = Mosaic(b)
            print(b, m.data.shape, json.dumps({k: m.header.get(k) for k in
                  ("PHOTFNU", "PHOTFLAM", "PHOTPLAM", "EXPTIME", "ZP", "OPHOTFNU")}))
