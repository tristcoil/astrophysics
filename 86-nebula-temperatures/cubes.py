"""Read wavelength windows from the MUSE cubes of NGC 7009 as [spectrum, channel] arrays.

Fluxes are in units of 1e-20 erg/s/cm2 per Angstrom per 0.2" x 0.2" spaxel, wavelengths in air.
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.wcs import WCS  # noqa: E402

warnings.filterwarnings("ignore", category=fits.verify.VerifyWarning)


def block_mean(a: np.ndarray, n: int, power: int = 1) -> np.ndarray:
    """Mean over n x n blocks of the last two axes (NaN pixels ignored). ``power`` 2 is for
    variances: the variance of the mean of m pixels is their mean variance divided by m."""
    if n == 1:
        return a
    ny, nx = a.shape[-2] // n * n, a.shape[-1] // n * n
    b = a[..., :ny, :nx].reshape(a.shape[:-2] + (ny // n, n, nx // n, n))
    good = np.isfinite(b)
    m = good.sum(axis=(-3, -1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(m >= n * n / 2, np.where(good, b, 0).sum(axis=(-3, -1)) / m ** power,
                        np.nan)


class SaturnCube:
    """One of the NGC 7009 cubes, assembled from the windows cut out by the ESO archive."""

    def __init__(self, name: str, binning: int = 1):
        self.name, self.binning, self._star = name, binning, None
        self.folder = C.RAW_DIR / "ngc7009" / name
        self._files = []
        for lo, hi in C.NGC7009_WINDOWS[name]:
            path = self.folder / f"{lo}-{hi}.fits"
            if path.exists():
                with fits.open(path) as h:
                    hd = h["DATA"].header
                    first = 1 - int(round(hd["CRPIX3"]))         # plane number in the full cube
                    self._files.append((first, hd["NAXIS3"], path))
                    self.header = hd
        self._files.sort()
        hd = self.header
        self.wave0, self.dw = hd["CRVAL3"], hd["CD3_3"]
        self.shape = (hd["NAXIS2"] // binning, hd["NAXIS1"] // binning)
        self.wcs = WCS(hd).celestial
        with fits.open(self._files[0][2]) as h:
            self.exposure = h[0].header.get("EXPTIME", np.nan)

    def star(self) -> tuple[float, float]:
        """Position (x, y) of the central star in unbinned pixels, from continuum light.

        The sky coordinates in the headers of the four cubes disagree by up to 1", so the star
        itself serves as the origin. Its light is centred with a Gaussian weight that follows it.
        """
        if self._star is None:
            keep, self.binning, shape = self.binning, 1, self.shape
            self.shape = (self.header["NAXIS2"], self.header["NAXIS1"])
            _, data, _ = self.window(4850.0, 4853.0)
            image = self.map(data.mean(1))
            self.binning, self.shape = keep, shape
            x0, y0 = self.wcs.world_to_pixel_values(*C.NGC7009_CENTRE)
            y, x = np.mgrid[0:image.shape[0], 0:image.shape[1]]
            near = (np.hypot(x - x0, y - y0) < 12) & np.isfinite(image)
            peak = np.argmax(np.where(near, image, -np.inf))
            y0, x0 = np.unravel_index(peak, image.shape)
            ring = np.hypot(x - x0, y - y0)
            back = np.nanmedian(image[(ring > 6) & (ring < 9)])
            for _ in range(30):
                g = np.exp(-0.5 * ((x - x0) ** 2 + (y - y0) ** 2) / 2.0 ** 2)
                g = np.where(np.isfinite(image) & (np.hypot(x - x0, y - y0) < 7),
                             g * (image - back), 0.0)
                x0, y0 = x0 + 2 * ((g * (x - x0)).sum() / g.sum()), y0 + 2 * (
                    (g * (y - y0)).sum() / g.sum())
            self._star = (float(x0), float(y0))
        return self._star

    def offsets(self) -> tuple[np.ndarray, np.ndarray]:
        """Arcseconds east and north of the central star for every (binned) pixel."""
        ny, nx = self.shape
        b = self.binning
        y, x = np.mgrid[0:ny, 0:nx] * float(b) + (b - 1) / 2
        x0, y0 = self.star()
        cd = np.array([[self.header.get(f"CD{i}_{j}", 0.0) for j in (1, 2)] for i in (1, 2)])
        dx, dy = x - x0, y - y0
        return ((cd[0, 0] * dx + cd[0, 1] * dy) * 3600.0,
                (cd[1, 0] * dx + cd[1, 1] * dy) * 3600.0)

    def window(self, lo: float, hi: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Wavelengths, data and variance between two wavelengths, as [spectrum, channel]."""
        k0 = int(np.ceil((lo - self.wave0) / self.dw - 1e-6))
        k1 = int(np.floor((hi - self.wave0) / self.dw + 1e-6))
        planes, noise = {}, {}
        for first, n, path in self._files:
            a, b = max(k0, first), min(k1, first + n - 1)
            if a > b:
                continue
            with fits.open(path) as h:
                d = h["DATA"].section[a - first:b - first + 1].astype("f4")
                v = h["STAT"].section[a - first:b - first + 1].astype("f4")
            d, v = block_mean(d, self.binning), block_mean(v, self.binning, 2)
            for i, k in enumerate(range(a, b + 1)):
                planes[k], noise[k] = d[i], v[i]
        missing = [k for k in range(k0, k1 + 1) if k not in planes]
        if missing:
            raise KeyError(f"{self.name}: {lo}-{hi} A not on disk")
        order = range(k0, k1 + 1)
        wave = self.wave0 + self.dw * np.arange(k0, k1 + 1)
        return (wave, np.stack([planes[k].ravel() for k in order], 1),
                np.stack([noise[k].ravel() for k in order], 1))

    def map(self, values: np.ndarray) -> np.ndarray:
        return np.asarray(values).reshape(self.shape)
