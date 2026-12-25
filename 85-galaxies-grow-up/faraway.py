"""How a galaxy would look if it were farther away.

Distant galaxies look smoother, rounder and fainter than nearby ones partly because they
*are* different and partly because they are far away. To separate the two, real galaxies at
z = 1-1.5 are moved to higher redshift: the image is rescaled to the new angular size, the
blur of the first filter is exchanged for that of the filter that sees the same rest-frame
light at the new redshift, the light is dimmed, and the result is hidden in an empty spot of
the real mosaic of that filter. From there on it goes through the same code as everything
else.

Everything happens in Fourier space, where rescaling, un-blurring and blurring are just
multiplications. It is always safe to go this way round: JWST's blur grows with wavelength,
so the new image needs less detail than the old one contains.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: F401,E402  (one BLAS thread per process, before numpy)
import numpy as np  # noqa: E402
from scipy import ndimage as ndi  # noqa: E402

import measure as Me  # noqa: E402
import mosaics as M  # noqa: E402
import restframe as F  # noqa: E402
import sersic as S  # noqa: E402
import sizemass as Z  # noqa: E402

BIG = 176                        # half-size of the stamp the moved galaxy is painted on


def band_for(z: float, rest: float = F.REST_UM) -> str:
    """The filter closest to ``rest`` micron in the frame of a galaxy at redshift z."""
    return F.BANDS[int(np.abs(np.log(F.LAM / (rest * (1 + z)))).argmin())]


def flux_ratio(z1: float, z2: float) -> float:
    """f_nu(z2) / f_nu(z1) at the same rest-frame wavelength and luminosity."""
    d1, d2 = Z.COSMO.luminosity_distance([z1, z2]).value
    return (1 + z2) / (1 + z1) * (d1 / d2) ** 2


def zoom(z1: float, z2: float) -> float:
    """Angular size at z2 over angular size at z1."""
    a1, a2 = Z.kpc_per_arcsec([z1, z2])
    return float(a1 / a2)


def _transform(img: np.ndarray, freq: np.ndarray, step: float = 1.0) -> np.ndarray:
    """Fourier transform of an image (centre = origin) at the frequencies freq x freq
    (cycles per pixel of an image whose samples are ``step`` pixels apart)."""
    n = img.shape[0]
    x = (np.arange(n) - n // 2) * step
    e = np.exp(-2j * np.pi * np.outer(freq, x))
    return e @ img @ e.T


def move(img: np.ndarray, psf1: S.PSF, psf2: S.PSF, scale: float, flux: float, half: int = BIG) -> np.ndarray:
    """Rescale by ``scale``, exchange psf1 for psf2, multiply the total light by ``flux``.
    ``img`` must be sky-subtracted, free of neighbours and centred."""
    n = 2 * half + 1
    k = (np.arange(n) - half) / n
    old = scale * k                                                  # frequency in the old image
    i1 = _transform(img, old)
    p1 = _transform(psf1.image, old, 1 / psf1.over)
    p2 = _transform(psf2.image, k, 1 / psf2.over)
    kr = np.hypot(*np.meshgrid(old, old))
    # nothing is known beyond the old image's Nyquist frequency; fade out just before it
    edge = np.clip((0.5 - kr) / 0.06, 0, 1)
    ratio = p2 * p1.conj() / (np.abs(p1) ** 2 + 1e-5) * edge
    e = np.exp(2j * np.pi * np.outer(k, np.arange(n) - half))
    return flux * (e.T @ (i1 * ratio) @ e).real / n ** 2


def clean_stamp(fit: dict) -> np.ndarray:
    """The target alone: neighbours, holes and everything outside the galaxy are replaced by
    its own smooth model."""
    p = fit["stamp"]
    own = S.render(fit["params"][0], p["img"].shape, _psf(fit["band"]), m=S.fft_even(int(1.75 * p["img"].shape[0])))
    other = np.isin(p["labels"], [v for v in np.unique(p["labels"]) if v > 1])
    other = ndi.binary_dilation(other, iterations=2) & (p["labels"] != 1)
    hide = other | p["bad"]
    return np.where(hide, own, np.where(p["bad"], 0.0, p["img"]))


_PSF: dict = {}


def _psf(name: str) -> S.PSF:
    if name not in _PSF:
        import psf as P
        _PSF[name] = P.load(name)
    return _PSF[name]


def recentre(img: np.ndarray, x: float, y: float) -> np.ndarray:
    """Shift so that (x, y) falls on the central pixel (Fourier shift, no smoothing)."""
    c = img.shape[0] // 2
    ky, kx = np.fft.fftfreq(img.shape[0])[:, None], np.fft.fftfreq(img.shape[1])[None, :]
    ph = np.exp(-2j * np.pi * (kx * (c - x) + ky * (c - y)))
    return np.fft.ifft2(np.fft.fft2(img) * ph).real


def send(fit: dict, z1: float, z2: float, rng, cat, *, brighten: float = 1.0, band2: str | None = None,
         shrink: float = 1.0):
    """Move a measured galaxy (``measure(..., keep_images=True)`` output with a ``band``) from
    z1 to z2 and hide it in the mosaic of the matching filter.

    ``cat`` = (x, y, r) of all catalogued sources; ``brighten`` multiplies the luminosity
    (young galaxies are brighter per unit mass); ``shrink`` the physical size.
    Returns band, position and the 353-pixel stamp ready for measure.prepare()."""
    from simulate import _place
    band2 = band2 or band_for(z2)
    t = fit["params"][0]
    img = recentre(clean_stamp(fit), t[0], t[1])
    new = move(img, _psf(fit["band"]), _psf(band2), zoom(z1, z2) * shrink, flux_ratio(z1, z2) * brighten)
    mo = M.mosaic(band2)
    x, y = _place(rng, mo, *cat)
    x, y = float(round(x)), float(round(y))
    sky, _ = mo.cut(x, y, BIG)
    gain = Me.electrons_per_unit(band2)
    out = sky + new + rng.normal(0, 1, new.shape) * np.sqrt(np.maximum(new, 0) / gain)
    return band2, x, y, out, new
