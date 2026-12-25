"""Reading NIRSpec 1-D spectra from the two reductions J8 uses, in one common form.

* JADES DR4 (MAST HLSP, v2.0): ``EXTRACT5PIX1D`` / ``EXTRACT3PIX1D`` /
  ``EXTRACTOPT1D`` tables, wavelength in micron, f_lambda in erg/s/cm^2/A.
  The 5-pixel box is the DR4 papers' default for line fluxes; the 3-pixel box
  has less noise for compact sources.
* DJA msaexp v4 (``*.spec.fits``): ``SPEC1D`` with wave (micron), flux and err
  in microJansky (optimal extraction with a fitted profile; path-loss corrected
  for a compact source).

Both come back as a ``Spectrum`` with f_nu in nJy, the unit of the photometry.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

C_ANGSTROM_S = 2.99792458e18     # speed of light in Angstrom/s


@dataclass
class Spectrum:
    wave_um: np.ndarray
    fnu_njy: np.ndarray
    err_njy: np.ndarray
    disperser: str               # "prism", "g140m", ...
    source: str                  # "JADES DR4" | "DJA v4"
    path: str
    meta: dict = field(default_factory=dict)

    def good(self) -> np.ndarray:
        return (np.isfinite(self.wave_um) & np.isfinite(self.fnu_njy)
                & np.isfinite(self.err_njy) & (self.err_njy > 0))

    def cleaned(self) -> "Spectrum":
        g = self.good()
        o = np.argsort(self.wave_um[g])
        return Spectrum(self.wave_um[g][o], self.fnu_njy[g][o], self.err_njy[g][o],
                        self.disperser, self.source, self.path, dict(self.meta))


def flam_to_fnu_njy(wave_um, flam_cgs_per_A):
    """f_nu [nJy] = f_lambda lambda^2 / c, with f_lambda in erg/s/cm^2/A."""
    lam_a = np.asarray(wave_um, float) * 1e4
    fnu_cgs = np.asarray(flam_cgs_per_A, float) * lam_a ** 2 / C_ANGSTROM_S
    return fnu_cgs * 1e32            # 1 nJy = 1e-32 erg/s/cm^2/Hz


def read_dr4(path: Path, extraction: str = "EXTRACT5PIX1D") -> Spectrum:
    from astropy.io import fits
    with fits.open(path) as f:
        d = f[extraction].data
        disp = f[0].header.get("GRATING", "").strip().lower()
        filt = f[0].header.get("FILTER", "").strip().lower()
        wave = np.asarray(d["WAVELENGTH"], float)
        fnu = flam_to_fnu_njy(wave, d["FLUX"])
        err = flam_to_fnu_njy(wave, d["FLUX_ERR"])
        meta = {"filter": filt, "extraction": extraction,
                "sourceid": f[extraction].header.get("SOURCEID", "")}
    return Spectrum(wave, fnu, np.abs(err), disp if disp != "prism" else "prism",
                    "JADES DR4", str(path), meta)


def read_dja(path: Path) -> Spectrum:
    from astropy.io import fits
    with fits.open(path) as f:
        d = f["SPEC1D"].data
        h = f["SPEC1D"].header
        wave = np.asarray(d["wave"], float)
        fnu = 1e3 * np.asarray(d["flux"], float)        # microJy -> nJy
        err = 1e3 * np.asarray(d["err"], float)
        grating = str(h.get("GRATING", "")).strip().lower()
        meta = {"filter": str(h.get("FILTER", "")).strip().lower(),
                "exptime": float(h.get("EXPTIME", np.nan) or np.nan),
                "msaexp": str(h.get("VERSION", ""))}
    name = Path(path).name
    disp = "prism" if "prism" in name else name.split("_")[1].split("-")[0]
    return Spectrum(wave, fnu, np.abs(err), disp if grating in ("", "prism") else grating,
                    "DJA v4", str(path), meta)


def read_any(path: Path) -> Spectrum:
    return read_dja(path) if str(path).endswith(".spec.fits") else read_dr4(path)


def rebin(spec: Spectrum, edges_um: np.ndarray) -> Spectrum:
    """Inverse-variance weighted rebinning onto wavelength bins (for plots)."""
    s = spec.cleaned()
    idx = np.digitize(s.wave_um, edges_um) - 1
    n = len(edges_um) - 1
    w = 1.0 / s.err_njy ** 2
    num = np.bincount(idx[(idx >= 0) & (idx < n)], (w * s.fnu_njy)[(idx >= 0) & (idx < n)], n)
    den = np.bincount(idx[(idx >= 0) & (idx < n)], w[(idx >= 0) & (idx < n)], n)
    with np.errstate(divide="ignore", invalid="ignore"):
        f = num / den
        e = 1.0 / np.sqrt(den)
    mid = 0.5 * (edges_um[1:] + edges_um[:-1])
    ok = den > 0
    return Spectrum(mid[ok], f[ok], e[ok], s.disperser, s.source, s.path, dict(s.meta))
