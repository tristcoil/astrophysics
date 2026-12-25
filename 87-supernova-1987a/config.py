"""Paths, sky grid, dates, apertures and the exposure list, shared by every module."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
RAW = DATA / "raw"            # Hubble exposures, as cut from the archive
WORK = DATA / "work"          # our own intermediate products
GAIA = DATA / "gaia"
IUE = DATA / "iue"
CHANDRA = DATA / "chandra"
JWST = DATA / "jwst"
ESO = DATA / "eso"
FILTERS = DATA / "filters"
FIGURES = HERE / "figures"
MANIFEST = DATA / "manifest.json"
EXPOSURES = HERE / "exposures.csv"
RESULTS = HERE / "results.json"

# --- The explosion -------------------------------------------------------------------------------
# The neutrino burst (project C7): 1987 February 23, 07:35:35 UT. Every "day N" below counts from it.
MJD0 = 46849.31638
DISTANCE_KPC = 49.59               # LMC, eclipsing binaries: 49.59 +/- 0.09 +/- 0.54 kpc (Pietrzynski et al. 2019)
KPC_CM = 3.0856775814913673e21
C_KMS = 299792.458
AU_KM = 149597870.7
DAY_S = 86400.0
LIGHT_DAY_CM = C_KMS * 1e5 * DAY_S
V_SYSTEM = 287.0                   # km/s, heliocentric velocity of the ring (Groningsson et al. 2008)

# --- Webb's spectral cubes ------------------------------------------------------------------------
# Three epochs of the two spectrographs. The windows (micron) hold a line, its Doppler range and some continuum.
_NIR = [(4.44, 4.62), (4.02, 4.21)]            # [Ar VI] 4.529 and [Mg IV] 4.487; Br-alpha 4.052 and [Ca V] 4.159
_MIR = [(6.90, 7.08)]                          # [Ar II] 6.985
_MIR2 = [(10.40, 10.62)]                       # [S IV] 10.511
CUBES = {
    "nirspec_2022": ("jwst/public/jw01232/L3/t/o003/jw01232-o003_t001_nirspec_g395m-f290lp_s3d.fits", _NIR),
    "nirspec_2024": ("jwst/public/jw03131/L3/t/o003/jw03131-o003_t001_nirspec_g395h-f290lp_s3d.fits", _NIR),
    "nirspec_2025": ("jwst/public/jw07806/L3/t/o004/jw07806-o004_t003_nirspec_g395h-f290lp_s3d.fits", _NIR),
    "nirspec_2025m": ("jwst/public/jw07806/L3/t/o005/jw07806-o005_t003_nirspec_g395m-f290lp_s3d.fits", _NIR),
    "miri_2022": ("jwst/public/jw01232/L3/t/o002/jw01232-o002_t001_miri_ch1-long_s3d.fits", _MIR),
    "miri_2023": ("jwst/public/jw02763/L3/t/o002/jw02763-o002_t001_miri_ch1-long_s3d.fits", _MIR),
    "miri_2025": ("jwst/public/jw07806/L3/t/o001/jw07806-o001_t001_miri_ch1-long_s3d.fits", _MIR),
    "miri2_2022": ("jwst/public/jw01232/L3/t/o002/jw01232-o002_t001_miri_ch2-long_s3d.fits", _MIR2),
    "miri2_2023": ("jwst/public/jw02763/L3/t/o002/jw02763-o002_t001_miri_ch2-long_s3d.fits", _MIR2),
    "miri2_2025": ("jwst/public/jw07806/L3/t/o001/jw07806-o001_t001_miri_ch2-long_s3d.fits", _MIR2),
}

# The same cubes at all wavelengths, but only the 3.4 arcsec around the supernova: to see what appeared in the southwest.
_BANDS = ["ch1-short", "ch1-medium", "ch1-long", "ch2-short", "ch2-medium", "ch2-long", "ch3-short", "ch3-medium", "ch3-long", "ch4-short", "ch4-medium", "ch4-long"]
SCANS = {
    "scan_g140h_2024": "jwst/public/jw03131/L3/t/o001/jw03131-o001_t001_nirspec_g140h-f100lp_s3d.fits",
    "scan_g235h_2024": "jwst/public/jw03131/L3/t/o002/jw03131-o002_t001_nirspec_g235h-f170lp_s3d.fits",
    "scan_g395h_2024": "jwst/public/jw03131/L3/t/o003/jw03131-o003_t001_nirspec_g395h-f290lp_s3d.fits",
    "scan_g140h_2025": "jwst/public/jw07806/L3/t/o003/jw07806-o003_t003_nirspec_g140h-f100lp_s3d.fits",
    "scan_g235h_2025": "jwst/public/jw07806/L3/t/o004/jw07806-o004_t003_nirspec_g235h-f170lp_s3d.fits",
    "scan_g395h_2025": "jwst/public/jw07806/L3/t/o004/jw07806-o004_t003_nirspec_g395h-f290lp_s3d.fits",
    **{f"scan_{b.replace('-', '')}_2023": f"jwst/public/jw02763/L3/t/o002/jw02763-o002_t001_miri_{b}_s3d.fits" for b in _BANDS},
    **{f"scan_{b.replace('-', '')}_2025": f"jwst/public/jw07806/L3/t/o001/jw07806-o001_t001_miri_{b}_s3d.fits" for b in _BANDS},
}

# --- Spectra from the Very Large Telescope ---------------------------------------------------------
# UVES: one slit across the ring, fine detail in wavelength (list: uves_spectra.csv). MUSE: a cube in visible light from
# spring 2023, sharpened by adaptive optics; the archive cuts out a circle on the sky and a stretch of wavelengths.
ESO_FILE = "https://dataportal.eso.org/dataPortal/file/"
ESO_SODA = "https://dataportal.eso.org/dataPortal/soda/sync"
MUSE = "ADP.2023-09-26T14:49:58.774"
MUSE_BANDS = {"blue": (4780, 5130), "red": (6230, 6900)}      # Angstrom, in air
MUSE_PLACE = (83.865194, -69.269841)       # where the supernova stands by the cube's own coordinates, which are 1.8 arcsec off
MUSE_RADIUS = 1.8                  # arcsec

# --- The common sky grid -------------------------------------------------------------------------
# North up, east left, centred on the hotspots' ellipse measured by Alp et al. (2018). The grid travels with
# the Large Magellanic Cloud (mean proper motion of its Gaia stars around the supernova), so nothing in the
# movie drifts just because the whole galaxy does. Coordinates are ICRS positions at 2016.0.
RA0, DEC0 = 83.8666146, -69.2697519
EPOCH0 = 2016.0
SCALE = 0.02                       # arcsec per pixel
NPIX = 1000                        # 1000 x 1000 pixels = 20" x 20"


def day_of(mjd: float) -> float:
    return mjd - MJD0


def year_of(day: float) -> float:
    """Decimal (Julian) year of a day after the explosion."""
    return 2000.0 + (day + MJD0 - 51544.5) / 365.25


def kms_per_mas_day(distance_kpc: float = DISTANCE_KPC) -> float:
    """km/s for a motion of 1 mas per day across the line of sight."""
    return distance_kpc * 1e3 * 1e-3 * AU_KM / DAY_S


@dataclass(frozen=True)
class Exposure:
    epoch: str                     # date of the visit, e.g. 2006-12-06
    camera: str                    # WFPC2, HRC or UVIS
    filter: str                    # as on the filter wheel, e.g. F625W
    band: str                      # B, R, O (= [O III] 5007), H (= H-alpha + [N II]) or V
    key: str                       # path in the archive's public bucket
    chip: int                      # which SCI extension holds the supernova
    mjd: float                     # middle of the exposure
    exptime: float

    @property
    def name(self) -> str:
        return self.key.rsplit("/", 1)[-1].rsplit("_", 1)[0]

    @property
    def path(self) -> Path:
        return RAW / self.camera.lower() / self.key.rsplit("/", 1)[-1]

    @property
    def day(self) -> float:
        return day_of(self.mjd)


def exposures(epoch: str | None = None, band: str | None = None) -> list[Exposure]:
    """The exposure list of exposures.csv, optionally for one visit and/or band."""
    out = []
    with open(EXPOSURES, newline="") as f:
        for r in csv.DictReader(f):
            e = Exposure(r["epoch"], r["camera"], r["filter"], r["band"], r["key"], int(r["chip"]), float(r["mjd"]), float(r["exptime"]))
            if (epoch is None or e.epoch == epoch) and (band is None or e.band == band):
                out.append(e)
    return out
