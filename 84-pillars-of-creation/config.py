"""Paths, sky grid, epochs and filters shared by every module."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
RAW = DATA / "raw"            # exposures, as cut from the archive
WORK = DATA / "work"          # our own intermediate products
GAIA = DATA / "gaia"
OFFICIAL = DATA / "official"  # MAST's and the Heritage team's combined images: the answer key
RELEASED = DATA / "released"  # the published colour pictures
FILTERS = DATA / "filters"    # filter curves (SVO)
FIGURES = HERE / "figures"
MANIFEST = DATA / "manifest.json"
EXPOSURES = HERE / "exposures.csv"
RESULTS = HERE / "results.json"

# --- The common sky grid -------------------------------------------------------------------------
# Centred on the 1995 field and turned so that the pillars stand upright, as in the famous picture:
# "up" on every image here is position angle 317.7 deg (north-west) and "right" is position angle 227.7 deg
# (south-west). North is to the upper left, east to the lower left.
RA0, DEC0 = 274.7110, -13.8308     # deg (ICRS)
PA_UP = -42.3                      # position angle of the +y axis, deg east of north
SCALE = 0.04                       # arcsec per pixel (the WFC3/UVIS pixel)
NPIX = 4000                        # 4000 x 4000 pixels = 160" x 160"

# --- The target ----------------------------------------------------------------------------------
DISTANCE_PC = 1706.0               # Stoop et al. 2023 (Gaia EDR3, 137 members): 1706 +/- 7 pc
KMS_PER_MAS_YR_KPC = 4.740470463   # km/s for 1 mas/yr at 1 kpc

# What each filter mostly shows in this nebula. `wave` in micron.
FILTER_INFO = {
    "F502N": dict(wave=0.5012, shows="[O III] 5007: hot, doubly ionised oxygen"),
    "F547M": dict(wave=0.5483, shows="starlight between the lines"),
    "F656N": dict(wave=0.6564, shows="H-alpha: recombining hydrogen"),
    "F657N": dict(wave=0.6567, shows="H-alpha + both [N II] lines"),
    "F673N": dict(wave=0.6732, shows="[S II] 6717+6731: the ionisation front"),
    "F110W": dict(wave=1.153, shows="near-infrared starlight"),
    "F160W": dict(wave=1.537, shows="near-infrared starlight"),
    "F090W": dict(wave=0.902, shows="near-infrared starlight, [S III]"),
    "F187N": dict(wave=1.874, shows="Paschen-alpha: hydrogen, seen through dust"),
    "F200W": dict(wave=1.988, shows="starlight + Paschen-alpha"),
    "F335M": dict(wave=3.362, shows="3.3-micron PAH feature: UV-lit big molecules"),
    "F444W": dict(wave=4.402, shows="starlight, Brackett-alpha, warm dust"),
    "F470N": dict(wave=4.708, shows="H2 0-0 S(9) 4.69: shocked or UV-pumped molecular gas"),
    "F770W": dict(wave=7.64, shows="7.7-micron PAH feature"),
    "F1130W": dict(wave=11.31, shows="11.3-micron PAH feature"),
    "F1500W": dict(wave=15.06, shows="warm dust"),
}

HERITAGE = "https://archive.stsci.edu/pub/hlsp/heritage/m16/hlsp_heritage_hst_wfc3-uvis_m16_{f}_v1_drz.fits"
L3 = "jwst/public/jw02739/L3/t/"


@dataclass(frozen=True)
class Exposure:
    epoch: str
    instrument: str
    filter: str
    key: str
    chips: tuple[int, ...]
    date: str
    exptime: float

    @property
    def name(self) -> str:
        return self.key.rsplit("/", 1)[-1].rsplit("_", 1)[0]

    @property
    def path(self) -> Path:
        return RAW / self.instrument.replace("/", "-").lower() / self.key.rsplit("/", 1)[-1]


def exposures(epoch: str | None = None, filt: str | None = None) -> list[Exposure]:
    """The exposure list of exposures.csv, optionally for one epoch and/or filter."""
    out = []
    with open(EXPOSURES, newline="") as f:
        for r in csv.DictReader(f):
            chips = (1, 2, 3, 4) if r["chips"] == "all" else tuple(int(c) for c in r["chips"].split())
            e = Exposure(r["epoch"], r["instrument"], r["filter"], r["key"], chips, r["date"], float(r["exptime"]))
            if (epoch is None or e.epoch == epoch) and (filt is None or e.filter == filt):
                out.append(e)
    return out
