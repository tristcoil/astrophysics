"""TESS light curves: reading the SPOC files and cutting windows around the eclipses.

Which flux? The SPOC files hold two light curves. ``SAP_FLUX`` is the sum of the
pixels in the aperture minus the sky background; ``PDCSAP_FLUX`` has trends
shared by many stars removed. For AI Phe the "cleaned" version is much the worse
one: the trend removal is thrown off by eclipses 20-43% deep and leaves waves of
up to 3%. We use SAP_FLUX and let a low-order polynomial per
eclipse take up what is left. ``PDCSAP_FLUX`` serves as a cross-check.

Only cadences with QUALITY = 0 are used.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # before numpy: it sets one BLAS thread per process
import numpy as np
from astropy.io import fits



@dataclass
class Sector:
    sector: int
    t: np.ndarray            # BJD_TDB - 2457000, middle of the exposure
    sap: np.ndarray          # e-/s
    pdc: np.ndarray
    bkg: np.ndarray          # background removed by SPOC, e-/s in the aperture
    err: np.ndarray
    quality: np.ndarray
    header: dict = field(default_factory=dict)


def load(name: str) -> list[Sector]:
    """All sectors of one system, in time order; only finite, unflagged cadences."""
    slug = name.lower().replace(" ", "_")
    out = []
    for obs in cfg.TESS_OBS[name]:
        with fits.open(cfg.RAW_DIR / "tess" / slug / f"{obs}_lc.fits") as h:
            d = h[1].data
            col = {c: np.array(d[c], float) for c in
                   ("TIME", "SAP_FLUX", "PDCSAP_FLUX", "SAP_BKG", "SAP_FLUX_ERR")}
            q = np.array(d["QUALITY"], int)
            h0, h1 = h[0].header, h[1].header
            hdr = {k: h0.get(k) for k in ("SECTOR", "CAMERA", "CCD", "DATA_REL", "PROCVER", "TESSMAG")}
            hdr |= {k: h1.get(k) for k in ("CROWDSAP", "FLFRCSAP", "TIMEDEL")}
        ok = (q == 0) & np.isfinite(col["TIME"]) & np.isfinite(col["SAP_FLUX"])
        out.append(Sector(hdr["SECTOR"], col["TIME"][ok], col["SAP_FLUX"][ok], col["PDCSAP_FLUX"][ok],
                          col["SAP_BKG"][ok], col["SAP_FLUX_ERR"][ok], q[ok], hdr))
    return out


@dataclass
class Window:
    """One eclipse: data within +-half hours of the predicted middle."""
    system: str
    sector: int
    which: int               # 1 primary, 2 secondary
    cycle: int               # orbits since the reference primary eclipse
    tc: float                # predicted middle (BTJD)
    t: np.ndarray            # BTJD
    f: np.ndarray            # flux / out-of-eclipse level
    bkg: np.ndarray          # background / the same level
    level: float             # the level, e-/s
    n_in: int = 0            # cadences between first and last contact
    n_exp: int = 0           # cadences expected there without gaps
    keep: np.ndarray | None = None

    @property
    def label(self) -> str:
        return f"{'P' if self.which == 1 else 'S'}{self.cycle:+d}"


def windows(name: str, sectors: list[Sector], period: float, t0: float, interval: float,
            half_h: tuple[float, float], contact_h: tuple[float, float],
            flux: str = "sap", min_in: int = 40) -> list[Window]:
    """Cut every eclipse out of the light curves.

    t0: a primary mid-eclipse (BJD_TDB); interval: primary -> next secondary (days);
    half_h: half-width of the window; contact_h: half the eclipse's duration (hours)."""
    out = []
    for s in sectors:
        y = s.sap if flux == "sap" else s.pdc
        ok = np.isfinite(y)
        t, y, b = s.t[ok], y[ok], s.bkg[ok]
        cad = (s.header["TIMEDEL"] or 120 / 86400)
        for which, off, hw, hc in ((1, 0.0, half_h[0], contact_h[0]),
                                   (2, interval, half_h[1], contact_h[1])):
            base = t0 - cfg.BTJD0 + off
            c0 = int(np.floor((t[0] - base) / period)) - 1
            c1 = int(np.ceil((t[-1] - base) / period)) + 1
            for c in range(c0, c1 + 1):
                tc = base + c * period
                m = np.abs(t - tc) < hw / 24
                inside = np.abs(t - tc) < hc / 24
                if inside.sum() < min_in:
                    continue
                out_ecl = m & ~inside
                level = np.median(y[out_ecl]) if out_ecl.sum() > 20 else np.median(y)
                out.append(Window(name, s.sector, which, c, tc, t[m].copy(), y[m] / level,
                                  b[m] / level, float(level), int(inside.sum()),
                                  int(round(2 * hc / 24 / cad)), np.ones(m.sum(), bool)))
    return sorted(out, key=lambda w: w.tc)
