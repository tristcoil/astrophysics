"""Brightness check: stars measured on our mosaics against the absolute fluxes of Gaia's spectra.

Aperture photometry in four steps: add up the light in a circle, subtract the nebula measured in a ring
around it, correct for the light that falls outside the circle (the instrument teams' tables), and compare
with what Gaia's low-resolution spectrum of the same star predicts at the filter's wavelength.

    python photometry.py
"""

from __future__ import annotations

import csv
import json
import warnings

import numpy as np
from astropy.io import fits

import align as A
import combine as M
import config as C
import exposures as E
import gaia
import grid
import mosaics

# Band of Gaia's synthetic photometry: pivot wavelength (A), factor to erg/s/cm2/A
BANDS = {"g_sdss": (4702.0, None), "v_jkc": (5478.0, 100.0), "f606w_acswfc": (5921.9, 100.0), "r_sdss": (6176.0, None),
         "r_jkc": (6470.0, 100.0), "i_sdss": (7490.0, None), "f814w_acswfc": (8045.5, 100.0), "i_jkc": (8010.0, 100.0)}
AREA = C.SCALE**2                                        # arcsec^2 per grid pixel
WFPC2_EE = 10 ** (-0.4 * 0.10)                           # light within 0.5": Holtzman et al. 1995 (0.10 mag to infinity)
RADIUS = {"1995": 0.5, "2014": 0.4, "2021": 0.4}         # arcsec
# Saturation: (counts a pixel can hold, largest share of a star's light in one pixel). Counts: DN in 1995, electrons later
FULL = {"1995": (3600.0, 0.40), "2014": (60000.0, 0.21), "2021": (60000.0, 0.21)}


def brightest(epoch: str, filt: str) -> float:
    """Flux density of the brightest star that no exposure of this epoch and filter saturates."""
    full, share = FULL[epoch]
    out = []
    for e in C.exposures(epoch, filt):
        with fits.open(e.path) as h:
            f = h["SCI", e.chips[0]].header.get("PHOTFLAM") or h[0].header["PHOTFLAM"]
        out.append(full / share / e.exptime * float(f))
    return min(out)


def predicted(wave: dict[str, float]) -> dict[int, dict[str, float]]:
    """Gaia star id -> flux density (erg/s/cm2/A) at the asked wavelengths (A), from a smooth curve through
    the eight synthetic bands."""
    out = {}
    with open(C.GAIA / "gspc.csv", newline="") as f:
        for r in csv.DictReader(f):
            lam, y, w = [], [], []
            for b, (p, k) in BANDS.items():
                if not r[f"{b}_flux"] or float(r[f"{b}_flux"]) <= 0:
                    continue
                v, e = float(r[f"{b}_flux"]), float(r[f"{b}_flux_error"])
                k = k or 1e3 * E.C_ANGSTROM / p**2        # W/m2/Hz -> erg/s/cm2/Hz -> per A
                lam.append(p)
                y.append(np.log(v * k))
                w.append(1 / np.hypot(e / v, 0.01))
            if len(lam) < 6 or max(1 / np.array(w)) > 0.1:
                continue
            q = np.polyfit(1e4 / np.array(lam) - 1.6, y, 3, w=w)
            out[int(r["source_id"])] = {f: float(np.exp(np.polyval(q, 1e4 / v - 1.6))) for f, v in wave.items()}
    return out


def ee_table(name: str) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    with open(C.FILTERS / name, newline="") as f:
        rows = list(csv.reader(f))
    r = np.array([float(h.split("#")[1]) for h in rows[0][2:]])
    return {q[0]: (r, np.array([float(v) for v in q[2:]])) for q in rows[1:]}


def aperture(img: np.ndarray, err: np.ndarray, x: float, y: float, radius: float, ring=(0.8, 1.3), sub: int = 5):
    """Flux in a circle (arcsec), minus the median of a ring. Returns flux, error (erg/s/cm2/A)."""
    R = int(np.ceil(ring[1] / C.SCALE)) + 2
    ix, iy = int(round(x)), int(round(y))
    if not (R < ix < C.NPIX - R - 1 and R < iy < C.NPIX - R - 1):
        return np.nan, np.nan
    s = np.s_[iy - R:iy + R + 1, ix - R:ix + R + 1]
    c, e = img[s], err[s]
    o = (np.arange((2 * R + 1) * sub) + 0.5) / sub - 0.5 - R       # sub-pixels: honest circle edges
    d = np.hypot(o[None, :] - (x - ix), o[:, None] - (y - iy)) < radius / C.SCALE
    w = d.reshape(2 * R + 1, sub, 2 * R + 1, sub).mean((1, 3))
    g = np.arange(-R, R + 1)
    rr = np.hypot(g[None, :] - (x - ix), g[:, None] - (y - iy)) * C.SCALE
    sky = c[(rr > ring[0]) & (rr < ring[1]) & np.isfinite(c)]
    gone = ~np.isfinite(c) & (w > 0)                      # a masked pixel or two: take the mean at that radius
    if gone.any():
        if (gone & (rr < 0.45 * radius)).any() or gone.sum() > 0.08 * w.sum():
            return np.nan, np.nan
        c, e = c.copy(), np.where(gone, np.nanmedian(e), e)
        for j, i in zip(*np.where(gone)):
            near = np.isfinite(c) & (np.abs(rr - rr[j, i]) < 0.03)
            if near.sum() < 5:
                return np.nan, np.nan
            c[j, i] = np.median(c[near])
    if len(sky) < 200:
        return np.nan, np.nan
    b = float(np.median(sky))
    sd = 1.4826 * float(np.median(np.abs(sky - b)))
    # noise: pixels in the circle, plus how uneven the nebula in the ring is
    n = w.sum()
    return float(((c - b) * w).sum() * AREA), float(np.sqrt((e[w > 0] ** 2 * w[w > 0]).sum() + n**2 * sd**2 / 25) * AREA)


def between(filt: str, log=print) -> dict:
    """The same stars in 1995 and 2014 through "the same" filter: needs no Gaia fluxes, so many more stars."""
    g = gaia.load("dr4")
    g = g[(g.g > 15) & (g.g < 19.6)]
    every = gaia.load("dr4")
    flux = {}
    for epoch in ("1995", "2014"):
        img, err = M.load(epoch, filt), M.load(epoch, filt, "ERR")
        ra, dec, _ = A.star_positions(g, float(epoch) + (0.25 if epoch == "1995" else 0.67))
        X, Y = grid.sky_to_grid(ra, dec)
        r2, d2, _ = A.star_positions(every, float(epoch) + 0.5)
        X2, Y2 = grid.sky_to_grid(r2, d2)
        ee = WFPC2_EE if epoch == "1995" else float(np.interp(RADIUS[epoch], *ee_table("ee_uvis.csv")[filt]))
        top = brightest(epoch, filt)
        out = np.full((len(g), 2), np.nan)
        for i in range(len(g)):
            d = np.hypot(X2 - X[i], Y2 - Y[i])
            if ((d > 1.5) & (d < 30) & (np.nan_to_num(every.g, nan=21) < g.g[i] + 3)).any():
                continue
            f, e = aperture(img, err, X[i], Y[i], RADIUS[epoch])
            if np.isfinite(f) and f > 15 * e and f < top:
                out[i] = f / ee, e / ee
        flux[epoch] = out
    a, b = flux["1995"], flux["2014"]
    k = np.isfinite(a[:, 0]) & np.isfinite(b[:, 0])
    r = a[k, 0] / b[k, 0]
    med = float(np.median(r))
    s = 1.4826 * float(np.median(np.abs(r - med)))
    log(f"{filt}: 1995 / 2014 = {med:.3f} +- {1.25 * s / np.sqrt(k.sum()):.3f} from {k.sum()} stars (star to star {s * 100:.0f} %)")
    return dict(stars=int(k.sum()), ratio=round(med, 4), err=round(1.25 * s / np.sqrt(k.sum()), 4), scatter=round(s, 4),
                g=g.g[k].round(2).tolist(), each=r.round(4).tolist())


def run(log=print) -> dict:
    g = gaia.load("dr3")                                 # the synthetic fluxes come from DR3
    uvis = ee_table("ee_uvis.csv")
    want = [("1995", "F547M"), ("1995", "F673N"), ("1995", "F656N"), ("1995", "F502N"), ("2014", "F673N"), ("2014", "F657N"),
            ("2014", "F502N"), ("2021", "F656N"), ("2021", "F502N")]
    pred = predicted({f: C.FILTER_INFO[f]["wave"] * 1e4 for _, f in want})
    out, rows = {}, []
    for epoch, filt in want:
        if not mosaics.path(epoch, filt).exists():
            continue
        img, err = M.load(epoch, filt), M.load(epoch, filt, "ERR")
        ra, dec, _ = A.star_positions(g, float(epoch) + 0.6)
        X, Y = grid.sky_to_grid(ra, dec)
        rad = RADIUS[epoch]
        ee = WFPC2_EE if epoch == "1995" else float(np.interp(rad, *uvis[filt]))
        top = brightest(epoch, filt)
        ratio, e_ratio, mag = [], [], []
        for i in range(len(g.g)):
            p = pred.get(int(g.id[i]))
            if not p or p[filt] > top:
                continue
            d = np.hypot(X - X[i], Y - Y[i])
            near = (d > 0) & (d < 30) & (np.nan_to_num(g.g, nan=21) < g.g[i] + 3.5)
            if near.any():
                continue
            f, e = aperture(img, err, X[i], Y[i], rad)
            if np.isfinite(f) and f > 12 * e:
                ratio.append(f / ee / p[filt])
                e_ratio.append(e / ee / p[filt])
                mag.append(g.g[i])
                rows.append(dict(epoch=epoch, filter=filt, id=str(g.id[i]), g=round(float(g.g[i]), 3), ours=f / ee, gaia=p[filt], err=e / ee))
        r = np.array(ratio)
        if len(r) < 3:
            continue
        med = float(np.median(r))
        s = 1.4826 * float(np.median(np.abs(r - med)))
        out[f"{epoch} {filt}"] = dict(stars=len(r), ratio=round(med, 4), err=round(1.25 * s / np.sqrt(len(r)), 4), scatter=round(s, 4), light_in_circle=round(ee, 4))
        log(f"{epoch} {filt}: {len(r):2d} stars, ours / Gaia = {med:.3f} +- {1.25 * s / np.sqrt(len(r)):.3f} (star to star {s * 100:.1f} %)")
    pairs = {f: between(f, log) for f in ("F673N", "F502N")}
    (C.WORK / "photometry.json").write_text(json.dumps(dict(summary=out, between=pairs, stars=rows), indent=1))
    return out


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    run(lambda s: print(s, flush=True))
