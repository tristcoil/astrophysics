"""How bright is the ring in X-rays?

Where the blast wave ploughs through the ring, gas is heated to millions of degrees and shines in X-rays. Chandra has
watched this since 1999. Behind its high-energy grating the X-rays are spread into a spectrum, and the archive
delivers for every observation the sensitivity of the telescope on that very day, which matters: a film of dirt grows on
the detector and swallows ever more of the soft X-rays. Dividing counts by sensitivity, colour by colour, gives the
flux without assuming anything about the source.

We add up the first-order spectra of both gratings on both sides. Bright, sharp pictures suffer from "pile-up" (two photons
counted as one); the spread-out spectrum does not.
"""

from __future__ import annotations

import csv
import json

import numpy as np
from astropy.io import fits
from astropy.time import Time
from scipy import ndimage as ndi
from scipy.optimize import minimize

import config as C
import lightcurves as L
import literature as T

OUT = C.WORK / "xray.json"
HC = 12.398419843                                     # keV x Angstrom
KEV = 1.602176634e-9                                  # erg
BANDS = {"firm": (0.8, 2.0), "hard": (3.0, 8.0)}
STEP = 0.02                                            # width of the spectral bins in ln(wavelength)


def spectrum(obsid: str) -> dict:
    """Net counts and exposure (area x time) in steps of 2% in wavelength, all four arms added."""
    lo, hi = np.log(HC / 8.5), np.log(HC / 0.45)
    edges = np.arange(lo, hi + STEP, STEP)
    n = len(edges) - 1
    net, var, expo = np.zeros(n), np.zeros(n), np.zeros(n)
    with fits.open(C.CHANDRA / f"grating_{obsid}.fits") as h:
        t0, t1 = Time(h[1].header["DATE-OBS"]).mjd, Time(h[1].header["DATE-END"]).mjd
        for t in h[1:]:
            d, q = t.data, t.header
            i = np.digitize(np.log(0.5 * (d["BIN_LO"] + d["BIN_HI"])), edges) - 1
            ok = (i >= 0) & (i < n)
            scale = q["BACKSCAL"]
            c, b = d["COUNTS"].astype(float), d["BACK"].astype(float)
            net += np.bincount(i[ok], (c - b / scale)[ok], n)
            var += np.bincount(i[ok], (c + b / scale**2)[ok], n)
            width = (d["BIN_HI"] - d["BIN_LO"]).astype(float)
            expo += np.bincount(i[ok], (d["AREA"] * width)[ok], n) / np.maximum(np.bincount(i[ok], width[ok], n), 1e-9) * q["EXPOSURE"]
    e = HC / np.exp(0.5 * (edges[1:] + edges[:-1]))
    return dict(obsid=obsid, mjd=0.5 * (t0 + t1), energy=e, net=net, var=var, expo=expo)


def flux(parts: list[dict], band: str) -> tuple[float, float]:
    """Energy flux in a band (1e-13 erg/s/cm^2) and its counting error."""
    lo, hi = BANDS[band]
    e = parts[0]["energy"]
    net, var, expo = (sum(p[k] for p in parts) for k in ("net", "var", "expo"))
    m = (e >= lo) & (e < hi) & (expo > 0)
    k = e[m] * KEV / expo[m]
    return float((net[m] * k).sum() * 1e13), float(np.sqrt((np.maximum(var[m], 1) * k**2).sum()) * 1e13)


def epochs() -> list[list[str]]:
    """Observations taken within 40 days of each other are added up."""
    with open(C.HERE / "chandra_obs.csv", newline="") as f:
        rows = sorted((r for r in csv.DictReader(f) if r["grating"] == "1"), key=lambda r: r["start"])
    out, last = [], None
    for r in rows:
        m = Time(r["start"]).mjd
        if last is None or m - last > 40:
            out.append([])
        out[-1].append(r["obsid"])
        last = m
    return out


def published(band: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Ravi et al. 2024: day, flux, error; band 0 = soft, 1 = hard."""
    v = [(d, r[2 * band], r[2 * band + 1]) for d, r in sorted(T.RAVI.items()) if r[2 * band] is not None]
    return tuple(np.array(x, float) for x in zip(*v))


# --- The X-ray picture -----------------------------------------------------------------------------------
PIXEL, HALF_BOX = 0.1, 25                              # arcsec; pixels from the middle to the edge


def picture(obsid: str) -> tuple[np.ndarray, float]:
    """Photons of 0.5-8 keV per 0.1-arcsec pixel around the supernova, north up, east left; and the day."""
    with fits.open(C.CHANDRA / f"events_{obsid}.fits") as h:
        d, q = h["EVENTS"].data, h["EVENTS"].header
        m = (d["energy"] > 500) & (d["energy"] < 8000)
        e, n = (-(d["x"][m] - q["SNX"]) * 0.492, (d["y"][m] - q["SNY"]) * 0.492)
        day = C.day_of(Time(q["DATE-OBS"]).mjd)
    k = (np.arange(2 * HALF_BOX + 2) - HALF_BOX - 0.5) * PIXEL
    return np.histogram2d(n, -e, bins=(k, k))[0], day


def ring_model(p: np.ndarray, over: int = 1) -> np.ndarray:
    """A tilted ring (shape from the optical images) with a brightness that varies around it, blurred by the telescope.
    p: centre east, north; radius; blur (sigma); log brightness; two waves around the ring; background."""
    e0, n0, a, s, lf, c1, s1, c2, s2, lb = p
    t = np.radians(np.arange(0, 360, 4.0))
    w = np.clip(1 + c1 * np.cos(t) + s1 * np.sin(t) + c2 * np.cos(2 * t) + s2 * np.sin(2 * t), 0.02, None)
    pa = np.radians(83.0)
    u, v = a * np.cos(t), a * np.sin(t) * 0.73
    e, n = e0 + u * np.sin(pa) + v * np.cos(pa), n0 + u * np.cos(pa) - v * np.sin(pa)
    k = (np.arange(2 * HALF_BOX + 1) - HALF_BOX) * PIXEL
    gx = np.exp(-0.5 * ((-k[None] - e[:, None]) / s) ** 2)
    gy = np.exp(-0.5 * ((k[None] - n[:, None]) / s) ** 2)
    m = np.einsum("i,iy,ix->yx", w / w.sum(), gy, gx) * PIXEL**2 / (2 * np.pi * s * s)
    return np.exp(lf) * m + np.exp(lb)


def west_east(img: np.ndarray, over: float = 15.0) -> dict:
    """Fit the ring model (most probable photon counts), and compare the light on the two sides of the line through its
    centre at position angle 15 degrees: the same line that divides the debris."""
    def cost(p):
        if not (0.4 < p[2] < 1.2 and 0.12 < p[3] < 0.6 and np.abs(p[5:9]).max() < 1.5):
            return 1e12
        m = ring_model(p)
        return float((m - img * np.log(m)).sum())

    k = (np.arange(2 * HALF_BOX + 1) - HALF_BOX) * PIXEL
    E, N = np.meshgrid(-k, k)
    n = img.sum()
    start = [float((img * E).sum() / n), float((img * N).sum() / n), 0.8, 0.27, np.log(n), 0.0, -0.2, 0.0, 0.0, np.log(0.01)]
    r = minimize(cost, start, method="Nelder-Mead", options=dict(maxiter=6000, maxfev=9000, xatol=1e-3, fatol=1e-2, adaptive=True))
    r = minimize(cost, r.x, method="Nelder-Mead", options=dict(maxiter=6000, maxfev=9000, xatol=1e-4, fatol=1e-3, adaptive=True))
    e0, n0 = r.x[:2]
    t = np.radians(over)
    side = (E - e0) * np.cos(t) - (N - n0) * np.sin(t)                     # positive: east
    near = np.hypot(E - e0, N - n0) < 1.6
    share = np.clip(0.5 + side / PIXEL, 0, 1)                              # pixels cut by the line are divided
    east, west = float((img * share)[near].sum()), float((img * (1 - share))[near].sum())
    return dict(ratio=west / east, err=float(west / east * np.sqrt(1 / west + 1 / east)), radius=float(r.x[2]), blur=float(r.x[3]), centre=[float(e0), float(n0)], photons=float(n))


def pictures() -> dict:
    """West/east of the X-ray ring, year by year; and three sums of pictures centred on the fitted ring."""
    with open(C.HERE / "chandra_obs.csv", newline="") as f:
        obs = [r["obsid"] for r in csv.DictReader(f) if r["image"] == "1"]
    rows, stacks = [], {}
    for o in obs:
        img, day = picture(o)
        if img.sum() < 900:                                    # too few photons to divide
            continue
        w = west_east(img)
        rows.append(dict(obsid=o, day=float(day), **w))
        era = "2008-2010" if day < 8700 else "2014-2017" if 9800 < day < 11300 else "2023-2026" if day > 13200 else None
        if era:
            moved = ndi.shift(img, (-w["centre"][1] / PIXEL, w["centre"][0] / PIXEL), order=1)
            stacks[era] = stacks.get(era, 0) + moved
    return dict(rows=rows, stacks={k: v.tolist() for k, v in stacks.items()})


def joined(ours: list[dict], band: int) -> dict:
    """Published fluxes until 2022, ours after that; the overlap of fourteen years ties the two together."""
    name = ("firm", "hard")[band]
    d, f, e = published(band)
    ratio = [(q["day"], float(np.interp(q["day"], d, f) / q[name][0]), q[name][1] / q[name][0]) for q in ours if d[0] < q["day"] < d[-1] and np.abs(d - q["day"]).min() < 60]
    # Our soft band starts at 0.8 keV, because today's detector is almost blind below; the share of light below 0.8 keV
    # shrank as the gas got hotter, so the factor is taken from the later half
    late = np.array([r for t, r, _ in ratio if t > 10000])
    k = float(np.median(late))
    new = [q for q in ours if q["day"] > 13250]
    return dict(day=[*d, *[q["day"] for q in new]], flux=[*f, *[q[name][0] * k for q in new]], err=[*e, *[q[name][1] * k for q in new]], ours=[False] * len(d) + [True] * len(new),
                ratio=ratio, factor=k, factor_scatter=float(late.std(ddof=1)))


def smooth(j: dict):
    """Smooth curve through a joined light curve: a function of the day."""
    d = np.array(j["day"])
    s = L.smooth(d, np.log(j["flux"]), np.array(["UVIS"] * len(d)), np.zeros(len(d)), floor=0.02)
    return (lambda t: np.exp(s["predict"](np.atleast_1d(t))[0])), s


def run(log=print) -> dict:
    ours = []
    for group in epochs():
        parts = [spectrum(o) for o in group]
        w = np.array([p["expo"].max() for p in parts])
        day = float(np.average([C.day_of(p["mjd"]) for p in parts], weights=w))
        ours.append(dict(day=day, obsids=group, counts=float(sum(p["net"].sum() for p in parts)), **{b: flux(parts, b) for b in BANDS}))
    res = dict(epochs=ours, soft=joined(ours, 0), hard=joined(ours, 1))
    for name in ("soft", "hard"):
        f, s = smooth(res[name])
        t = np.arange(5100.0, max(res[name]["day"]), 10.0)
        y = f(t)
        i = int(np.argmax(y))
        ok = t[y > y[i] * (1 - s["noise"])]
        res[name] |= dict(peak_day=float(t[i]), peak_from=float(ok[0]), peak_to=float(ok[-1]), peak_flux=float(y[i]), last=float(y[-1]))
        log(f"X-rays, {name}: {len(res[name]['day'])} dates; brightest around day {t[i]:.0f} ({ok[0]:.0f}-{ok[-1]:.0f}), at {y[-1] / y[i] * 100:.0f}% of that on day {t[-1]:.0f}; published over ours {res[name]['factor']:.2f} +- {res[name]['factor_scatter']:.2f}")
    pic = res["pictures"] = pictures()
    v = np.array([(r["day"], r["ratio"], r["err"], r["radius"]) for r in pic["rows"]])
    for lo, hi in ((4900, 6000), (6000, 7700), (7700, 8700), (9000, 11300), (13200, 14400)):
        m = (v[:, 0] > lo) & (v[:, 0] < hi)
        w = 1 / v[m, 2] ** 2
        log(f"X-ray ring, days {lo}-{hi}: west/east {(v[m, 1] * w).sum() / w.sum():.2f} +- {w.sum() ** -0.5:.2f}, radius {np.median(v[m, 3]):.2f} arcsec ({m.sum()} pictures)")
    m = v[:, 0] > 6000                                                     # before that only the inner fringe of the ring shone
    p, cov = np.polyfit(v[m, 0], v[m, 3], 1, cov=True)
    k = 1e3 * C.kms_per_mas_day()
    pic["growth"] = dict(speed=float(p[0] * k), e_speed=float(np.sqrt(cov[0, 0]) * k), scatter_mas=float(1e3 * np.std(v[m, 3] - np.polyval(p, v[m, 0]), ddof=2)), line=p.tolist(), since=6000)
    log(f"X-ray ring grows by {pic['growth']['speed']:.0f} +- {pic['growth']['e_speed']:.0f} km/s since day 6000 (scatter {pic['growth']['scatter_mas']:.0f} mas)")
    OUT.write_text(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    r = run()
    for q in r["epochs"]:
        print(f"day {q['day']:.0f} ({C.year_of(q['day']):.2f}) {len(q['obsids']):2d} obs {q['counts']:7.0f} counts  0.8-2 keV: {q['firm'][0]:6.2f}+-{q['firm'][1]:.2f}  3-8 keV: {q['hard'][0]:6.2f}+-{q['hard'][1]:.2f}")
