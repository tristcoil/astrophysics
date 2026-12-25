"""What arrived at the ring in the southwest? The spectra tell.

Hubble's pictures show where something new lights up, but not what it is. Three spectrographs do:
    UVES on the Very Large Telescope: a slit across the ring, very fine in wavelength, autumn 2024 (and 2017);
    MUSE on the same telescope: a cube in visible light, sharp to 0.1 arcsec, spring 2023;
    Webb: cubes from 1 to 14 micron, 2023/24 and 2025.
We ask
    1. is it oxygen? The green line of doubly ionised oxygen is a pair, 4960 and 5008 A. Atomic physics fixes their
       ratio at 1 : 2.98, so two lines with the same speeds and that ratio cannot be anything else;
    2. where does each speed sit on the sky (the knots), and when did Hubble see each of them light up?
    3. which other elements move with it?
    4. how far from the explosion is it? Debris has flown freely since 1987, so its speed along the line of sight times
       the age is its depth; with the place on the sky that gives a position in space.
Speeds are relative to the ring, positive away from us. Wavelengths are in vacuum.
"""

from __future__ import annotations

import csv
import json
import warnings

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import least_squares

import combine as M
import config as C
import mosaics
import necklace as N
import photometry as P
import southwest
import webb as W

iers.conf.auto_download = False                     # the Earth's rotation is not needed to a metre per second here
iers.conf.auto_max_age = None

OUT = C.WORK / "arrival.json"
O3, O3_TWIN, H_BETA, H_ALPHA = 0.5008240, 0.4960295, 0.4862691, 0.6564614            # micron
THEORY = 2.98                                       # 5008 over 4960 (Storey & Zeippen 2000)
# ion, wavelength (micron), energy needed to make the ion (eV)
LINES = [("[Fe II]", 1.643998, 7.9), ("[Fe II]", 5.340169, 7.9), ("[Ar II]", 6.985274, 15.8), ("[Ar III]", 8.99138, 27.6),
         ("[S IV]", 10.5105, 34.8), ("[Ca IV]", 3.20680, 50.9), ("[Ar V]", 7.90158, 59.8), ("[Ca V]", 4.15850, 67.3), ("[Ar VI]", 4.52920, 75.0),
         ("[Mg IV]", 4.48671, 80.1), ("[Mg V]", 5.60985, 109.3), ("[Ca VIII]", 2.32117, 127.2), ("[Si VI]", 1.96340, 166.8), ("[Si VII]", 2.48334, 205.3)]
HYDROGEN = [("H Pa-beta", 1.282159, 13.6), ("H Br-gamma", 2.166120, 13.6)]
BANDS = ("g140h", "g235h", "g395h", "ch1short", "ch1medium", "ch1long", "ch2short", "ch2medium", "ch2long", "ch3short")
WINDOW = (1900.0, 2700.0)                           # km/s: the light of the third knot
SIDES = ((700.0, 1500.0), (3200.0, 3900.0))


# --- The files ---------------------------------------------------------------------------------------
def vacuum(air: np.ndarray) -> np.ndarray:
    """Wavelength in vacuum (Angstrom) of one measured in air (Birch & Downs 1994)."""
    s = (1e4 / air) ** 2
    return air * (1 + 8.336624212083e-5 + 0.02408926869968 / (130.1065924522 - s) + 1.599740894897e-4 / (38.92568793293 - s))


def uves(year: str) -> list[tuple[np.ndarray, np.ndarray, float]]:
    """Every spectrum of a year: wavelength (micron, vacuum, as seen from the Sun), flux (uncalibrated), day."""
    place = EarthLocation.from_geodetic(-70.4045 * u.deg, -24.6272 * u.deg, 2635 * u.m)              # Paranal
    sn = SkyCoord(C.RA0 * u.deg, C.DEC0 * u.deg)
    out = []
    with open(C.HERE / "uves_spectra.csv", newline="") as f:
        for r in csv.DictReader(f):
            if r["date"][:4] != year:
                continue
            with fits.open(C.ESO / f"uves_{r['id'].replace(':', '-')}.fits") as h:
                p, t = h[0].header, h["SPECTRUM"].data
                mjd = 0.5 * (p["MJD-OBS"] + p["MJD-END"])
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    v = sn.radial_velocity_correction(obstime=Time(mjd, format="mjd"), location=place).to_value(u.km / u.s)
                out.append((vacuum(np.array(t["WAVE"][0], float)) * 1e-4 * (1 + v / C.C_KMS), np.array(t["FLUX"][0], float), C.day_of(mjd)))
    return out


def profile(spectra: list, line: float, v: np.ndarray) -> np.ndarray:
    """Mean spectrum around a line in bins of speed (km/s, evenly spaced centres)."""
    edges = np.r_[v, v[-1] + v[1] - v[0]] - 0.5 * (v[1] - v[0])
    rows = []
    for w, s, _ in spectra:
        x = (w / line - 1) * C.C_KMS - C.V_SYSTEM
        rows.append(np.histogram(x, edges, weights=s)[0] / np.maximum(np.histogram(x, edges)[0], 1))
    return np.mean(rows, 0)


def muse(band: str) -> W.Cube:
    with fits.open(C.ESO / f"muse_{band}.fits") as h:
        p, q = h[0].header, h["DATA"].header
        d, s = h["DATA"].data.astype(float), np.sqrt(h["STAT"].data.astype(float))
    nz, ny, nx = d.shape
    wave = vacuum(q["CRVAL3"] + (np.arange(nz) + 1 - q["CRPIX3"]) * q["CD3_3"]) * 1e-4
    day = C.day_of(0.5 * (p["MJD-OBS"] + p["MJD-END"]))
    e0, n0 = W.sky_offset(q["CRVAL1"], q["CRVAL2"], C.year_of(day))
    scale = q["CD2_2"] * 3600
    return W.Cube("muse_" + band, day, wave, d, s, e0 - (np.arange(nx) + 1 - q["CRPIX1"]) * abs(q["CD1_1"]) * 3600, n0 + (np.arange(ny) + 1 - q["CRPIX2"]) * scale, scale)


_scans: dict[str, W.Cube] = {}


def scan(band: str, year: str) -> W.Cube:
    """A Webb cube at all its wavelengths, already moved onto Hubble's sky."""
    name = f"scan_{band}_{year}"
    if name not in _scans:
        shift = json.loads(W.OUT.read_text())["cubes"][("nirspec_" if band[0] == "g" else "miri_") + year]["place"]["shift"]
        with fits.open(C.JWST / f"{name}.fits") as h:
            p, q = h[0].header, h["SCI"].header
            d, s = h["SCI"].data.astype(float), h["ERR"].data.astype(float)
        nz, ny, nx = d.shape
        day = C.day_of(p["EXPMID"])
        e0, n0 = W.sky_offset(q["CRVAL1"], q["CRVAL2"], C.year_of(day))
        scale = q["CDELT2"] * 3600
        _scans[name] = W.Cube(name, day, q["CRVAL3"] + (np.arange(nz) + 1 - q["CRPIX3"]) * q["CDELT3"], np.where(~np.isfinite(d) | (d == 0), np.nan, d), s,
                              e0 + shift[0] - (np.arange(nx) + 1 - q["CRPIX1"]) * scale, n0 + shift[1] + (np.arange(ny) + 1 - q["CRPIX2"]) * scale, scale)
    return _scans[name]


def scan_with(line: float, epoch: str) -> W.Cube:
    """The cube (of the finest pixels) that holds a line with room on both sides; epoch 'early' or 'late'."""
    for b in BANDS:
        c = scan(b, "2025" if epoch == "late" else "2024" if b[0] == "g" else "2023")
        if c.wave[0] < line * (1 + (SIDES[0][0] + C.V_SYSTEM) / C.C_KMS) and c.wave[-1] > line * (1 + (SIDES[1][1] + C.V_SYSTEM) / C.C_KMS):
            return c
    raise ValueError(f"no cube holds {line} micron")


# --- 1. Is it oxygen? ----------------------------------------------------------------------------------
def twins(log=print) -> dict:
    """The strong line against the weak one, speed by speed. Only the shapes are compared, over a curved background: the
    broad helium line of the ring runs under the weak twin."""
    new, old = uves("2024"), uves("2017")
    v = np.arange(2060.0, 2620.0, 20.0)

    def ratio(spectra, bend: int) -> float:
        a, b = profile(spectra, O3, v), profile(spectra, O3_TWIN, v)
        x = (v - v.mean()) / 300
        f = least_squares(lambda q: (a - q[0] * b - np.polyval(q[1:], x)) / np.sqrt(1 + q[0] ** 2), np.r_[3.0, np.zeros(bend + 1)])
        return float(f.x[0])

    rng = np.random.default_rng(87)
    tries = [ratio(new, k) for k in (2, 3)]
    boot = [ratio([new[i] for i in rng.integers(0, len(new), len(new))], 3) for _ in range(300)]
    r, e = float(np.mean(tries)), float(np.hypot(np.std(boot), np.ptp(tries) / 2))
    show = np.arange(700.0, 4300.0, 20.0)
    strong, weak, before = profile(new, O3, show), profile(new, O3_TWIN, show), profile(old, O3, show)
    # peaks of the strong line
    s = np.convolve(strong, np.ones(3) / 3, "same")
    top = [int(i) for i in range(2, len(s) - 2) if s[i] == s[i - 2:i + 3].max() and s[i] - np.median(s) > 6 * 1.4826 * np.median(np.abs(np.diff(strong))) / np.sqrt(2)]
    # hydrogen at the same speeds: the shape of the oxygen line, looked for at H-beta
    o = profile(new, O3, v)
    o = o - np.polyval(np.polyfit(v[[0, 1, -2, -1]], o[[0, 1, -2, -1]], 1), v)
    x = (v - v.mean()) / 300

    def amount(line: float, spectra=new) -> float:
        A = np.stack([np.clip(o, 0, None), np.ones_like(x), x, x * x], 1)
        return float(np.linalg.lstsq(A, profile(spectra, line, v), rcond=None)[0][0] * line / O3)

    empty = [amount(w) for w in (0.4895, 0.4920, 0.5150, 0.5250, 0.5400, 0.5480, 0.5500, 0.6050, 0.6100, 0.6150)]        # places without lines
    h, e_h = amount(H_BETA), float(np.std(empty))
    # the same in the ring's own gas
    w = np.arange(-900.0, 901.0, 20.0)

    def ring(line: float) -> float:
        y = profile(new, line, w)
        y = y - np.interp(w, [w[2], w[-3]], [np.median(y[:5]), np.median(y[-5:])])
        return float(y[np.abs(w) < 500].sum() * line)

    out = dict(day=float(np.mean([s[2] for s in new])), nights=len(new), hours=3000 * len(new) / 3600, day_before=float(np.mean([s[2] for s in old])), ratio=r, e_ratio=e, theory=THEORY, peaks=[float(show[i]) for i in top], v=show.tolist(), strong=strong.tolist(), weak=weak.tolist(),
               before=before.tolist(), hydrogen=h, e_hydrogen=e_h, ring_oxygen_to_hydrogen=ring(O3) / ring(H_BETA))
    log(f"the oxygen pair in autumn 2024 (day {out['day']:.0f}): ratio {r:.2f}+-{e:.2f} (atomic physics: {THEORY}); peaks at {', '.join(f'{q:.0f}' for q in out['peaks'])} km/s")
    log(f"   H-beta at the same speeds: {h:.3f}+-{e_h:.3f} of the oxygen line; the ring's own gas: oxygen/H-beta {out['ring_oxygen_to_hydrogen']:.2f}")
    return out


# --- 2. Where does each speed sit? ----------------------------------------------------------------------
KNOTS = {"1": dict(start=(-0.56, -0.44), speeds=(1200.0, 2650.0)), "2": dict(start=(-0.11, -0.58), speeds=(3100.0, 3950.0))}       # spring 2023, MUSE
STAR3 = (1.475, -0.784)
KNOT3 = (-0.46, -0.553)                                                                                                          # 2025, Webb


def flat(c: W.Cube, line: float, sides) -> tuple[np.ndarray, np.ndarray]:
    """The cube around a line without its continuum (a straight line through the side windows of every pixel)."""
    return W.subtract_continuum(c, line, sides)[0], c.velocity(line)


def muse_knots(log=print) -> dict:
    c = muse("blue")
    hb = W.line_map(c, H_BETA, -600, 600, ((-3300, -2000), (4500, 5500)))
    reg = [W.register(c, hb, ep, "R", (1.81, 0.38), k) for ep in ("2022-09-05", "2023-09-23") for k in (1, 2, 3)]
    shift = np.mean([(q["e"], q["n"]) for q in reg], 0)
    E, Nn = np.meshgrid(c.e + shift[0], c.n + shift[1])
    d, v = flat(c, O3, ((700, 1000), (2700, 3000), (4200, 6500)))
    step = float(np.median(np.diff(c.wave))) * 1e4                      # Angstrom
    # Adaptive optics puts only part of the light into the sharp core. How much, Star 3 tells: Hubble measured it whole.
    core, _ = W.point_spectrum(c, c.e + shift[0], c.n + shift[1], STAR3, 0.135, 0.22)
    w = c.wave * 1e4
    whole = np.mean([aperture(ep, STAR3, 0.40) for ep in ("2022-09-05", "2023-09-23")])
    core = float(np.nansum(core * passes(w) * w) / np.nansum(passes(w) * w) / c.scale**2 * 1e-20 / whole)
    out = dict(core=core, day=c.day, shift=shift.tolist(), e_shift=float(np.std([(q["e"], q["n"]) for q in reg], 0).max()), knots={})
    for k, q in KNOTS.items():
        at, m = q["start"], (v >= q["speeds"][0]) & (v <= q["speeds"][1])
        img = d[m].sum(0) * step * 1e-20                                # erg/s/cm2 per pixel
        for _ in range(4):
            near = np.hypot(E - at[0], Nn - at[1]) < 0.22
            f = W.fit_spot(E[near], Nn[near], img[near], start=at)
            at = (f["e"], f["n"])
        s, _ = W.point_spectrum(W.Cube(c.name, c.day, c.wave, d, c.err, c.e, c.n, c.scale), c.e + shift[0], c.n + shift[1], at, f["fwhm"], 0.22)
        p = np.clip(s[m], 0, None)
        speed = float((v[m] * p).sum() / p.sum())
        width = float(np.sqrt((p * (v[m] - speed) ** 2).sum() / p.sum()))
        flux = float(s[m].sum() * step / c.scale**2 * 1e-20 / core)
        # which part of the pair's light does Hubble's oxygen filter pass?
        w5, w4 = O3 * 1e4 * (1 + (v[m] + C.V_SYSTEM) / C.C_KMS), O3_TWIN * 1e4 * (1 + (v[m] + C.V_SYSTEM) / C.C_KMS)
        share = float((p * (passes(w5) + passes(w4) / THEORY)).sum() / (p.sum() * (1 + 1 / THEORY)))
        out["knots"][k] = dict(e=f["e"], n=f["n"], err=float(np.hypot(f["err"], out["e_shift"])), fwhm=f["fwhm"], v=speed, spread=width, flux=flux, share=share, **in_space(f["e"], f["n"], speed, c.day))
        log(f"knot {k}, spring 2023 (day {c.day:.0f}): E {f['e']:+.3f} N {f['n']:+.3f}, {speed:.0f} km/s (spread {width:.0f}), {flux:.1e} erg/s/cm2 in the 5008 line, Hubble's filter passes {share:.0%} of the pair; "
            f"{out['knots'][k]['radius']:.3f} arcsec from the explosion")
    return out


def aperture(epoch: str, at, radius: float) -> float:
    """Light within a circle on Hubble's oxygen picture (erg/s/cm2/A)."""
    i = M.load(epoch, "O")
    yy, xx = np.mgrid[:C.NPIX, :C.NPIX]
    r = np.hypot(-(xx - N.grid.MID) * C.SCALE - at[0], (yy - N.grid.MID) * C.SCALE - at[1])
    return float(np.nansum((i - P.background(i)[0])[r < radius]) * C.SCALE**2)


def passes(w: np.ndarray) -> np.ndarray:
    """Transmission of Hubble's oxygen filter relative to its middle."""
    a, t = np.loadtxt(C.FILTERS / "WFC3_UVIS2.F502N.dat", unpack=True)
    return np.interp(w, a, t) / np.interp(5010.0, a, t)


def in_space(e: float, n: float, v: float, day: float) -> dict:
    """Depth (positive behind the explosion), distance from the explosion and height above the ring's plane, in arcsec."""
    k = C.kms_per_mas_day() * 1e3 / day                                  # km/s per arcsec for something that has flown since day 0
    z = v / k
    pa, tilt = np.radians(N.GEOMETRY["pa"]), np.arccos(N.GEOMETRY["q"])
    north = n * np.sin(pa) - e * np.cos(pa)                              # distance from the ring's long axis
    # the ring's plane: its northern side is nearer to us
    return dict(depth=float(z), radius=float(np.sqrt(e**2 + n**2 + z**2)), height=float(-(z * np.cos(tilt) + north * np.sin(tilt))), speed=float(np.sqrt(e**2 + n**2 + z**2) * k))


def tracks(knots: dict, log=print) -> dict:
    """Hubble's oxygen light in a small circle at each knot, less what the place would show had it faded like the ring."""
    keys = [k for k, q in mosaics.info().items() if k.endswith("_O") and q["camera"] == "UVIS"]
    day = np.array([mosaics.info()[k]["day"] for k in keys])
    sw = json.loads((C.WORK / "southwest.json").read_text())["O"]
    rest = np.array([sw["rest"][sw["keys"].index(k)] for k in keys])
    quiet = np.array([k[:10] in ("2018-07-08", "2020-08-06", "2021-08-21") for k in keys])
    yy, xx = np.mgrid[:C.NPIX, :C.NPIX]
    e, n = -(xx - N.grid.MID) * C.SCALE, (yy - N.grid.MID) * C.SCALE
    img = []
    for k in keys:
        i = M.load(k[:10], "O")
        img.append((i - P.background(i)[0]) * C.SCALE**2)

    def track(at) -> np.ndarray:
        f = np.array([np.nansum(i[np.hypot(e - at[0], n - at[1]) < 0.08]) for i in img])
        return f - np.mean(f[quiet] / rest[quiet]) * rest

    # the same at 20 places all around the ring, away from the knots
    phi = [p for p in range(0, 360, 12) if not 165 < p < 255]
    other = np.array([track(N.to_sky(p, 0.80)) for p in phi])
    wander = 1.4826 * np.median(np.abs(other - np.median(other, 0)), 0)
    out = dict(keys=keys, day=day.tolist(), wander=wander.tolist(), places=len(phi), excess={k: track((q["e"], q["n"])).tolist() for k, q in knots.items()})
    for k, q in out["excess"].items():
        log(f"   Hubble at knot {k} (1e-18): " + ", ".join(f"{a[:7]} {b * 1e18:.1f}" for a, b, d in zip(keys, q, day) if d > 11000) + f"  (elsewhere +-{wander[-1] * 1e18:.1f})")
    return out


# --- 3. What else moves with it? ------------------------------------------------------------------------
def spot(c: W.Cube, line: float, at) -> tuple[np.ndarray, np.ndarray]:
    """Spectrum of an unresolved source at `at`: speed and light (erg/s/cm2 per km/s)."""
    fwhm = 0.21 if c.name[5] == "g" else 0.14 + 0.028 * line
    s, _ = W.point_spectrum(c, c.e, c.n, at, fwhm, 0.40 if c.name[5] == "g" else 0.45 + 0.02 * line)
    return c.velocity(line), W.to_flux(c, s) * line / C.C_KMS


def infrared(log=print) -> dict:
    """Every line at the third knot, before and after."""
    # its own place, from the four strongest new lines of each instrument
    places = {}
    for kind, which in (("g", (3.20680, 4.15850, 4.52920, 4.48671)), ("c", (10.5105, 8.99138))):
        p = []
        for l in which:
            c = scan_with(l, "late")
            d, v = flat(c, l, SIDES)
            m = (v > WINDOW[0]) & (v < WINDOW[1])
            img, (E, Nn) = np.nansum(d[m], 0), np.meshgrid(c.e, c.n)
            near = np.hypot(E - KNOT3[0], Nn - KNOT3[1]) < 0.32 + 0.012 * l
            p.append(W.fit_spot(E[near], Nn[near], img[near], start=KNOT3))
        places[kind] = (float(np.mean([q["e"] for q in p])), float(np.mean([q["n"] for q in p])))
    rows = []
    for name, l, ev in LINES + HYDROGEN:
        r = dict(ion=name, wave=l, ev=ev)
        for epoch in ("early", "late"):
            c = scan_with(l, epoch)
            v, s = spot(c, l, places[c.name[5]])
            side = np.isfinite(s) & (((v > SIDES[0][0]) & (v < SIDES[0][1])) | ((v > SIDES[1][0]) & (v < SIDES[1][1])))
            for _ in range(3):                                          # other lines may stand in the side windows: clip them
                q = np.polyfit(v[side], s[side], 1)
                z = s - np.polyval(q, v)
                sd = 1.4826 * np.median(np.abs(z[side] - np.median(z[side])))
                side = side & (np.abs(z) < 3.5 * sd)
            m, dv = (v > WINDOW[0]) & (v < WINDOW[1]), float(np.median(np.diff(v)))
            show = (v > 700) & (v < 3900)
            r[epoch] = dict(day=c.day, flux=float(np.nansum(z[m]) * dv), err=float(sd * dv * np.sqrt(m.sum()) * np.sqrt(1 + m.sum() / max(side.sum(), 1))), v=v[show].tolist(), y=z[show].tolist())
            if epoch == "late" and name[0] == "[":
                k = (v > 1500) & (v < 3100) & np.isfinite(z)
                f = W.gaussians(v[k], z[k], np.full(k.sum(), sd), [(2290.0, 300.0, 0.9)] + ([(2100.0, 1000.0, 0.4)] if ev < 30 else []))["lines"][0]
                r |= dict(speed=f["v"], e_speed=f["e_v"], fwhm=f["fwhm"])
        r["growth"] = r["late"]["flux"] / r["early"]["flux"] if r["early"]["flux"] > 2 * r["early"]["err"] else None
        r["growth_floor"] = r["late"]["flux"] / (max(r["early"]["flux"], 0) + 2 * r["early"]["err"])
        rows.append(r)
        log(f"   {name:10s} {l:7.4f} um ({ev:5.1f} eV): " + (f"{r['speed']:.0f}+-{r['e_speed']:.0f} km/s, FWHM {r['fwhm']:.0f}; " if "speed" in r else "") + f"before {r['early']['flux']:.1e}+-{r['early']['err']:.0e}, 2025 {r['late']['flux']:.1e}+-{r['late']['err']:.0e} erg/s/cm2; " +
            (f"x{r['growth']:.1f}" if r["growth"] else f"at least x{r['growth_floor']:.0f}"))
    high = [r for r in rows if r["ev"] > 30 and r["ion"][0] == "["]
    v = np.array([r["speed"] for r in high])
    out = dict(place=places, lines=rows, speed=float(np.median(v)), scatter=float(v.std(ddof=1)), n_high=len(high))
    log(f"   {len(high)} lines of highly ionised atoms at {out['speed']:.0f} km/s (scatter {out['scatter']:.0f}); place E {places['g'][0]:+.3f} N {places['g'][1]:+.3f} (near infrared), E {places['c'][0]:+.3f} N {places['c'][1]:+.3f} (mid infrared)")
    return out


# --- 4. Where in space? -----------------------------------------------------------------------------------
SHELL = [("[Fe II]", 1.643998), ("[Fe II]", 5.340169), ("[Ar II]", 6.985274), ("[S IV]", 10.5105), ("[Ca IV]", 3.20680), ("[Ar VI]", 4.52920), ("[Ca V]", 4.15850)]


def slices(line: float, epoch: str, step: float = 250.0, lo: float = 900.0, hi: float = 3700.0) -> tuple[float, np.ndarray]:
    """Place of the bright spot in one slice of speed after the other: speed, east, north, error."""
    c = scan_with(line, epoch)
    v = c.velocity(line)
    w = (v > -6500) & (v < 6500)
    d, v = c.data[w], v[w]
    free = ((v > -6200) & (v < -4300)) | ((v > 4600) & (v < 6200))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)                # pixels outside the field are empty
        base = np.nanmedian(d[free], 0) if free.sum() > 3 else np.nanpercentile(d, 20, 0)
    E, Nn = np.meshgrid(c.e, c.n)
    out = []
    for a in np.arange(lo, hi, step):
        m = (v >= a) & (v < a + step)
        if m.sum() < 2:
            continue
        cube = np.nan_to_num(d[m] - base)
        img, at = cube.mean(0), (-0.47, -0.53)
        for _ in range(4):
            near = np.hypot(E - at[0], Nn - at[1]) < 0.30 + 0.012 * line
            f = W.fit_spot(E[near], Nn[near], img[near], start=at)
            moved = np.hypot(f["e"] - at[0], f["n"] - at[1])
            at = (f["e"], f["n"])
            if moved < 0.01:
                break
        here = np.hypot(E - at[0], Nn - at[1]) < 0.25
        light = np.clip([(q * here).sum() for q in cube], 0, None)
        noise = np.std(img[np.hypot(E, Nn) > 1.25])
        if f["fwhm"] < 0.32 + 0.035 * line and f["err"] < 0.02 and f["peak"] > 6 * noise and light.sum() > 0:
            out.append((float((v[m] * light).sum() / light.sum()), f["e"], f["n"], f["err"]))
    return c.day, np.array(out)


def shell(log=print) -> dict:
    """Distance from the explosion, slice by slice; and the same sum turned round: which distance to the supernova makes
    every slice of a line equally far from the explosion?"""
    def solve(p, day, move=(0.0, 0.0)):
        r2, s = (p[:, 1] + move[0]) ** 2 + (p[:, 2] + move[1]) ** 2, np.hypot(p[:, 3], 0.012)
        z = p[:, 0] * day / (C.kms_per_mas_day() * 1e3)
        f = least_squares(lambda x: (np.sqrt(r2 + (z * x[1]) ** 2) - x[0]) / s, [0.8, 1.0])
        e = np.sqrt(np.diag(np.linalg.inv(f.jac.T @ f.jac)))
        return float(C.DISTANCE_KPC / f.x[1]), float(C.DISTANCE_KPC * e[1] / f.x[1] ** 2)

    rows, moved = [], []
    for name, l in SHELL:
        for epoch in ("early", "late"):
            day, p = slices(l, epoch)
            if len(p) < 4:
                continue
            q = [in_space(e, n, v, day) for v, e, n, _ in p]
            r = np.array([k["radius"] for k in q])
            far, e_far = solve(p, day)
            moved.append([solve(p, day, m)[0] for m in ((0.02, 0), (-0.02, 0), (0, 0.02), (0, -0.02))])
            rows.append(dict(ion=name, wave=l, epoch=epoch, day=day, v=p[:, 0].tolist(), e=p[:, 1].tolist(), n=p[:, 2].tolist(), radius=r.tolist(), mean=float(r.mean()), scatter=float(r.std(ddof=1)),
                             height=[k["height"] for k in q], speed=float(np.mean([k["speed"] for k in q])), distance=far, e_distance=e_far))
            t = rows[-1]
            log(f"   {name:8s}{l:7.3f} um day {day:.0f}: {len(p)} slices, {t['v'][0]:.0f} to {t['v'][-1]:.0f} km/s, {t['mean']:.3f}+-{t['scatter']:.3f} arcsec from the explosion ({t['speed']:.0f} km/s); distance if on one shell {t['distance']:.1f}+-{t['e_distance']:.1f} kpc")
    w = np.array([1 / t["e_distance"] ** 2 for t in rows])
    d = np.array([t["distance"] for t in rows])
    mean = float((w * d).sum() / w.sum())
    late, early = [t for t in rows if t["epoch"] == "late"], [t for t in rows if t["epoch"] == "early"]
    out = dict(rows=rows, late=[min(t["mean"] for t in late), max(t["mean"] for t in late)], early=[min(t["mean"] for t in early), max(t["mean"] for t in early)], distance=mean, e_distance=float(1 / np.sqrt(w.sum())), spread=float(np.sqrt((w * (d - mean) ** 2).sum() / w.sum())))
    shifted = (w @ np.array(moved)) / w.sum() - mean
    out["e_place"] = float(np.hypot(np.abs(shifted[:2]).max(), np.abs(shifted[2:]).max()))
    log(f"   all together: {mean:.1f} kpc, formal error {out['e_distance']:.1f}, scatter between lines {out['spread']:.1f}, if the cubes were misplaced by 0.02 arcsec {out['e_place']:.1f}")
    return out


def run(log=print) -> dict:
    out = dict(twins=twins(log), muse=muse_knots(log), infrared=infrared(log), shell=shell(log))
    c = scan("g395h", "2025")
    p, v = out["infrared"]["place"]["g"], out["infrared"]["speed"]
    knots = {k: dict(e=q["e"], n=q["n"]) for k, q in out["muse"]["knots"].items()} | {"3": dict(e=p[0], n=p[1])}
    w = np.array([O3, O3_TWIN]) * 1e4 * (1 + (np.array([[2240.0], [2430.0]]) + C.V_SYSTEM) / C.C_KMS)
    share = float(np.mean((THEORY * passes(w[:, 0]) + passes(w[:, 1])) / (THEORY + 1)))
    out["knot3"] = dict(e=p[0], n=p[1], v=v, day=c.day, share=share, **in_space(p[0], p[1], v, c.day))
    log(f"knot 3, September 2025: E {p[0]:+.3f} N {p[1]:+.3f}, {v:.0f} km/s; {out['knot3']['radius']:.3f} arcsec from the explosion, i.e. {out['knot3']['speed']:.0f} km/s in all; Hubble's filter passes {share:.0%} of its oxygen pair")
    out["hubble"] = tracks(knots, log)
    # do the lines of knot 1 explain Hubble's new light of that time?
    o, day1 = json.loads((C.WORK / "southwest.json").read_text())["O"], out["muse"]["day"]
    seen = float(np.interp(day1, o["day"], o["excess"])) * southwest.line_width("F502N", 5008.24)
    q = out["muse"]["knots"]["1"]
    out["explained"] = float(q["flux"] * (1 + 1 / THEORY) * q["share"] / seen)
    log(f"   in spring 2023 the oxygen pair of knot 1 accounts for {out['explained']:.0%} of the new light in Hubble's filter ({out['muse']['core']:.0%} of a star's light in MUSE's sharp core)")
    OUT.write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    run()
