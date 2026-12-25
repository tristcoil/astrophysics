"""Something at the centre glows: Webb's spectra of the innermost debris.

An "integral-field" spectrograph takes a spectrum at every point of a small image. The result is a cube: two
directions on the sky and one of wavelength. Two lines of argon shine from one compact spot near the centre, shifted
to the blue. Here we
    1. place each cube on Hubble's (Gaia's) sky with the ring that both telescopes see,
    2. remove the smooth continuum from the spectrum of every pixel,
    3. remove the line of the diffuse gas around the supernova, which sits at 0 km/s,
    4. measure what is left at the centre: velocity, width, brightness, position.
Velocities are relative to the ring's own gas, which recedes from us at 287 km/s.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from astropy.io import fits
from scipy import ndimage as ndi
from scipy.optimize import least_squares

import combine as M
import config as C
import grid
import mosaics

AR6, AR2, S4 = 4.5292, 6.985274, 10.510521                 # micron, in vacuum: [Ar VI], [Ar II], [S IV]
BR_ALPHA = 4.05226                                          # hydrogen: traces the ring's hot spots as H-alpha does
LINES = {"nirspec": AR6, "miri": AR2, "miri2": S4}
OUT = C.WORK / "webb.json"
PARTNER = {"nirspec_2022": "2022-09-05", "nirspec_2024": "2024-02-27", "nirspec_2025": "2025-08-31", "nirspec_2025m": "2025-08-31",
           "miri_2022": "2022-09-05", "miri_2023": "2023-09-23", "miri_2025": "2025-08-31"}         # the Hubble visit nearest in time
CENTRE_ERROR = 0.012                       # arcsec: how well the ring's middle marks the place of the explosion (per axis)


@dataclass
class Cube:
    name: str
    day: float
    wave: np.ndarray                       # micron
    data: np.ndarray                       # MJy/sr
    err: np.ndarray
    e: np.ndarray                          # east offset (arcsec) of each column from the grid's centre, by the header
    n: np.ndarray                          # north offset of each row
    scale: float                           # arcsec per pixel

    def velocity(self, line: float) -> np.ndarray:
        return (self.wave / line - 1) * C.C_KMS - C.V_SYSTEM


def load(name: str, window: int = 1) -> Cube:
    with fits.open(C.JWST / f"{name}.fits") as h:
        p, q = h[0].header, h["SCI", window].header
        d, s, bad = h["SCI", window].data.astype(float), h["ERR", window].data.astype(float), h["DQ", window].data
    nz, ny, nx = d.shape
    wave = q["CRVAL3"] + (np.arange(nz) + 1 - q["CRPIX3"]) * q["CDELT3"]
    day = C.day_of(p["EXPMID"])
    e0, n0 = sky_offset(q["CRVAL1"], q["CRVAL2"], C.year_of(day))
    scale = q["CDELT2"] * 3600
    e = e0 - (np.arange(nx) + 1 - q["CRPIX1"]) * scale
    n = n0 + (np.arange(ny) + 1 - q["CRPIX2"]) * scale
    d = np.where((bad & 1).astype(bool) | ~np.isfinite(d) | (d == 0), np.nan, d)
    return Cube(name, day, wave, d, s, e, n, scale)


def sky_offset(ra: float, dec: float, year: float) -> tuple[float, float]:
    """East, north (arcsec) of a sky position in the frame that moves with the Cloud."""
    motion = mosaics.stars_and_motion()[1]
    e, n = grid.tangent(np.array([ra]), np.array([dec]))
    dt = year - C.EPOCH0
    return float(e[0]) - motion[0] * dt / 1e3, float(n[0]) - motion[1] * dt / 1e3


def line_map(c: Cube, line: float, lo: float, hi: float, side: tuple = ((-2500, -1500), (1500, 2500))) -> np.ndarray:
    """Image of a line between two velocities after a straight continuum, fitted at the sides, is taken away."""
    v = c.velocity(line)
    d = subtract_continuum(c, line, side)[0]
    m = (v >= lo) & (v <= hi)
    whole = np.isfinite(c.data[m]).all(0)                   # part of the field falls into the gap between two detectors
    return np.where(whole, np.nansum(d[m], 0), np.nan)


def subtract_continuum(c: Cube, line: float, side) -> tuple[np.ndarray, np.ndarray]:
    v = c.velocity(line)
    m = np.zeros(len(v), bool)
    for a, b in side:
        m |= (v >= a) & (v <= b)
    x = v / 1e3
    y = np.where(np.isfinite(c.data), c.data, 0.0)
    w = np.isfinite(c.data) & m[:, None, None]
    s0, s1, s2 = w.sum(0), (w * x[:, None, None]).sum(0), (w * (x**2)[:, None, None]).sum(0)
    t0, t1 = (w * y).sum(0), (w * y * x[:, None, None]).sum(0)
    det = s0 * s2 - s1**2
    with np.errstate(all="ignore"):
        a, b = (t0 * s2 - t1 * s1) / det, (s0 * t1 - s1 * t0) / det
    fit = a + b * x[:, None, None]
    return c.data - fit, fit


# --- Position ----------------------------------------------------------------------------------------
@lru_cache(maxsize=16)
def _hubble(epoch: str, band: str, box: int = 170) -> np.ndarray:
    img = M.load(epoch, band)
    c = C.NPIX // 2
    d = img[c - box:c + box, c - box:c + box]
    return np.where(np.isfinite(d), d, np.nanmedian(img)) - np.nanmedian(img)


def hubble_view(epoch: str, band: str, c: Cube, sigma: float, shift=(0.0, 0.0)) -> np.ndarray:
    """What Hubble's image looks like with Webb's blur and pixels, if Webb's header is off by `shift` (arcsec)."""
    d = _hubble(epoch, band)
    b = ndi.uniform_filter(ndi.gaussian_filter(d, sigma / C.SCALE), c.scale / C.SCALE)
    E, N = np.meshgrid(c.e + shift[0], c.n + shift[1])
    o = C.NPIX // 2 - d.shape[0] // 2
    return ndi.map_coordinates(b, [grid.MID + N / C.SCALE - o, grid.MID - E / C.SCALE - o], order=3)


def register(c: Cube, img: np.ndarray, epoch: str, band: str, start: tuple[float, float], order: int = 2) -> dict:
    """Offset of the cube's header from Hubble's frame: shift and blur Hubble's ring until it matches.

    `img` must show the same thing as Hubble's red image, gas that a shock has just passed: Brackett alpha, or the
    ring's own argon. (The warm dust does not do: its ring is some 15% wider and lopsided.)
    The two images do not show quite the same light, so the ratio between them may vary smoothly around the ring
    (a Fourier series of the given order). `start`: a first guess, from Star 3."""
    E, N = np.meshgrid(c.e + start[0], c.n + start[1])
    r = np.hypot(E / 0.80, N / 0.60)
    m = (r > 0.70) & (r < 1.45) & (np.hypot(E - 1.48, N + 0.78) > 0.45) & np.isfinite(img)
    t = np.arctan2(N / 0.73, E)[m]
    d = img[m] / np.std(img[m])
    waves = [np.ones_like(t)] + [f(k * t) for k in range(1, order + 1) for f in (np.cos, np.sin)]

    def misfit(p):
        h = hubble_view(epoch, band, c, p[2], p[:2])[m]
        A = np.stack([h / h.std() * w for w in waves] + [np.ones_like(h)], 1)
        x, *_ = np.linalg.lstsq(A, d, rcond=None)
        return A @ x - d

    s = None
    for a in (-0.08, 0.0, 0.08):                              # several starting points: the misfit has side valleys
        for b in (-0.08, 0.0, 0.08):
            q = least_squares(misfit, [start[0] + a, start[1] + b, 0.09], x_scale=0.01, diff_step=1e-2,
                              bounds=([start[0] - 0.25, start[1] - 0.25, 0.01], [start[0] + 0.25, start[1] + 0.25, 0.3]))
            s = q if s is None or q.cost < s.cost else s
    cov = np.linalg.pinv(s.jac.T @ s.jac) * 2 * s.cost / max(m.sum() - 9, 1)
    return dict(e=float(s.x[0]), n=float(s.x[1]), blur=float(s.x[2]), err=float(np.sqrt(0.5 * (cov[0, 0] + cov[1, 1]))), misfit=float(np.std(s.fun)), pixels=int(m.sum()))


def star_offset(c: Cube, where=(1.48, -0.78), search: float = 0.7, reach: float = 0.35) -> dict:
    """The same offset from one star: Star 3, whose place is known from Gaia."""
    from gaia import comoving
    g, motion = mosaics.stars_and_motion()
    e, n, _ = comoving(g, C.year_of(c.day), motion[:2])
    k = int(np.argmin(np.hypot(e - where[0], n - where[1])))
    img = np.nanmedian(c.data, 0)
    ok = np.isfinite(img)
    E, N = np.meshgrid(c.e, c.n)
    # sharp things only: the ring's own light is broad
    sharp = np.where(ok, img, 0) - ndi.median_filter(np.where(ok, img, 0), 9)
    near = (np.hypot(E - e[k], N - n[k]) < search) & ndi.binary_erosion(ok, iterations=2) & (np.hypot(E, N) > 0.95)
    j = np.argmax(np.where(near, sharp, -np.inf))
    e1, n1 = E.ravel()[j], N.ravel()[j]
    m = (np.hypot(E - e1, N - n1) < reach) & ok
    f = fit_spot(E[m], N[m], img[m], start=(e1, n1))
    return dict(e=float(e[k] - f["e"]), n=float(n[k] - f["n"]), err=f["err"], fwhm=f["fwhm"], whole=bool(m.sum() > 0.97 * np.pi * (reach / c.scale) ** 2))


def fit_spot(E, N, d, start=(0.0, 0.0), w=None, slope: bool = True) -> dict:
    """A round Gaussian on a (sloping) background: place, width and total."""
    s0 = float(np.ptp(d)) or 1.0
    w = np.ones_like(d) if w is None else w

    def model(p):
        r2 = (E - p[0]) ** 2 + (N - p[1]) ** 2
        cols = [np.exp(-0.5 * r2 / p[2] ** 2), np.ones_like(E)] + ([E - start[0], N - start[1]] if slope else [])
        A = np.stack(cols, 1) * w[:, None]
        x, *_ = np.linalg.lstsq(A, d * w, rcond=None)
        return A @ x, x

    s = least_squares(lambda p: (model(p)[0] - d * w) / s0, [start[0], start[1], 0.09], x_scale=0.02, diff_step=1e-2,
                      bounds=([start[0] - 0.3, start[1] - 0.3, 0.03], [start[0] + 0.3, start[1] + 0.3, 0.4]))
    x = model(s.x)[1]
    cov = np.linalg.pinv(s.jac.T @ s.jac) * 2 * s.cost / max(len(d) - 7, 1)
    return dict(e=float(s.x[0]), n=float(s.x[1]), fwhm=float(s.x[2] * 2.3548), peak=float(x[0]), base=float(x[1]), err=float(np.sqrt(0.5 * (cov[0, 0] + cov[1, 1]))))


# --- The source's own spectrum -------------------------------------------------------------------------
def point_spectrum(c: Cube, e: np.ndarray, n: np.ndarray, at: tuple[float, float], fwhm: float, reach: float, order: int = 2) -> tuple[np.ndarray, np.ndarray]:
    """Light of an unresolved source at `at`, channel by channel (MJy/sr x arcsec^2 -> later flux).

    In each wavelength channel the neighbourhood is modelled as the source's blurred image plus a smooth background (a
    parabola on the sky). Dust, starlight, the ring's halo and the diffuse gas are smooth on this scale, so
    they go into the background, whatever their spectrum; only a point stays in the source."""
    E, N = np.meshgrid(e, n)
    r2 = (E - at[0]) ** 2 + (N - at[1]) ** 2
    m = r2 < reach**2
    x, y = (E[m] - at[0]) / reach, (N[m] - at[1]) / reach
    s = fwhm / 2.3548
    cols = [np.exp(-0.5 * r2[m] / s**2), np.ones_like(x), x, y] + ([x * x, x * y, y * y] if order > 1 else [])
    A = np.stack(cols, 1)
    out, err = np.full(len(c.wave), np.nan), np.full(len(c.wave), np.nan)
    for k in range(len(c.wave)):
        d = c.data[k][m]
        ok = np.isfinite(d)
        if ok.mean() < 0.9:
            continue
        for _ in range(3):
            q, *_ = np.linalg.lstsq(A[ok], d[ok], rcond=None)
            z = d - A @ q
            sd = 1.4826 * np.median(np.abs(z[ok] - np.median(z[ok]))) + 1e-12
            new = np.isfinite(d) & (np.abs(z) < 5 * sd)
            if (new == ok).all() or new.sum() < 0.8 * ok.sum():
                break
            ok = new
        cov = np.linalg.inv(A[ok].T @ A[ok]) * (z[ok] ** 2).sum() / max(ok.sum() - A.shape[1], 1)
        area = 2 * np.pi * s * s                                       # arcsec^2 under a unit Gaussian
        out[k], err[k] = q[0] * area, np.sqrt(cov[0, 0]) * area
    return out, err


ARCSEC2_SR = (np.pi / 180 / 3600) ** 2


def to_flux(c: Cube, s: np.ndarray) -> np.ndarray:
    """MJy/sr x arcsec^2 per channel -> erg/s/cm^2 per micron."""
    return s * 1e6 * 1e-23 * ARCSEC2_SR * C.C_KMS * 1e9 / c.wave**2


def luminosity(flux: float, distance_kpc: float = C.DISTANCE_KPC) -> float:
    return flux * 4 * np.pi * (distance_kpc * C.KPC_CM) ** 2


def gaussians(v: np.ndarray, y: np.ndarray, err: np.ndarray, start: list[tuple[float, float, float]], bounds: tuple | None = None) -> dict:
    """Sum of Gaussians (centre, FWHM, peak) on a straight base."""
    k = len(start)
    top = float(np.nanmax(y))
    x0 = np.r_[[q for s in start for q in (s[0], s[1], s[2])], 0.0, 0.0]

    def f(p):
        m = p[3 * k] + p[3 * k + 1] * v / 1e3
        for j in range(k):
            m = m + p[3 * j + 2] * np.exp(-0.5 * ((v - p[3 * j]) / (p[3 * j + 1] / 2.3548)) ** 2)
        return m * top

    lo = np.r_[[q for s in start for q in (s[0] - 250, 30.0, -0.2)], -5, -5]
    hi = np.r_[[q for s in start for q in (s[0] + 250, 1200.0, 5.0)], 5, 5]
    w = 1 / np.maximum(err, np.nanmedian(err) * 0.3)
    s = least_squares(lambda p: (f(p) - y) * w, x0, x_scale=np.r_[[20, 20, 0.1] * k, 0.1, 0.1], bounds=(lo, hi))
    chi2 = 2 * s.cost / max(len(v) - len(x0), 1)
    cov = np.linalg.pinv(s.jac.T @ s.jac) * max(chi2, 1.0)
    e = np.sqrt(np.diag(cov))
    lines = [dict(v=float(s.x[3 * j]), e_v=float(e[3 * j]), fwhm=float(s.x[3 * j + 1]), e_fwhm=float(e[3 * j + 1]), peak=float(s.x[3 * j + 2] * top),
                  area=float(s.x[3 * j + 2] * top * s.x[3 * j + 1] * 1.0645), e_area=float(np.hypot(e[3 * j + 2] / max(s.x[3 * j + 2], 1e-9), e[3 * j + 1] / s.x[3 * j + 1]) * s.x[3 * j + 2] * top * s.x[3 * j + 1] * 1.0645)) for j in range(k)]
    return dict(lines=lines, chi2=float(chi2), model=f(s.x), base=(s.x[3 * k] + s.x[3 * k + 1] * v / 1e3) * top)


def side_windows(kind: str) -> tuple:
    """Velocities (km/s) free of the source's line, for the continuum."""
    return ((-1060, -660), (300, 700)) if kind == "nirspec" else ((-1060, -700), (700, 1060))


def place(name: str) -> dict:
    """Where the source sits relative to the ring's centre; repeated with different comparison images and allowances."""
    kind = name.split("_")[0]
    c = load(name, 1)
    line, v = LINES[kind], c.velocity(LINES[kind])
    d, _ = subtract_continuum(c, line, side_windows(kind))
    m = (v > -420) & (v < -120)
    q = np.where(np.isfinite(c.data[m]).all(0), np.nansum(d[m], 0), np.nan)
    E, N = np.meshgrid(c.e, c.n)
    if kind == "nirspec":                                          # the ring in Brackett alpha
        other = load(name, 2)
        ring = line_map(other, BR_ALPHA, -600, 600)
        s = star_offset(c)
        start = (s["e"], s["n"])
    else:                                                          # the ring in argon
        other, ring = c, line_map(c, line, -600, 600, side_windows(kind))
        j = int(np.nanargmax(np.where(np.hypot(E, N) < 0.6, q, np.nan)))
        start = (0.045 - E.ravel()[j], -0.035 - N.ravel()[j])
    tries = []
    for band in "RB":
        for order in (1, 2, 3):
            r = register(other, ring, PARTNER[name], band, start, order)
            near = np.hypot(E + r["e"], N + r["n"]) < (0.45 if kind == "nirspec" else 0.5)
            f = fit_spot((E + r["e"])[near], (N + r["n"])[near], q[near])
            tries.append(dict(band=band, order=order, shift=(r["e"], r["n"]), e=f["e"], n=f["n"], fwhm=f["fwhm"], err=float(np.hypot(r["err"], f["err"])), misfit=r["misfit"]))
    e, n = np.array([t["e"] for t in tries]), np.array([t["n"] for t in tries])
    pick = [t for t in tries if t["band"] == "R" and t["order"] == 2][0]
    spread = float(np.hypot(e.std(ddof=1), n.std(ddof=1)) / np.sqrt(2))
    return dict(e=float(np.median(e)), n=float(np.median(n)), err=float(np.hypot(spread, np.median([t["err"] for t in tries]))), fwhm=pick["fwhm"],
                shift=(float(np.median([t["shift"][0] for t in tries])), float(np.median([t["shift"][1] for t in tries]))), tries=tries)


def line_profile(name: str, shift: tuple[float, float], at: tuple[float, float], fwhm: float) -> dict:
    """The source's own spectrum around its line, and one or two Gaussians through it."""
    kind = name.split("_")[0]
    c = load(name, 1)
    line, v = LINES[kind], c.velocity(LINES[kind])
    s, e = point_spectrum(c, c.e + shift[0], c.n + shift[1], at, fwhm, 0.45 if kind == "nirspec" else 0.55 if kind == "miri" else 0.7)
    k = line / C.C_KMS                                              # micron per km/s
    y, dy = to_flux(c, s) * k, to_flux(c, e) * k
    z = (v > -1000) & (v < 800) & np.isfinite(y)
    two = gaussians(v[z], y[z], dy[z], [(-255, 110, 0.8), (-170, 380, 0.4)]) if kind != "miri2" else None
    one = gaussians(v[z], y[z], dy[z], [(-255, 140, 1.0)])
    best = two if two and one["chi2"] > 1.3 * two["chi2"] else one
    lines = best["lines"]
    show = (v > -1600) & (v < 1300)
    return dict(v=v[show].tolist(), flux=y[show].tolist(), err=dy[show].tolist(), fit_v=v[z].tolist(), fit=best["model"].tolist(), base=best["base"].tolist(), chi2=best["chi2"], step=float(np.median(np.diff(v))),
                lines=[q | dict(lum=luminosity(q["area"]), e_lum=luminosity(q["e_area"])) for q in lines], total=float(sum(luminosity(q["area"]) for q in lines)),
                significance=float(max(q["area"] / max(q["e_area"], 1e-40) for q in lines)))


def run(log=print, force: bool = False) -> dict:
    done = json.loads(OUT.read_text())["cubes"] if OUT.exists() and not force else {}
    for name in C.CUBES:
        if name in done:
            continue
        kind, year = name.split("_")
        day = load(name, 1).day
        if kind != "miri2":
            p = place(name)
            done[name] = dict(day=day, line=LINES[kind], place=p, **line_profile(name, p["shift"], (p["e"], p["n"]), p["fwhm"]))
        else:                                                         # too faint a ring to be placed by itself: same exposure as channel 1
            p = done[f"miri_{year}"]["place"]
            done[name] = dict(day=day, line=S4, **line_profile(name, p["shift"], (p["e"], p["n"]), p["fwhm"] * S4 / AR2))
        OUT.write_text(json.dumps(dict(cubes=done), indent=1))
        q = done[name]
        log(f"{name} (day {day:.0f}): " + (f"E {q['place']['e'] * 1e3:+.0f} N {q['place']['n'] * 1e3:+.0f} +-{q['place']['err'] * 1e3:.0f} mas; " if "place" in q else "") +
            "; ".join(f"v {a['v']:.0f}+-{a['e_v']:.0f} FWHM {a['fwhm']:.0f} L {a['lum'] / 1e30:.2f}+-{a['e_lum'] / 1e30:.2f}e30" for a in q["lines"]))
    # one source, coasting since the explosion: angle / age is the same at all dates
    pl = [q for q in done.values() if "place" in q]
    k = C.kms_per_mas_day()
    ve, vn = (np.array([q["place"][x] * 1e3 / q["day"] * k for q in pl]) for x in "en")
    n = len(pl)
    centre = CENTRE_ERROR * 1e3 / 13500 * k
    across = dict(east=float(ve.mean()), north=float(vn.mean()), e_east=float(np.hypot(ve.std(ddof=1) / np.sqrt(n), centre)), e_north=float(np.hypot(vn.std(ddof=1) / np.sqrt(n), centre)), scatter=[float(ve.std(ddof=1)), float(vn.std(ddof=1))])
    core = [q["lines"][0] for q in pl if len(q["lines"]) > 1 or q["line"] == AR2] or [q["lines"][0] for q in pl]
    w = np.array([1 / (a["e_v"] ** 2 + 3.0**2) for a in core])                # 3 km/s: wavelength calibration
    radial = float((w * np.array([a["v"] for a in core])).sum() / w.sum())
    sky = float(np.hypot(across["east"], across["north"]))
    e_sky = float(np.hypot(across["east"] * across["e_east"], across["north"] * across["e_north"]) / sky)
    kick = float(np.hypot(sky, radial))
    res = dict(cubes=done, across=across, sky=sky, e_sky=e_sky, radial=radial, e_radial=float(max(np.std([a["v"] for a in core], ddof=1) / np.sqrt(len(core)), 3.0)), kick=kick, e_kick=float(sky * e_sky / kick))
    OUT.write_text(json.dumps(res, indent=1))
    log(f"across the sky {sky:.0f}+-{e_sky:.0f} km/s (E {across['east']:+.0f}, N {across['north']:+.0f}), along the line of sight {radial:.0f}; together {kick:.0f}+-{res['e_kick']:.0f} km/s")
    return res


if __name__ == "__main__":
    run()
