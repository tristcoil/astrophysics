"""The ring's ultraviolet emission lines in IUE's spectra, 1987-1994.

IUE's aperture (10" x 20") held the supernova, the ring and two bright blue neighbours, Stars 2 and 3. The neighbours
supply nearly all the light shortward of 1700 A, so every spectrum is fitted as

    (Stars 2+3, from spectra without ring lines) x (a gentle slope) + a smooth remainder of the supernova + the lines

The template is the mean of the spectra of days 8-75, before the ring lit up, and of days 1950-2600, when it had
faded. The aperture turns by about one degree a day, so the neighbours wander across it and their spectrum shifts by
up to two pixels with a period of one year. The ring sits in the middle of the aperture and does not. So every
spectrum gets two shifts: one for the neighbours, from their absorption lines, and one for the ring's lines.
"""

from __future__ import annotations

import csv
import warnings

import numpy as np
from astropy.io import fits

import config as C

SKIP = ("ECH", "NEAR", "STAR", "SK-", "BKGRD", "-EC")          # pointings next to the supernova, or at other stars
# Vacuum wavelengths (A) and shares of the members of each multiplet; the window in which the line is fitted.
LINES = {
    "N V 1240": ([(1238.82, 0.60), (1242.80, 0.40)], (1230.0, 1252.0)),
    "N IV] 1486": ([(1483.32, 0.5), (1486.50, 0.5)], (1462.0, 1512.0)),
    "He II 1640": ([(1640.42, 1.0)], (1618.0, 1657.0)),
    "O III] 1666": ([(1660.81, 0.28), (1666.15, 0.72)], (1650.0, 1690.0)),
    "N III] 1750": ([(1746.82, 0.05), (1748.65, 0.12), (1749.67, 0.45), (1752.16, 0.28), (1753.99, 0.10)], (1722.0, 1782.0)),
    "C III] 1909": ([(1906.68, 0.5), (1908.73, 0.5)], (1884.0, 1932.0)),
}
QUIET = [(1245, 1478), (1496, 1630), (1674, 1735)]             # where the template alone must fit (shift and scale)


def load() -> list[dict]:
    """All large-aperture spectra centred on the supernova, in order of date."""
    out = []
    with open(C.HERE / "iue_spectra.csv", newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["aperture"] == "LARGE" and not any(k in r["target"].upper() for k in SKIP)]
    for r in rows:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with fits.open(C.IUE / f"{r['name'].lower()}.mxlo") as h:
                q, t = h[0].header, h[1].data
                i = [k for k in range(len(t)) if t["APERTURE"][k].strip() == "LARGE"]
                if not i or not q.get("LJD-MID"):
                    continue
                s = t[i[0]]
                n = int(s["NPOINTS"])
                w = float(s["WAVELENGTH"]) + float(s["DELTAW"]) * np.arange(n)
                out.append(dict(name=r["name"], day=C.day_of(float(q["LJD-MID"]) - 2400000.5), minutes=float(q["LEXPTIME"]) / 60,
                                w=w, f=s["FLUX"][:n].astype(float), s=s["SIGMA"][:n].astype(float), q=s["QUALITY"][:n].astype(int)))
    out.sort(key=lambda s: s["day"])
    return out


def _good(s: dict) -> np.ndarray:
    # negative quality flags: saturated pixels, extrapolated calibration, reseau marks, cosmic rays
    return np.isfinite(s["f"]) & (s["s"] > 0) & (s["q"] > -129)


def _shifted(w, tw, tf, shift):
    return np.interp(w - shift, tw, tf)


def align(s: dict, tw: np.ndarray, tf: np.ndarray) -> tuple[float, float]:
    """Shift (A) of a spectrum against the template from its interstellar and stellar absorption lines; its scale."""
    m = _good(s) & np.any([(s["w"] > a) & (s["w"] < b) for a, b in QUIET], 0)
    w, f, e = s["w"][m], s["f"][m], s["s"][m]
    x = (w - 1450) / 250
    best = (np.inf, 0.0, 1.0)
    for d in np.arange(-6.0, 6.01, 0.1):
        T = _shifted(w, tw, tf, d)
        A = np.stack([T, T * x], 1)
        p, *_ = np.linalg.lstsq(A / e[:, None], f / e, rcond=None)
        r = (f - A @ p) / e
        c = np.minimum(r**2, 9).sum()
        if c < best[0]:
            best = (c, d, p[0])
    return best[1], best[2]


def template(spec: list[dict], early=(8.0, 75.0), late=(1950.0, 2600.0), rounds: int = 3) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Mean spectrum of Stars 2 and 3, from spectra taken before the ring lit up and after it had faded."""
    use = [s for s in spec if (early[0] < s["day"] < early[1] or late[0] < s["day"] < late[1]) and s["minutes"] > 100
           and np.median(s["f"][(s["w"] > 1400) & (s["w"] < 1480)]) > 3e-14]
    tw = np.arange(1150.0, 1978.0, 0.4)
    tf = np.interp(tw, use[0]["w"], use[0]["f"])
    for _ in range(rounds):
        stack = []
        for s in use:
            d, k = align(s, tw, tf)
            g = _good(s)
            stack.append(np.interp(tw + d, s["w"][g], s["f"][g]) / k)
        tf = np.median(stack, 0)
    return tw, tf, [s["name"] for s in use]


CURVED = ("N III] 1750", "C III] 1909")        # here the supernova's own broad features need a parabola, elsewhere a slope


def _solve(s: dict, tw, tf, name: str, at: float, fwhm: float):
    """Best line flux for a line displaced by `at` (A) from its catalogue wavelength -> flux, error, chi2, points."""
    members, (lo, hi) = LINES[name]
    z = 1 + C.V_SYSTEM / C.C_KMS
    w0 = sum(l * a for l, a in members) * z
    g = _good(s)
    m = (s["w"] > lo) & (s["w"] < hi)
    core = m & (np.abs(s["w"] - w0) < 6)
    if core.sum() < 4 or not g[core].all() or (g & m).sum() < 10:
        return np.nan, np.nan, np.nan, 0
    m &= g
    w, f, e = s["w"][m], s["f"][m], s["s"][m]
    sig = fwhm / 2.3548
    G = sum(a * np.exp(-0.5 * ((w - l * z - at) / sig) ** 2) for l, a in members) / (np.sqrt(2 * np.pi) * sig)
    x = (w - w0) / (hi - lo) * 2
    unit = np.median(np.abs(f))
    # the neighbours' level comes from the whole spectrum; whatever else shines is a straight line or a parabola
    cols = [G * 1e-13, np.ones_like(x) * unit, x * unit] + ([x**2 * unit] if name in CURVED else [])
    A = np.stack(cols, 1) / e[:, None]
    y = (f - s["scale"] * _shifted(w, tw, tf, s["shift"])) / e
    p, *_ = np.linalg.lstsq(A, y, rcond=None)
    r = y - A @ p
    return float(p[0]) * 1e-13, float(np.sqrt(np.linalg.inv(A.T @ A)[0, 0])) * 1e-13, float(r @ r), len(w)


def line_shift(s: dict, tw, tf, fwhm: float, spread: float = 1.0) -> float:
    """Displacement of the ring's lines (A), one number per spectrum: the best fit to all six lines together, held near
    zero by the pointing's usual scatter (`spread`)."""
    grid = np.arange(-4.0, 4.01, 0.2)
    tot = np.zeros(len(grid))
    for n in LINES:
        c = np.array([_solve(s, tw, tf, n, d, fwhm)[2] for d in grid])
        if np.isfinite(c).all():
            k = max(c.min() / 10.0, 1.0)
            tot += c / k
    return float(grid[np.argmin(tot + (grid / spread) ** 2)])


def measure(s: dict, tw, tf, name: str, fwhm: float = 6.0) -> tuple[float, float, float]:
    """Flux of one line (erg/s/cm^2), its error, and the reduced chi^2 of the fit. nan if saturated or missing."""
    f, e, c, n = _solve(s, tw, tf, name, s["move"], fwhm)
    if not n:
        return np.nan, np.nan, np.nan
    red = c / max(n - (4 if name in CURVED else 3), 1)
    return f, e * np.sqrt(max(red, 1.0)), red


def light_curves(spec: list[dict] | None = None, minutes: float = 55.0, fwhm: float = 6.0) -> dict:
    """Flux of every line in every spectrum after day 8."""
    spec = spec or load()
    tw, tf, used = template(spec)
    rows = [s for s in spec if s["day"] > 8 and s["minutes"] >= minutes]
    for s in rows:
        s["shift"], s["scale"] = align(s, tw, tf)
    rows = [s for s in rows if 0.6 < s["scale"] < 1.6]          # the target was in the aperture
    for s in rows:
        s["move"] = line_shift(s, tw, tf, fwhm)
    out = dict(name=[s["name"] for s in rows], day=np.array([s["day"] for s in rows]), minutes=np.array([s["minutes"] for s in rows]),
               shift=np.array([s["shift"] for s in rows]), scale=np.array([s["scale"] for s in rows]), move=np.array([s["move"] for s in rows]),
               template=(tw, tf), used=used, lines={})
    for n in LINES:
        v = np.array([measure(s, tw, tf, n, fwhm) for s in rows])
        out["lines"][n] = dict(flux=v[:, 0], err=v[:, 1], chi2=v[:, 2])
    return out


def published() -> dict[str, dict[int, tuple[float, float]]]:
    """Table 1 of Sonneborn et al. (1997), sonneborn1997.csv, in 1e-15 erg/s/cm^2."""
    out: dict[str, dict[int, tuple[float, float]]] = {n: {} for n in LINES}
    with open(C.HERE / "sonneborn1997.csv", newline="") as f:
        for r in csv.DictReader(f):
            if r["flux"]:
                out[r["line"]][int(r["swp"])] = (float(r["day"]), float(r["flux"]))
    return out
