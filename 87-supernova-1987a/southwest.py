"""Something new in the southwest: one stretch of the ring is brightening again.

All around the ring the light has been fading since 2009. In the images taken through the oxygen filter ([O III], 5007 A)
one place does the opposite. We cut the ring into the stretch in question (30 degrees wide) and the rest, follow both
through every filter, and compare the stretch with what it would show had it simply gone on fading like the rest.

Before believing it we check the usual suspects: a reflection inside the telescope (would wander as the telescope rolls
between visits), a cosmic ray (would hit one exposure of four), a drifting calibration (would change the stars too), and
a faint star that stands in front of the ring just there (would be a point, and in the star's place).
"""

from __future__ import annotations

import json
import warnings

import numpy as np
from scipy.optimize import least_squares

import align as A
import combine as M
import config as C
import exposures as E
import mosaics
import necklace as N
import photometry as P

OUT = C.WORK / "southwest.json"
SECTOR = (203.0, 233.0)                      # degrees, position angle in the ring's plane
ZONE = (0.605, 1.09)                         # arcsec, as for the ring
QUIET = ("2018-07-08", "2020-08-06", "2021-08-21")      # visits that define "before"
LINE = {"O": 5008.24, "H": 6564.6}           # vacuum wavelength of the line that each narrow filter is made for


def split(polar: np.ndarray, shift: float = 0.0) -> tuple[float, float]:
    """Flux of the stretch and of the rest of the ring; `shift` turns the stretch around the ring."""
    f = N.per_degree(polar, *ZONE)
    m = np.zeros(360, bool)
    m[np.arange(int(SECTOR[0] + shift), int(SECTOR[1] + shift)) % 360] = True
    return float(f[m].sum()), float(f[~m].sum())


def polar(key: str) -> np.ndarray:
    img = M.load(key[:10], key[-1])
    return N.unroll(img, P.background(img)[0])


def line_width(filt: str, line: float, chip: int = 2) -> float:
    """Flux of a narrow line at this wavelength over the flux density that the filter reports for it (Angstrom)."""
    w, t = np.loadtxt(C.FILTERS / f"WFC3_UVIS{chip}.{filt}.dat", unpack=True)
    return float(np.trapezoid(t * w, w) / (np.interp(line, w, t) * line))


def track(band: str) -> dict:
    """Stretch, rest and excess at every WFC3 visit. Excess: the stretch minus (its former share) x (the rest)."""
    keys = [k for k, v in mosaics.info().items() if k.endswith("_" + band) and v["camera"] == "UVIS"]
    maps = {k: polar(k) for k in keys}
    day = np.array([mosaics.info()[k]["day"] for k in keys])
    s, r = np.array([split(maps[k]) for k in keys]).T
    quiet = np.array([k[:10] in QUIET for k in keys])
    share = float(np.mean(s[quiet] / r[quiet]))
    excess = s - share * r
    # the same sum for stretches elsewhere on the ring, each against the rest without the southwest: how much do ordinary
    # places wander?
    others, ratios = [], []
    for turn in range(40, 325, 15):
        a = np.array([split(maps[k], turn)[0] for k in keys])
        b = r - a
        others.append(a - np.mean(a[quiet] / b[quiet]) * b)
        ratios.append(a / b / np.mean(a[quiet] / b[quiet]))
    wander = 1.4826 * np.median(np.abs(np.array(others) - np.median(others, 0)), 0)
    return dict(keys=keys, day=day.tolist(), stretch=s.tolist(), rest=r.tolist(), share=share, excess=excess.tolist(), wander=wander.tolist(), others=np.array(others).tolist(),
                ratio=(s / r / share).tolist(), other_ratios=np.array(ratios).tolist())


def where(late: str, early: tuple[str, ...] = ("2020-08-06", "2021-08-21"), reach: float = 0.32) -> dict:
    """Centre and size of the brightening on the difference of two pictures (oxygen filter)."""
    load = lambda d: (lambda i: i - P.background(i)[0])(M.load(d, "O"))  # noqa: E731
    d = load(late) - np.mean([load(q) for q in early], 0)
    k = np.arange(430, 570)
    e, n = np.meshgrid(-(k - N.grid.MID) * C.SCALE, (k - N.grid.MID) * C.SCALE)
    d = d[430:570, 430:570]
    near = np.hypot(e + 0.50, n + 0.50) < reach
    w = np.where(near & (d > 0.15 * np.nanmax(d[near])), d, 0)
    c = (float((e * w).sum() / w.sum()), float((n * w).sum() / w.sum()))
    x = np.stack([(e - c[0]).ravel(), (n - c[1]).ravel()])
    ev = np.linalg.eigvalsh((x * w.ravel()) @ x.T / w.sum())
    phi, rho = N.from_sky(*c)
    return dict(e=c[0], n=c[1], phi=float(phi), rho=float(rho), long=float(np.sqrt(ev[1]) * 2.3548), short=float(np.sqrt(ev[0]) * 2.3548))


def bump(d: np.ndarray, e: np.ndarray, n: np.ndarray, start: tuple[float, float], reach: float = 0.12) -> tuple[float, float, float]:
    """Peak of a spot (Gaussian on a sloping background): east, north, full width at half maximum (arcsec)."""
    m = (np.hypot(e - start[0], n - start[1]) < reach) & np.isfinite(d)
    s = np.nanmax(d[m])
    f = lambda p: p[2] * np.exp(-0.5 * ((e[m] - p[0]) ** 2 + (n[m] - p[1]) ** 2) / p[3] ** 2) + p[4] + p[5] * (e[m] - start[0]) + p[6] * (n[m] - start[1]) - d[m] / s  # noqa: E731
    x = least_squares(f, [*start, 1, 0.035, 0, 0, 0]).x
    return float(x[0]), float(x[1]), float(abs(x[3]) * 2.3548)


def front_star() -> dict:
    """A faint star happens to stand in front of the ring right here. Where exactly, and does it explain the new light?
    Its place comes from the pictures of 1994-97, before the ring lit up; then the peak of the new light, visit by visit."""
    k = np.arange(430, 570)
    e, n = np.meshgrid(-(k - N.grid.MID) * C.SCALE, (k - N.grid.MID) * C.SCALE)
    load = lambda key: (lambda i: i - P.background(i)[0])(M.load(key[:10], key[-1]))[430:570, 430:570]  # noqa: E731
    places = {b: bump(np.nanmean([load(q) for q in keys], 0), e, n, (-0.53, -0.47)) for b, keys in
              dict(B=("1994-09-24_B", "1995-03-05_B", "1996-02-06_B"), R=("1994-09-24_R", "1995-03-05_R", "1996-02-06_R"), O=("1994-02-03_O", "1994-09-24_O", "1996-02-06_O")).items()}
    star = np.mean([v[:2] for v in places.values()], 0)
    base = np.mean([load("2020-08-06_O"), load("2021-08-21_O")], 0)
    peaks = {d: bump(load(d + "_O") - base, e, n, (-0.56, -0.47)) for d in ("2022-09-05", "2023-09-23", "2024-02-27", "2024-08-27", "2025-08-31")}
    off = np.array([(v[0] - star[0], v[1] - star[1]) for v in peaks.values()]) * 1e3
    return dict(star=star.tolist(), places=places, peaks=peaks, offset=off.mean(0).tolist(), e_offset=(off.std(0, ddof=1) / np.sqrt(len(off))).tolist())


def singles(epochs=("2020-08-06", "2022-09-05", "2023-09-23", "2024-02-27", "2024-08-27", "2025-08-31")) -> dict:
    """The bright spot in every single exposure, relative to the mirror place across the ring; and the telescope's roll."""
    out = {}
    for ep in epochs:
        rows = []
        for x in C.exposures(ep, "O"):
            f = E.load(x)
            al = A.from_info(mosaics.info()[ep + "_O"]["frames"][f.name])
            gy, gx = np.mgrid[:f.data.shape[0], :f.data.shape[1]].astype(float)
            X, Y = al(*A.to_grid(f, gx.ravel(), gy.ravel()))
            e, n = -(X - N.grid.MID) * C.SCALE, (Y - N.grid.MID) * C.SCALE
            d = np.where(f.bad, np.nan, f.data).ravel()
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                sky = np.nanmedian(d[(np.hypot(e, n) > 2.3) & (np.hypot(e, n) < 4.0)])
                a, b = (np.nanmedian(d[np.hypot(e - s * 0.52, n - s * 0.51) < 0.14]) - sky for s in (-1, 1))
            i, j = int(np.argmin(np.hypot(e, n))), int(np.argmin(np.hypot(e, n - 1)))
            up = (gx.ravel()[j] - gx.ravel()[i], gy.ravel()[j] - gy.ravel()[i])
            rows.append(dict(name=f.name, ratio=float(a / b), roll=float(np.degrees(np.arctan2(up[0], up[1])) % 360)))
        out[ep] = rows
    return out


def stars() -> dict:
    """Stars of middling brightness in the oxygen filter: the calibration's own drift."""
    from gaia import comoving
    g, motion = mosaics.stars_and_motion()
    keys = [k for k, v in mosaics.info().items() if k.endswith("_O") and v["camera"] == "UVIS"]
    e, n, _ = comoving(g, 2020.0, motion[:2])
    use = np.where((g.g > 16.5) & (g.g < 20) & (np.hypot(e, n) > 1.6) & (np.abs(e) < 8.5) & (np.abs(n) < 8.5))[0]
    f = np.full((len(keys), len(use)), np.nan)
    for i, k in enumerate(keys):
        img = M.load(k[:10], "O")
        d = img - P.background(img)[0]
        a, b, _ = comoving(g, mosaics.info()[k]["year"], motion[:2])
        for j, s in enumerate(use):
            y, x = int(round(N.grid.MID + b[s] / C.SCALE)), int(round(N.grid.MID - a[s] / C.SCALE))
            c = d[y - 6:y + 7, x - 6:x + 7]
            f[i, j] = c.sum() if np.isfinite(c).all() else np.nan
    z = np.log(f / np.nanmedian(f, 0))
    ok = (np.nanstd(z, 0) < 0.12) & np.isfinite(z).all(0)
    return dict(keys=keys, stars=int(ok.sum()), change=np.median(z[:, ok], 1).tolist())


def run(log=print) -> dict:
    out = {b: track(b) for b in "ORBH"}
    o = out["O"]
    day, ex, w = (np.array(o[k]) for k in ("day", "excess", "wander"))
    late = day > 12900
    c, cov = np.polyfit(day[late] - 13500, np.log(ex[late]), 1, w=ex[late] / np.hypot(w[late], 0.05 * ex[late]), cov=True)
    out["efold_days"], out["e_efold_days"] = float(1 / c[0]), float(np.sqrt(cov[0, 0]) / c[0] ** 2)
    # A forecast to be checked: Hubble's next oxygen picture was taken on 2026-08-28 and opens to the public on 2027-02-28
    t = C.day_of(61280.0) - 13500
    e = float(np.hypot(np.sqrt(cov[0, 0] * t * t + 2 * t * cov[0, 1] + cov[1, 1]), np.std(np.log(ex[late]) - np.polyval(c, day[late] - 13500), ddof=2)))
    out["forecast"] = dict(taken="2026-08-28", open="2027-02-28", day=t + 13500, new_light=float(np.exp(np.polyval(c, t))), factor_error=float(np.exp(e)), over_2025=float(np.exp(np.polyval(c, t)) / ex[-1]))
    s, r = np.array(o["stretch"]), np.array(o["rest"])
    q = [k[:10] == "2021-08-21" for k in o["keys"]]
    out["stretch_growth"], out["rest_change"] = float(s[-1] / s[q][0]), float(r[-1] / r[q][0])
    out["where"] = {d: where(d) for d in ("2024-02-27", "2024-08-27", "2025-08-31")}
    out["singles"], out["stars"], out["front_star"] = singles(), stars(), front_star()
    # the new light itself, line by line, on the last visit
    lines = {}
    for b, f in (("O", "F502N"), ("H", "F657N"), ("R", "F625W"), ("B", "F438W")):
        width = line_width(f, LINE.get(b, dict(R=6300.0, B=4364.0).get(b)))
        x = out[b]["excess"][-1] * width
        ring = np.mean([(a + c_) for a, c_, k in zip(out[b]["stretch"], out[b]["rest"], out[b]["keys"]) if k[:10] in QUIET]) * width
        lines[b] = dict(filter=f, width=width, flux=float(x), error=float(out[b]["wander"][-1] * width), ring_before=float(ring), luminosity=float(x * P.deredden(f if f in P.LAMBDA else "F502N") * 4 * np.pi * (C.DISTANCE_KPC * C.KPC_CM) ** 2))
    out["lines"] = lines
    out["oxygen_to_hydrogen"] = dict(new=float(lines["O"]["flux"] / lines["H"]["flux"]), ring=float(lines["O"]["ring_before"] / lines["H"]["ring_before"]))
    # debris that gets to this place in the ring's plane today must have flown at these speeds
    p, d = out["where"]["2025-08-31"], float(day[-1])
    k = C.kms_per_mas_day() * 1e3 / d
    tilt = np.arccos(N.GEOMETRY["q"])
    across = abs(p["e"] * np.cos(np.radians(N.GEOMETRY["pa"])) - p["n"] * np.sin(np.radians(N.GEOMETRY["pa"])))      # distance from the ring's long axis
    out["flight"] = dict(sky=float(np.hypot(p["e"], p["n"]) * k), away=float(across * np.tan(tilt) * k))
    f = out["flight"]
    out["flight"]["total"] = float(np.hypot(f["sky"], f["away"]))
    log(f"southwest stretch in oxygen light: x{out['stretch_growth']:.2f} from Aug 2021 to Aug 2025 while the rest went x{out['rest_change']:.2f}; the excess grows by e every {out['efold_days']:.0f}+-{out['e_efold_days']:.0f} days")
    log("   excess (1e-17): " + ", ".join(f"{k[:7]} {a * 1e17:.1f}+-{b * 1e17:.1f}" for k, a, b in zip(o["keys"], ex, w)))
    log("   single exposures, spot over mirror place: " + "; ".join(f"{k[:7]} roll {v[0]['roll']:.0f}: " + " ".join(f"{q['ratio']:.1f}" for q in v) for k, v in out["singles"].items()))
    log(f"   stars ({out['stars']['stars']}): " + ", ".join(f"{k[:7]} {v * 100:+.1f}%" for k, v in zip(out["stars"]["keys"], out["stars"]["change"])))
    log(f"   place E {p['e']:+.2f} N {p['n']:+.2f} (phi {p['phi']:.0f}, rho {p['rho']:.2f}), {p['long'] * 1e3:.0f} x {p['short'] * 1e3:.0f} mas; oxygen/hydrogen light {out['oxygen_to_hydrogen']['new']:.2f}, ring before {out['oxygen_to_hydrogen']['ring']:.3f}")
    f = out["front_star"]
    log(f"   the star in front of the ring stands at E {f['star'][0]:+.3f} N {f['star'][1]:+.3f}; the new light peaks {f['offset'][0]:+.0f}+-{f['e_offset'][0]:.0f} mas east, {f['offset'][1]:+.0f}+-{f['e_offset'][1]:.0f} mas north of it")
    log("   new light (erg/s/cm2, observed): " + ", ".join(f"{v['filter']} {v['flux']:.1e}+-{v['error']:.0e}" for v in lines.values()) + f"; oxygen line {lines['O']['luminosity']:.1e} erg/s")
    f = out["forecast"]
    log(f"   if this goes on, the picture of {f['taken']} (public on {f['open']}) will show {f['new_light'] * 1e17:.0f}e-17 of new light (within a factor of {f['factor_error']:.2f}), {f['over_2025']:.1f} times that of August 2025")
    f = out["flight"]
    log(f"   debris arriving there today flew at {f['total']:.0f} km/s, {f['away']:.0f} of it away from us")
    OUT.write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    run()
