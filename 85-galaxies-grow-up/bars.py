"""Finding stellar bars without looking at the pictures.

A bar is a straight, two-sided structure inside a rounder disc. Along it the isophotes get
more and more elongated while their angle stays put; where it ends, they turn round again.
The classic ellipse-fit method (Jogee et al. 2004; Guo et al. 2025 for CEERS) looks for just
that, and then weeds out its false alarms by eye. This finder has to do without the eye, so
it asks for more:

  1. Tilt. The outermost isophotes give the inclination of the disc, and every ellipse is
     turned face-on before it is judged. A tilted disc with round outskirts looks like a bar
     in the raw numbers. Seen face-on it is round.
  2. Elongation. The ellipticity reaches a maximum of at least 0.40, on the sky and face-on.
  3. Straightness. Over the outer half of the bar the angle changes by less than 30 degrees.
  4. An end. Within twice the bar's length the face-on ellipticity drops by at least 0.1.
  5. Two sides. The two-fold pattern (Fourier mode m = 2) outweighs the odd modes (1 and 3)
     that bright clumps and tidal tails produce, and the centre does not wander.
  6. Resolution. A bar must reach at least two PSF widths from the centre.

The thresholds of 2, 3 and 5 were tuned on 500 galaxies classified by Galaxy Zoo's volunteers
(calibrate_bars.py), and the mistakes that remain are measured there too.
"""

from __future__ import annotations

import math
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: F401,E402  (one BLAS thread per process, before numpy)
import astropy.units as u  # noqa: E402
import numpy as np  # noqa: E402
from photutils.isophote import Ellipse, EllipseGeometry  # noqa: E402
from scipy import ndimage as ndi  # noqa: E402

E_SKY = E_FACE = 0.40          # least ellipticity of the bar's isophote: as seen, and face-on
DROP = 0.10                     # how much rounder (face-on) the isophotes become outside
BEND = 30.0                     # greatest change of angle over the outer half of the bar, deg
EXCESS = 0.0                    # two-fold minus odd Fourier amplitude over the same stretch
WANDER = 0.30                   # shift of the centre in half-light radii
MIN_LENGTH = 2.0                # shortest bar, in PSF widths (FWHM) from the centre
RULES = {"e_sky": E_SKY, "e_face": E_FACE, "drop": DROP, "bend": BEND, "excess": EXCESS,
         "wander": WANDER, "min_length": MIN_LENGTH}


def dpa(a, b):
    """Smallest angle between two axis directions, degrees (0-90)."""
    return np.abs((np.asarray(a) - np.asarray(b) + 90.0) % 180.0 - 90.0)


def _deg(v) -> np.ndarray:
    return np.asarray(u.Quantity(v, u.deg).value if not hasattr(v, "unit") else v.to_value(u.deg), float)


def _run(img, x, y, sma0, eps, pa, maxsma, fix):
    geo = EllipseGeometry(x, y, sma0, eps, pa * u.rad)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            iso = Ellipse(img, geo).fit_image(sma0=sma0, minsma=1.0, maxsma=maxsma, step=0.1,
                                              maxit=60, minit=8, sclip=3.0, nclip=2, fflag=0.6,
                                              maxgerr=0.6, fix_center=fix)
        except Exception:                                     # photutils raises many kinds
            return None
    return iso if len(iso) > 8 else None


def ellipse_profile(img: np.ndarray, mask: np.ndarray, x: float, y: float, r50: float, q: float,
                    theta: float, r_max: float):
    """Isophotes with free centre, then again with the centre fixed. Several starting
    ellipses are tried until one run reaches the outer disc."""
    data = np.ma.masked_array(ndi.gaussian_filter(np.where(mask, 0.0, img), 0.6), mask)
    best = None
    for s0, e0, dth in ((1.0, 1 - q, 0.0), (0.6, 0.3, 0.0), (1.5, 1 - q, 0.0), (1.0, 0.2, 0.8),
                        (0.6, 0.5, 0.0), (2.0, 0.3, 0.0), (1.0, 0.45, 1.57)):
        sma0 = max(s0 * r50, 3.0)
        iso = _run(data, x, y, sma0, float(np.clip(e0, 0.05, 0.8)), theta + dth, r_max, False)
        if iso is None:
            continue
        sma = np.asarray(iso.sma)
        ok = (sma > 0.1 * sma.max()) & (sma < 0.4 * sma.max()) & np.isfinite(iso.x_center)
        if ok.sum() < 2:
            continue
        xc, yc = float(np.mean(iso.x_center[ok])), float(np.mean(iso.y_center[ok]))
        if math.hypot(xc - x, yc - y) > max(0.5 * r50, 3):
            continue
        k = int(np.argmin(np.abs(sma - sma0)))
        iso2 = _run(data, xc, yc, sma0, float(np.clip(iso.ellipticity[k], 0.05, 0.8)), float(_deg(iso.orientation)[k] * math.pi / 180), r_max, True)
        if iso2 is None:
            continue
        good = np.isin(iso2.stop_code, (0, 1, 2)) & (np.asarray(iso2.sma) > 0)
        reach = np.asarray(iso2.sma)[good].max() if good.any() else 0
        if best is None or reach > best[0] * 1.05:
            best = (reach, iso2, good)
        if reach > 0.85 * r_max:
            break
    if best is None:
        return None
    _, iso, good = best
    return {"sma": np.asarray(iso.sma)[good], "eps": np.asarray(iso.ellipticity)[good],
            "pa": _deg(iso.orientation)[good] % 180.0, "sb": np.asarray(iso.intensity)[good],
            "eps_err": np.asarray(iso.ellipticity_err)[good], "pa_err": _deg(iso.orientation_err)[good],
            "x0": float(iso.x_center[len(iso) // 2]), "y0": float(iso.y_center[len(iso) // 2])}


def outline(sma, eps, pa):
    """Ellipticity and angle of the disc: mean of the outermost 30% in radius."""
    o = sma >= 0.7 * sma.max()
    x = float((eps * np.cos(2 * np.radians(pa)))[o].mean())
    y = float((eps * np.sin(2 * np.radians(pa)))[o].mean())
    return math.hypot(x, y), math.degrees(0.5 * math.atan2(y, x))


def deproject(sma, eps, pa, e_disc: float, pa_disc: float):
    """Turn ellipses drawn on a thin tilted disc face-on. The disc's outline (e_disc, pa_disc)
    becomes a circle. Returns semi-major axes, ellipticities and angles from the line of nodes."""
    phi = np.radians(np.asarray(pa, float) - pa_disc)
    a, b = np.asarray(sma, float), np.asarray(sma, float) * (1 - np.asarray(eps, float))
    c, s, k = np.cos(phi), np.sin(phi), max(1 - e_disc, 0.15)
    # x^T Q x = 1; stretching the short axis of the disc by 1/k multiplies y-terms by k
    xx = c * c / a ** 2 + s * s / b ** 2
    xy = c * s * (1 / a ** 2 - 1 / b ** 2) * k
    yy = (s * s / a ** 2 + c * c / b ** 2) * k * k
    mean, root = (xx + yy) / 2, np.hypot((xx - yy) / 2, xy)
    big, small = 1 / np.sqrt(mean - root), 1 / np.sqrt(mean + root)
    ang = 0.5 * np.arctan2(-2 * xy, yy - xx)
    return big, 1 - small / big, np.degrees(ang)


def harmonics(img, mask, x0, y0, e_disc, pa_disc, radii, n_ang: int = 72):
    """Fourier amplitudes A1..A4 (relative to the mean) and the angle of the m = 2 term around
    circles in the plane of the disc."""
    th = np.arange(n_ang) * 2 * np.pi / n_ang
    c, s = math.cos(math.radians(pa_disc)), math.sin(math.radians(pa_disc))
    u = np.asarray(radii)[:, None] * np.cos(th)
    v = np.asarray(radii)[:, None] * np.sin(th) * (1 - e_disc)
    px, py = x0 + u * c - v * s, y0 + u * s + v * c
    val = ndi.map_coordinates(img, [py, px], order=1, mode="constant", cval=np.nan)
    bad = ndi.map_coordinates(mask.astype(float), [py, px], order=0, mode="constant", cval=1.0) > 0.5
    design = np.column_stack([np.ones(n_ang)] + [f(m * th) for m in (1, 2, 3, 4) for f in (np.cos, np.sin)])
    out = np.full((len(radii), 5), np.nan)
    for i in range(len(radii)):
        ok = ~bad[i] & np.isfinite(val[i])
        if ok.sum() < 0.6 * n_ang:
            continue
        k = np.linalg.lstsq(design[ok], val[i][ok], rcond=None)[0]
        if k[0] <= 0:
            continue
        out[i, :4] = np.hypot(k[1::2], k[2::2]) / k[0]
        out[i, 4] = math.degrees(0.5 * math.atan2(k[4], k[3]))
    return out


def usable(rec: dict, fwhm: float):
    """The isophotes that can be trusted: outside the PSF core, above the noise."""
    if "sma" not in rec:
        return None
    a, e, pa, sb, err = (np.array(rec[k], float) for k in ("sma", "eps", "pa", "sb", "eps_err"))
    u = (a >= fwhm) & (sb > 0.7 * rec["sigma"]) & (err < 0.15)
    a, e, pa = a[u], e[u], pa[u]
    return (a, e, pa) if a.size >= 6 and a.max() >= 3 * fwhm else None


def analyse(p: dict, fwhm: float, extra: dict | None = None) -> dict:
    """Ellipse profile and Fourier modes of a stamp from measure.prepare(), as plain numbers
    that can be stored. classify() needs nothing else."""
    x, y = p["seeds"][0]
    g = p["guess"]
    img = np.where(p["bad"], 0.0, p["img"])
    mask = p["bad"] | (p["labels"] > 1) | (p["mask"] & (p["labels"] != 1))
    yy, xx = np.nonzero(p["labels"] == 1)
    r_seg = float(np.percentile(np.hypot(xx - x, yy - y), 99))
    out = {**(extra or {}), "sigma": p["sigma"], "half": p["half"], "r50": g["r50"], "q0": g["q"],
           "touch": p["touch_ratio"], "r_seg": r_seg}
    prof = ellipse_profile(img, mask, x, y, g["r50"], g["q"], g["theta"], max(min(1.05 * r_seg, p["half"] - 2), 12.0))
    if prof is None:
        return out
    for k in ("sma", "eps", "pa", "sb", "eps_err", "pa_err"):
        out[k] = [round(float(v), 5) for v in prof[k]]
    out["x0"], out["y0"] = prof["x0"], prof["y0"]
    out["shift"] = float(np.hypot(prof["x0"] - x, prof["y0"] - y))
    return add_modes(out, img, mask, fwhm)


def add_modes(rec: dict, img, mask, fwhm: float) -> dict:
    u = usable(rec, fwhm)
    if u is not None:
        e_disc, pa_disc = outline(*u)
        rad = fwhm * 1.08 ** np.arange(int(math.log(u[0].max() / fwhm) / math.log(1.08)) + 1)
        m = harmonics(ndi.gaussian_filter(img, 0.6), mask, rec["x0"], rec["y0"], min(e_disc, 0.75), pa_disc, rad)
        rec["rad"] = [round(float(v), 3) for v in rad]
        rec["modes"] = [[round(float(v), 4) if np.isfinite(v) else None for v in row] for row in m]
    return rec


def candidate(rec: dict, fwhm: float, min_length: float = MIN_LENGTH) -> dict:
    """The most bar-like maximum of the face-on ellipticity and everything the rules need to
    know about it."""
    out = {"fit_ok": False, "cand": False}
    u = usable(rec, fwhm)
    if u is None:
        return out
    a, e, pa = u
    e_disc, pa_disc = outline(a, e, pa)
    da, de, dp = deproject(a, e, pa, e_disc, pa_disc)
    out.update(fit_ok=True, e_disc=e_disc, pa_disc=pa_disc % 180, reach=float(a.max()),
               wander=rec["shift"] / rec["r50"])
    best = None
    for k in range(1, a.size - 2):
        if a[k] < min_length * fwhm or de[k] < max(de[max(k - 1, 0):k + 2]) - 1e-9:
            continue
        inner = (a <= a[k]) & (a >= max(fwhm, 0.5 * a[k]))
        near = (a > a[k]) & (a <= 2.0 * a[k])
        if inner.sum() < 3 or near.sum() < 2:
            continue
        drop = float(de[k] - de[near].min())
        bend = dpa(dp[inner], dp[k])
        score = drop * math.exp(-math.sqrt(float(np.mean(bend ** 2))) / 20.0)
        if best is None or score > best[0]:
            best = (score, k, drop, float(bend.max()))
    if best is None:
        return out
    score, k, drop, bend = best
    out.update(cand=True, a_bar=float(a[k]), e_sky=float(e[k]), pa_bar=float(pa[k]), a_face=float(da[k]),
               e_face=float(de[k]), drop=drop, bend=bend, score=score, excess=np.nan, a2=np.nan)
    if "modes" in rec:
        r = np.array(rec["rad"])
        m = np.array([[np.nan if v is None else v for v in row] for row in rec["modes"]], float)
        w = (r <= da[k]) & (r >= max(fwhm, 0.5 * da[k])) & np.isfinite(m[:, 1])
        if w.sum() >= 2:
            a2 = abs(np.mean(m[w, 1] * np.exp(2j * np.radians(m[w, 4]))))
            out.update(a2=float(a2), excess=float(a2 - np.hypot(m[w, 0], m[w, 2]).mean()))
    return out


def judge(c: dict, **rules) -> bool:
    """Does the candidate pass the rules? Any threshold can be overridden by name."""
    r = {**RULES, **rules}
    return bool(c.get("cand") and c["e_sky"] >= r["e_sky"] and c["e_face"] >= r["e_face"]
                and c["drop"] >= r["drop"] and c["bend"] <= r["bend"] and c["wander"] <= r["wander"]
                and not (c["excess"] < r["excess"]))


def classify(rec: dict, fwhm: float, **rules) -> dict:
    c = candidate(rec, fwhm, rules.get("min_length", MIN_LENGTH))
    c["bar"] = judge(c, **rules)
    return c
