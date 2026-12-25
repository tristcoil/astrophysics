"""How fast does the ring grow? It depends on what one calls its radius.

The blast wave pushes the dense knots of the ring outward, slowly, and lights up thin gas beyond them. Both make the ring
look larger, but only the first is a motion of matter that was already shining. So the radius is measured in three
ways in each of 60 directions: the ridge itself (where the light is brightest); a single wide Gaussian through ring and
glow together, as Larsson et al. (2019) did; and the centre of gravity of all the light. If the three disagree, the
difference is new light outside, not speed.
"""

from __future__ import annotations

import json

import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares

import beads
import config as C
import necklace as N

OUT = C.WORK / "expansion.json"
KINDS = ("ridge", "gauss", "centroid")
SPANS = {"7700-11500": (7700, 11500), "7700-14100": (7700, 14200), "11000-14100": (11000, 14200)}


def radii(polar: np.ndarray, kind: str, bin_deg: int = 6) -> tuple[np.ndarray, np.ndarray]:
    """Radius of the ring (arcsec) in sectors of bin_deg degrees."""
    prof = polar.reshape(len(N.RHO), -1, bin_deg).mean(-1)
    phi = N.PHI.reshape(-1, bin_deg).mean(-1)
    m = (N.RHO > 0.60) & (N.RHO < 1.09)
    r, out = N.RHO[m], []
    for y in prof[m].T:
        if kind == "centroid":
            out.append((y * r).sum() / y.sum())
            continue
        i = int(np.argmax(ndi.gaussian_filter1d(y, 1.5)))
        if kind == "ridge":
            s = slice(max(i - 3, 0), i + 4)
            c = np.polyfit(r[s] - r[i], y[s], 2)
            out.append(r[i] - c[1] / 2 / c[0])
        else:
            s = np.abs(r - r[i]) < 0.30
            f = lambda p: p[0] * np.exp(-0.5 * ((r[s] - p[1]) / p[2]) ** 2) - y[s] / np.ptp(y[s])  # noqa: E731
            out.append(least_squares(f, [1, r[i], 0.07], bounds=([0, r[i] - 0.1, 0.02], [5, r[i] + 0.1, 0.3])).x[1])
    return phi, np.array(out)


def speed(day: np.ndarray, a: np.ndarray, lo: float, hi: float) -> tuple[float, float]:
    """km/s of a straight line through a (mas) against day, with an error from the scatter."""
    m = (day > lo) & (day < hi) & np.isfinite(a)
    c = np.polyfit(day[m], a[m], 1)
    sd = np.std(a[m] - np.polyval(c, day[m]), ddof=2)
    k = C.kms_per_mas_day()
    return float(c[0] * k), float(sd / np.sqrt(m.sum()) / np.std(day[m]) * k)


def profile(polar: np.ndarray) -> np.ndarray:
    """Brightness against distance from the centre, averaged around the ring."""
    return polar.mean(1)


def run(log=print) -> dict:
    out = {}
    for b in "RB":
        maps = beads.polar_maps(b)
        day = maps["day"]
        use = day > 5700
        a = {k: np.array([N.ellipse(*radii(m, k), clip=4)["a"] * 1e3 if u else np.nan for m, u in zip(maps["maps"], use)]) for k in KINDS}
        f = beads.camera_factors(b)
        out[b] = dict(day=day.tolist(), a={k: v.tolist() for k, v in a.items()}, speed={k: {s: speed(day, v, *w) for s, w in SPANS.items()} for k, v in a.items()},
                      profile=[(profile(m) * q).tolist() for m, q in zip(maps["maps"], f)], rho=N.RHO.tolist())
        for k in KINDS:
            log(f"{b} {k:8s}: " + ", ".join(f"days {s}: {v[0]:.0f}+-{v[1]:.0f} km/s" for s, v in out[b]["speed"][k].items()))
    OUT.write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    run()
