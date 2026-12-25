"""New lights outside the ring.

The blast wave has left the ring behind and runs into thinner gas beyond it. Where that gas has knots, new points of
light appear. They are faint and sit on the steep outer slope of the bright ring. So the ring is unrolled, and from
every pixel the median of its neighbours at the same distance from the centre (15 degrees to each side) is taken away: the
slope, which is the same along the ring, vanishes, and knots stay. A place that was dark on the first two visits of the
last camera (December 2009, January 2011) and lit on at least three later ones, in red and in blue, is new. The colours
matter: bright Star 2 throws ghost reflections into the red images, which wander as the telescope rolls. How many "new"
lights are flukes? The same search run backwards in time tells.
"""

from __future__ import annotations

import json

import numpy as np
from scipy import ndimage as ndi

import combine as M
import config as C
import gaia
import mosaics
import necklace as N

OUT = C.WORK / "outside.json"
STAR_SIGMA = 0.0345                          # arcsec: a star on WFC3's red images (81 mas full width at half maximum)
RHO = np.arange(0.88, 1.9001, 0.01)
PHI = np.arange(0, 360, 0.5)
Q = N.GEOMETRY["q"]


def unrolled(img: np.ndarray) -> np.ndarray:
    d, o = N.filled(img, 130)
    p, r = np.meshgrid(PHI, RHO)
    e, n = N.to_sky(p, r, **N.GEOMETRY)
    return ndi.map_coordinates(d, [N.grid.MID + n / C.SCALE - o, N.grid.MID - e / C.SCALE - o], order=3)


def knots(pol: np.ndarray, reach: float = 15.0) -> np.ndarray:
    """What stands out from its neighbours at the same radius."""
    k = int(2 * reach / 0.5) + 1
    base = ndi.median_filter(np.pad(pol, ((0, 0), (k, k)), mode="wrap"), size=(1, k))[:, k:-k]
    return pol - ndi.gaussian_filter1d(base, 6, axis=1, mode="wrap")


def frames(band: str) -> tuple[np.ndarray, np.ndarray]:
    keys = [k for k, v in mosaics.info().items() if k.endswith("_" + band) and v["camera"] == "UVIS"]
    return np.array([mosaics.info()[k]["day"] for k in keys]), np.stack([knots(unrolled(M.load(k[:10], band))) for k in keys])


def matched(a: np.ndarray) -> np.ndarray:
    """Flux a star-sized source would need at every place to look like what is there (erg/s/cm^2/A as observed)."""
    out = np.empty_like(a)
    for i, r in enumerate(RHO):                                    # the same width in arcsec along both directions
        out[i] = ndi.gaussian_filter1d(a[i], np.degrees(STAR_SIGMA / (r * 0.86)) / 0.5, mode="wrap")
    return ndi.gaussian_filter1d(out, STAR_SIGMA / 0.86 / 0.01, axis=0) * 4 * np.pi * STAR_SIGMA**2


LEAST = 1.0e-19                               # erg/s/cm^2/A: smallest change counted (the whole ring is several thousand times brighter)
SIGMAS = dict(R=5.0, B=4.0)                  # its significance in red and in blue
OLD = 0.35                                    # largest share that may have been there from the start
VISITS = 3                                    # it must reach half of the change on at least so many visits


def noise(F: np.ndarray, reach: float = 20.0) -> np.ndarray:
    """Error of one visit at every place: the scatter of the difference between successive visits, within `reach` degrees
    along the ring (so that the restless surroundings of a bright star count as such)."""
    k = int(2 * reach / 0.5) + 1
    out = []
    for x in np.diff(F, axis=0) / np.sqrt(2):
        w = np.pad(x, ((0, 0), (k // 2, k // 2)), mode="wrap")
        mid = ndi.median_filter(w, size=(1, k))
        out.append((1.4826 * ndi.median_filter(np.abs(w - mid), size=(1, k))[:, k // 2:-(k // 2)]) ** 2)
    return np.sqrt(ndi.uniform_filter1d(np.median(out, 0), 5, axis=0))


def threes(F: np.ndarray) -> np.ndarray:
    """Means of three successive visits."""
    return np.stack([F[i:i + 3].mean(0) for i in range(len(F) - 2)])


def zone() -> np.ndarray:
    """Outside the ring, without the stars: 0.45 arcsec around bright ones, 0.13 around the others."""
    g, motion = mosaics.stars_and_motion()
    p, r = np.meshgrid(PHI, RHO)
    e, n = N.to_sky(p, r, **N.GEOMETRY)
    ok = (r > 0.985) & (r < 1.60)
    for a, b, m in zip(*gaia.comoving(g, C.EPOCH0, motion[:2])[:2], g.g):
        if 0.95 < np.hypot(a, b) < 4 and np.isfinite(m):
            ok &= np.hypot(e - a, n - b) > (0.45 if m < 17 else 0.13)
    return ok


def search(R: np.ndarray, B: np.ndarray, where: np.ndarray, day_r: np.ndarray, day_b: np.ndarray) -> list[dict]:
    """Places that were dark on the first two visits and lit later, in both colours. R, B: (visit, rho, phi) of `matched`.
    Fed with the visits in reverse order it finds lights that went out: the control."""
    sr, sb = noise(R), noise(B)
    r0, b0 = R[:2].mean(0), B[:2].mean(0)
    S = threes(R)[2:]                                              # from the third visit on
    k = S.argmax(0)
    top = np.take_along_axis(S, k[None], 0)[0]
    change = top - r0
    w = np.sqrt(1 / 2 + 1 / 3)                                     # error of (mean of three) - (mean of two)
    peak = (change == ndi.maximum_filter(change, size=(9, 13), mode=("nearest", "wrap"))) & where
    peak &= (change > LEAST) & (change / (sr * w) > SIGMAS["R"]) & (r0 < OLD * top)
    out = []
    for i, j in zip(*np.nonzero(peak)):
        lit = np.nonzero(R[:, i, j] - r0[i, j] > 0.5 * change[i, j])[0]
        same = lit[lit < len(B)] if len(B) == len(R) else np.unique([np.abs(day_b - day_r[v]).argmin() for v in lit])
        blue = B[same, i, j].mean() - b0[i, j]                     # blue light on the visits on which it shone in red
        z = float(blue / (sb[i, j] * np.sqrt(1 / 2 + 1 / len(same))))
        lit = len(lit)
        if z < SIGMAS["B"] or lit < VISITS:
            continue
        e, n = N.to_sky(PHI[j], RHO[i], **N.GEOMETRY)
        out.append(dict(phi=float(PHI[j]), rho=float(RHO[i]), e=float(e), n=float(n), change=float(change[i, j]), noise=float(sr[i, j]), sigma=float(change[i, j] / sr[i, j] / w), blue=float(blue), blue_sigma=z, visits=lit,
                        flux=R[:, i, j].tolist(), flux_B=B[:, i, j].tolist()))
    return sorted(out, key=lambda q: -q["change"])


def switch_on(day: np.ndarray, f: np.ndarray) -> float:
    """Day on which a spot first reached half of its greatest brightness (straight lines between visits)."""
    base, top = float(np.mean(f[:2])), float(np.mean(np.sort(f)[-2:]))
    h = base + 0.5 * (top - base)
    k = np.where(f >= h)[0]
    if not len(k) or k[0] == 0:
        return float("nan")
    i = k[0]
    return float(day[i - 1] + (h - f[i - 1]) / (f[i] - f[i - 1]) * (day[i] - day[i - 1]))


def run(log=print) -> dict:
    day, red = frames("R")
    day_b, blue = frames("B")
    R, B = np.stack([matched(c) for c in red]), np.stack([matched(c) for c in blue])
    w = zone()
    spots, control = search(R, B, w, day, day_b), search(R[::-1], B[::-1], w, day[::-1], day_b[::-1])
    for s in spots:
        s["on"] = switch_on(day, np.array(s["flux"]))
    same = [any(np.hypot(c["e"] - s["e"], c["n"] - s["n"]) < 0.1 for s in spots) for c in control]
    log(f"{len(spots)} new points of light outside the ring, seen in red and in blue, {min(s['rho'] for s in spots):.2f}-{max(s['rho'] for s in spots):.2f} arcsec from the centre; with time running backwards the same search finds {len(control)}, {sum(same)} of them the same place (lit and gone again)")
    r = dict(day=day.tolist(), day_B=day_b.tolist(), spots=spots, control=[dict(phi=c["phi"], rho=c["rho"], change=c["change"], same=q) for c, q in zip(control, same)])
    OUT.write_text(json.dumps(r, indent=1))
    return r


if __name__ == "__main__":
    d = run()
    for s in d["spots"]:
        print(f"E {s['e']:+.2f} N {s['n']:+.2f} phi {s['phi']:.0f} rho {s['rho']:.2f} +{s['change'] * 1e19:.1f}e-19 ({s['sigma']:.0f} sigma, blue {s['blue_sigma']:.0f}) half-bright on day {s['on']:.0f}, {s['visits']} visits | R", [round(v * 1e19, 1) for v in s["flux"]])
    print(d["control"])
