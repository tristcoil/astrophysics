"""The pillars' glowing skin, layer by layer: a check against Hester et al. (1996).

Ultraviolet light of the young stars strips electrons off the gas at a pillar's surface. The gas glows, streams away
and thins out. Each line needs its own conditions, so the lines lie in layers: sulfur on the surface itself, hydrogen
just outside it, doubly ionised oxygen further out. Hester et al. measured this on the exposures of 1995, along one
cut out of the tip of the middle pillar (their Figure 7a). Here the same cut goes through our mosaics of 1995 and
2014, and then every clean edge of the three pillars gets a cut of its own.

    python layers.py        # needs the mosaics and the edges measured by drift.py
"""

from __future__ import annotations

import json

import numpy as np
from scipy import ndimage as ndi

import combine as M
import config as C

LINES = {"1995": {"[S II]": "F673N", "H-alpha": "F656N", "[O III]": "F502N"},
         "2014": {"[S II]": "F673N", "H-alpha": "F657N", "[O III]": "F502N"}}
TIP = (2446.0, 2546.0)           # the straight bright rim at the tip of the middle pillar; "up" leads out of it
HALF_TIP, HALF_EDGE = 10.0, 6.0  # half width of the cuts, grid pixels (strips 0.8" and 0.5" wide)
ALONG = np.arange(-30.0, 211.0)  # pixels along a cut, counted outward from the surface
SHARP = 1.5                      # a clean edge: its sulfur rim outshines both sides by this factor
FURTHER = 0.4                    # arcsec: how far outside the sulfur layer the three lines are compared at every edge
OUTPUT = C.WORK / "layers.json"


def profile(img: np.ndarray, x: float, y: float, n, half: float, along: np.ndarray = ALONG) -> np.ndarray | None:
    """Brightness along the direction `n`, through (x, y): the median across a strip 2 x `half` pixels wide."""
    s = np.arange(-half, half + 1.0)
    px, py = x + along[:, None] * n[0] - s * n[1], y + along[:, None] * n[1] + s * n[0]
    x0, y0, x1, y1 = int(px.min()) - 2, int(py.min()) - 2, int(px.max()) + 3, int(py.max()) + 3
    if x0 < 0 or y0 < 0 or x1 > img.shape[1] or y1 > img.shape[0]:
        return None
    v = ndi.map_coordinates(img[y0:y1, x0:x1].astype(float), [py - y0, px - x0], order=1)
    return np.nanmedian(v, 1) if np.isfinite(v).any(1).all() else None


def peak(p: np.ndarray, lo: float, hi: float, smooth: float = 1.0, along: np.ndarray = ALONG) -> float:
    """Where between `lo` and `hi` the profile is brightest, in pixels; NaN when that is at one of the two ends."""
    q = ndi.gaussian_filter1d(p, smooth)
    j = np.where((along >= lo) & (along <= hi))[0]
    k = j[np.argmax(q[j])]
    if k in (j[0], j[-1]):
        return np.nan
    a, b, c = q[k - 1:k + 2]
    return float(along[k] + 0.5 * (a - c) / (a - 2 * b + c))


def fade(p: np.ndarray, start: float, far=(150.0, 200.0), along: np.ndarray = ALONG) -> float:
    """Pixels from the peak at `start` to where only 1/e of its height above the level far outside is left."""
    q = ndi.gaussian_filter1d(p, 1.0)
    base = np.median(q[(along > far[0]) & (along < far[1])])
    top = np.interp(start, along, q)
    j = np.where((along > start) & (q < base + (top - base) / np.e))[0]
    return float(along[j[0]] - start) if len(j) else np.nan


def layers(p: dict, width: float = 3.0, reach: float = 60.0) -> dict | None:
    """Peaks of the three lines along one cut, arcsec outside the sulfur peak; None without a sulfur peak near 0."""
    s0 = peak(p["[S II]"], -14, 14)
    if not np.isfinite(s0):
        return None
    return dict(sulfur=s0, hydrogen=(peak(p["H-alpha"], s0 - 8, s0 + 20) - s0) * C.SCALE, oxygen=(peak(p["[O III]"], s0 - 10, s0 + reach, width) - s0) * C.SCALE)


def further_out(p: dict, s0: float, by: float = FURTHER) -> dict:
    """How bright each line is `by` arcsec outside the sulfur layer, as a share of its brightness at the layer. Needs no
    search for a peak, which for oxygen would depend on how far one looks: its glow is wide and flat."""
    at = (ALONG - s0) * C.SCALE
    g = {k: ndi.gaussian_filter1d(v, 1.5) for k, v in p.items()}
    return {k: round(float(np.interp(by, at, v) / np.interp(0, at, v)), 3) for k, v in g.items()}


def tip(epoch: str) -> dict:
    """Hester's cut: straight out of the tip of the middle pillar."""
    p = {k: profile(M.load(epoch, f), *TIP, (0.0, 1.0), HALF_TIP) for k, f in LINES[epoch].items()}
    r = layers(p, 5.0 if epoch == "1995" else 3.0)
    s0 = r["sulfur"]
    return dict(hydrogen=round(r["hydrogen"], 3), oxygen=round(r["oxygen"], 2), sulfur_fades=round(fade(p["[S II]"], s0) * C.SCALE, 2),
                hydrogen_fades=round(fade(p["H-alpha"], s0 + r["hydrogen"] / C.SCALE) * C.SCALE, 2), arcsec=((ALONG - s0) * C.SCALE).round(3).tolist(),
                profiles={k: (v / ndi.gaussian_filter1d(v, 1.0)[np.abs(ALONG - s0) < reach_of(k)].max()).round(4).tolist() for k, v in p.items()})


def reach_of(line: str) -> float:
    return 60.0 if line == "[O III]" else 20.0


def everywhere() -> dict:
    """The same at every edge used by drift.py whose sulfur rim is clean, on the sharper images of 2014."""
    with np.load(C.WORK / "drift" / "fit_library_S_II_1995-2014.npz") as z:
        u = z["use"].astype(bool)
        X, Y, n = z["X"][u], z["Y"][u], z["n"][u]
    img = {k: M.load("2014", f) for k, f in LINES["2014"].items()}
    out = []
    for x, y, d in zip(X, Y, n):
        p = {k: profile(v, x, y, d, HALF_EDGE) for k, v in img.items()}
        if any(v is None for v in p.values()):
            continue
        r = layers(p)
        if r is None:
            continue
        q = ndi.gaussian_filter1d(p["[S II]"], 1.0)
        at = ALONG - r["sulfur"]
        top = np.interp(0, at, q)
        if top > SHARP * max(np.median(q[(at > -15) & (at < -7)]), np.median(q[(at > 25) & (at < 40)])):
            out.append(dict(x=float(x), y=float(y), hydrogen=round(r["hydrogen"], 3), further_out=further_out(p, r["sulfur"])))
    h = np.array([q["hydrogen"] for q in out], float)
    far = {k: np.array([q["further_out"][k] for q in out]) for k in img}
    return dict(edges=len(out), hydrogen=round(float(np.nanmedian(h)), 3), hydrogen_outside=int(np.sum(h > 0)), hydrogen_measured=int(np.isfinite(h).sum()),
                further_out={k: dict(median=round(float(np.median(v)), 2), brighter=int(np.sum(v > 1))) for k, v in far.items()}, each=out)


def run(log=print) -> dict:
    out = dict(tip={e: tip(e) for e in LINES}, everywhere=everywhere())
    for e, r in out["tip"].items():
        log(f"tip of the middle pillar, {e}: hydrogen peaks {r['hydrogen']}\" and oxygen {r['oxygen']}\" outside sulfur; sulfur fades within {r['sulfur_fades']}\", hydrogen within {r['hydrogen_fades']}\"")
    a = out["everywhere"]
    log(f"{a['edges']} clean edges: hydrogen peaks {a['hydrogen']}\" outside sulfur (outside at {a['hydrogen_outside']} of {a['hydrogen_measured']}); {FURTHER}\" further out: "
        + ", ".join(f"{k} {v['median']} times as bright (brighter at {v['brighter']})" for k, v in a["further_out"].items()))
    OUTPUT.write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    run()
