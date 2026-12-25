"""Do our images have the shape of the famous pictures? Star patterns of the released JPEGs matched to our grid.

A press picture carries no coordinates. But triangles do not care where a picture came from: the ratios of a
triangle's sides stay the same when it is shifted, turned or scaled. So stars found on both pictures are joined into
triangles, equal shapes vote for one shift, turn and scale, and the matched stars then show how well the two fit.

    python released.py
"""

from __future__ import annotations

import json
import warnings
from itertools import combinations

import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

import combine as M
import config as C

# released picture; our image to compare with; stars to use on each (about equally many per square arcsecond)
PICTURES = {
    "Hubble 1995 (opo9544a)": ("opo9544a.jpg", ("1995", "F656N"), 700, 2100),
    "Hubble 2014, visible (heic1501a)": ("heic1501a.jpg", ("2014", "F657N"), 700, 2100),
    "Hubble 2014, infrared (heic1501b)": ("heic1501b.jpg", ("2014", "F160W"), 500, 600),
    "Webb 2022, NIRCam (weic2216b)": ("weic2216b.jpg", ("2022", "F200W"), 3000, 600),
}
ENOUGH = 40                      # fewer matched stars than this can happen by chance


def peaks(img: np.ndarray, n: int, width: float = 1.2) -> np.ndarray:
    """The n sharpest, brightest points of an image: x, y."""
    f = np.where(np.isfinite(img), img, np.nanmedian(img)).astype(np.float32)
    d = ndi.gaussian_filter(f, width) - ndi.gaussian_filter(f, 3 * width)
    top = (d == ndi.maximum_filter(d, 9)) & ~ndi.binary_dilation(~np.isfinite(img), iterations=4)
    top[:12], top[-12:], top[:, :12], top[:, -12:] = False, False, False, False
    y, x = np.where(top)
    k = np.argsort(-d[y, x])[:n]
    x, y = x[k].astype(float), y[k].astype(float)
    # centre of light in a 5 x 5 box
    for i, (a, b) in enumerate(zip(x.astype(int), y.astype(int))):
        c = np.clip(d[b - 2:b + 3, a - 2:a + 3], 0, None)
        g = np.arange(-2, 3)
        x[i], y[i] = a + (c.sum(0) * g).sum() / c.sum(), b + (c.sum(1) * g).sum() / c.sum()
    return np.stack([x, y], 1)


def triangles(p: np.ndarray, near: int = 6):
    """Triangles of each star with pairs of its neighbours: side ratios, and corners ordered by opposite side."""
    _, idx = cKDTree(p).query(p, near + 1)
    seen, shape, corners = set(), [], []
    for i in range(len(p)):
        for j, k in combinations(idx[i][1:], 2):
            t = tuple(sorted((i, int(j), int(k))))
            if t in seen:
                continue
            seen.add(t)
            v = p[list(t)]
            s = np.hypot(*(v[[1, 2, 0]] - v[[2, 0, 1]]).T)           # side opposite each corner
            o = np.argsort(s)
            if s[o[0]] < 12 or s[o[2]] > 2.2 * s[o[1]]:
                continue
            shape.append((s[o[1]] / s[o[0]], s[o[2]] / s[o[1]]))
            corners.append([t[q] for q in o])
    return np.array(shape), np.array(corners)


def similarity(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """b = scale * rotation * a + shift, no mirror; returned as (c, s, dx, dy) with [c -s; s c]."""
    A = np.concatenate([np.stack([a[:, 0], -a[:, 1], np.ones(len(a)), np.zeros(len(a))], 1), np.stack([a[:, 1], a[:, 0], np.zeros(len(a)), np.ones(len(a))], 1)])
    return np.linalg.lstsq(A, np.r_[b[:, 0], b[:, 1]], rcond=None)[0]


def apply(q: np.ndarray, p: np.ndarray) -> np.ndarray:
    return np.stack([q[0] * p[:, 0] - q[1] * p[:, 1] + q[2], q[1] * p[:, 0] + q[0] * p[:, 1] + q[3]], 1)


def match(a: np.ndarray, b: np.ndarray, tol: float, scale: tuple[float, float]):
    """The similarity that puts most stars of list a on stars of list b, and the pairs."""
    sa, ca = triangles(a)
    sb, cb = triangles(b)
    tree, best, seen = cKDTree(b), (0, None), {}
    dist, near = cKDTree(sb).query(sa, 6, distance_upper_bound=0.03)
    for i, js in enumerate(near):
        for j in js:
            if j >= len(sb):
                continue
            q = similarity(a[ca[i]], b[cb[j]])
            z = np.hypot(q[0], q[1])
            if not scale[0] < z < scale[1] or np.hypot(*(apply(q, a[ca[i]]) - b[cb[j]]).T).max() > tol:
                continue
            key = (round(np.degrees(np.arctan2(q[1], q[0]))), round(20 * np.log(z)), round(q[2] / 60), round(q[3] / 60))
            seen.setdefault(key, []).append(q)
    for qs in sorted(seen.values(), key=len, reverse=True)[:40]:
        for q in qs[:3]:
            n = (tree.query(apply(q, a))[0] < tol).sum()
            if n > best[0]:
                best = (n, q)
    n, q = best
    if q is None:
        return None, None
    for r in (tol, tol, 0.6 * tol, 0.6 * tol, 0.4 * tol):
        d, j = tree.query(apply(q, a))
        k = d < r
        if k.sum() < 6:
            return None, None
        q = similarity(a[k], b[j[k]])
    d, j = tree.query(apply(q, a))
    k = d < 0.4 * tol
    return q, (np.where(k)[0], j[k])


def one(name: str) -> dict:
    file, (epoch, filt), n_theirs, n_ours = PICTURES[name]
    im = Image.open(C.RELEASED / file)
    pic = np.asarray(im.convert("RGB"), float)[::-1].max(-1)           # upside up: rows count from the bottom, as on our grid
    ours = peaks(M.fill_gaps(M.load(epoch, filt)), n_ours, 1.5)
    theirs = peaks(pic, n_theirs)
    q, pairs = match(theirs, ours, 8.0, (1.0, 6.0))
    if q is None or len(pairs[0]) < ENOUGH:
        return dict(file=file, matched=0)
    d = apply(q, theirs[pairs[0]]) - ours[pairs[1]]
    # does a free linear map (stretch, shear) fit better than shift + turn + scale? That would mean a warped picture
    A = np.concatenate([theirs[pairs[0]], np.ones((len(pairs[0]), 1))], 1)
    L = np.linalg.lstsq(A, ours[pairs[1]], rcond=None)[0].T
    u, sv, vt = np.linalg.svd(L[:, :2])
    return dict(file=file, size=list(im.size), ours=f"{epoch} {filt}", matched=len(d), scale_arcsec=round(float(np.hypot(q[0], q[1]) * C.SCALE), 5),
                turned_deg=round(float(np.degrees(np.arctan2(q[1], q[0]))), 3), rms_arcsec=round(float(np.sqrt((d**2).mean())) * C.SCALE, 4),
                stretch_percent=round(float((sv[0] / sv[1] - 1) * 100), 3), transform=[float(v) for v in q])


def run(log=print) -> dict:
    out = {}
    for name in PICTURES:
        out[name] = r = one(name)
        if r["matched"]:
            log(f"{name}: {r['matched']} stars matched; {r['scale_arcsec']:.4f} arcsec per pixel, turned by {r['turned_deg']:+.2f} deg from our grid, "
                f"stars agree to {r['rms_arcsec']:.3f} arcsec, stretch {r['stretch_percent']:.2f} %")
        else:
            log(f"{name}: no match")
    (C.WORK / "released.json").write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    run(lambda s: print(s, flush=True))
