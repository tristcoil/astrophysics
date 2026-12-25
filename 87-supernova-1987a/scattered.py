"""How much of the light "inside the ring" is the ring's own, scattered inward by the telescope?

No telescope makes perfect points: a few per cent of a star's light ends up in a faint halo more than half an arcsecond
wide. The ring is fifteen times brighter than the debris inside it, so its halo matters. We measure what a star looks like
out to 2 arcsec on our own mosaics (core from stars of middling brightness, halo from Star 2, whose core is
overexposed), then build the ring out of several hundred such stars and look at what they shed on the debris.
"""

from __future__ import annotations

import json
import warnings
from functools import lru_cache

import numpy as np
from scipy import ndimage as ndi

import combine as M
import config as C
import mosaics
import necklace as N
import photometry as P
from gaia import comoving

OUT = C.WORK / "scattered.json"
R_MAX = 2.0                                   # arcsec
JOIN = (0.24, 0.44)                           # radii at which halo and core are matched


def cutout(img: np.ndarray, e: float, n: float, half: int) -> np.ndarray:
    """Square of (2 half + 1) pixels centred exactly on a place (cubic interpolation); NaN where no data."""
    y0, x0 = N.grid.MID + n / C.SCALE, N.grid.MID - e / C.SCALE
    k = np.arange(-half, half + 1)
    iy, ix = int(round(y0)), int(round(x0))
    s = np.s_[max(iy - half - 4, 0):iy + half + 5, max(ix - half - 4, 0):ix + half + 5]
    d = img[s]
    bad = ~np.isfinite(d)
    v = ndi.map_coordinates(np.where(bad, 0, d), np.meshgrid(y0 + k - s[0].start, x0 + k - s[1].start, indexing="ij"), order=3, cval=np.nan)
    b = ndi.map_coordinates(bad.astype(float), np.meshgrid(y0 + k - s[0].start, x0 + k - s[1].start, indexing="ij"), order=1, cval=1.0)
    return np.where(b > 0.05, np.nan, v)


@lru_cache(maxsize=None)
def star_image(camera: str, band: str) -> tuple[np.ndarray, dict]:
    """A star's image on the mosaics (kernel of 2 R_MAX, sum 1), averaged over all visits of a camera and band."""
    g, motion = mosaics.stars_and_motion()
    half, core = int(round(R_MAX / C.SCALE)), int(round(0.5 / C.SCALE))
    k = np.arange(-half, half + 1) * C.SCALE
    rr = np.hypot(*np.meshgrid(k, k))
    rc = rr[half - core:half + core + 1, half - core:half + core + 1]
    keys = [q for q, v in mosaics.info().items() if v["camera"] == camera and q.endswith("_" + band)]
    e, n, _ = comoving(g, 2008.0, motion[:2])
    r0 = np.hypot(e, n)
    dist = np.hypot(e[:, None] - e[None], n[:, None] - n[None])
    np.fill_diagonal(dist, 99)
    alone = np.array([dist[i][g.g < g.g[i] + 3].min() if (g.g < g.g[i] + 3).any() else 99 for i in range(len(g))])
    use = np.where((g.g > 17.0) & (g.g < 19.4) & (r0 > 1.6) & (np.abs(e) < 9.2) & (np.abs(n) < 9.2) & (alone > 0.75))[0]
    s2 = int(np.argmin(np.hypot(e + 1.90, n - 2.17)))
    bins = np.arange(0.0, R_MAX + 0.021, 0.02)
    cores, halos = [], []
    for q in keys:
        img = M.load(q[:10], band)
        v = mosaics.info()[q]
        ee, nn, _ = comoving(g, v["year"], motion[:2])
        sky = P.background(img)[0]
        for i in use:
            c = cutout(img, ee[i], nn[i], core)
            if np.isfinite(c).mean() < 0.98:
                continue
            c = np.where(np.isfinite(c), c, np.nanmedian(c)) - sky
            f = c[rc < 0.2].sum()
            if f > 0:
                cores.append(c / f)
        c = cutout(img, ee[s2], nn[s2], half) - sky                     # Star 2's halo, neighbours hidden
        kk = np.arange(-half, half + 1) * C.SCALE
        E, Nn = np.meshgrid(ee[s2] - kk, nn[s2] + kk)
        hide = np.zeros(c.shape, bool)
        for a, b, m in zip(ee, nn, g.g):
            if np.hypot(a - ee[s2], b - nn[s2]) > 0.05 and np.isfinite(m):
                hide |= np.hypot(E - a, Nn - b) < np.clip(0.18 * 10 ** (0.1 * (20.5 - m)), 0.12, 0.8)
        hide |= np.hypot(E, Nn) < 1.45                                      # the supernova itself
        c[hide] = np.nan
        prof = np.array([np.nanmedian(c[(rr >= a) & (rr < b)]) if np.isfinite(c[(rr >= a) & (rr < b)]).sum() > 8 else np.nan for a, b in zip(bins[:-1], bins[1:])])
        halos.append(prof)
    core_img = np.median(np.stack(cores), 0)
    mid = 0.5 * (bins[1:] + bins[:-1])
    core_prof = np.array([core_img[(rc >= a) & (rc < b)].mean() if ((rc >= a) & (rc < b)).any() else np.nan for a, b in zip(bins[:-1], bins[1:])])
    m = (mid > JOIN[0]) & (mid < JOIN[1])
    warnings.simplefilter("ignore", RuntimeWarning)                    # the outermost bins can be empty
    scaled = [h * np.nansum(core_prof[m]) / np.nansum(h[m]) for h in halos if np.isfinite(h[m]).all()]
    halo = np.nanmedian(np.stack(scaled), 0)
    # beyond 0.6 arcsec single bins are noisy: a power law through them
    far = (mid > 0.6) & (mid < 1.9) & np.isfinite(halo) & (halo > 0)
    c = np.polyfit(np.log(mid[far]), np.log(halo[far]), 1)
    prof = np.where(mid > 0.7, np.exp(np.polyval(c, np.log(np.maximum(mid, 0.02)))), halo)
    out = np.interp(rr, mid, np.where(np.isfinite(prof), prof, 0))
    w = np.clip((JOIN[1] - rc) / (JOIN[1] - JOIN[0]), 0, 1)                    # core -> halo, blended
    s = np.s_[half - core:half + core + 1, half - core:half + core + 1]
    out[s] = w * core_img + (1 - w) * out[s]
    out = np.clip(out, 0, None) * (rr <= R_MAX)
    total = out.sum()
    grow = {str(r): float(out[rr <= r].sum() / total) for r in (0.1, 0.2, 0.4, 0.6, 1.0)}
    half_max = rr[out > 0.5 * out.max()].max() * 2
    return out / total, dict(stars=len(cores), halos=len(scaled), slope=float(c[0]), within=grow, fwhm=float(half_max))


def nodes() -> tuple[np.ndarray, np.ndarray]:
    """Places of the artificial stars that make up the ring: 0.03 arcsec apart."""
    p, r = [], []
    for rho in np.arange(0.66, 1.241, 0.035):
        k = int(round(2 * np.pi * rho * 0.86 / 0.035))
        p += list((np.arange(k) + 0.5 * (len(r) % 2)) * 360 / k)
        r += [rho] * k
    return N.to_sky(np.array(p), np.array(r), **N.GEOMETRY)


@lru_cache(maxsize=None)
def _design(camera: str, band: str, step: int = 2, box: int = 80):
    """Images of all artificial stars at the ring's pixels, and at the pixels inside the ring."""
    K, _ = star_image(camera, band)
    half = K.shape[0] // 2
    c = C.NPIX // 2
    k = np.arange(c - box, c + box, step)
    X, Y = np.meshgrid(k, k)
    E, Nn = -(X - N.grid.MID) * C.SCALE, (Y - N.grid.MID) * C.SCALE
    phi, rho = N.from_sky(E, Nn, **N.GEOMETRY)
    ring = (rho > 0.62) & (rho < 1.28)
    e, n = nodes()
    spline = ndi.spline_filter(K, order=3)
    A = np.empty((X.size, len(e)), np.float32)
    for j, (a, b) in enumerate(zip(e, n)):
        A[:, j] = ndi.map_coordinates(spline, [half + (Nn.ravel() - b) / C.SCALE, half - (E.ravel() - a) / C.SCALE], order=3, prefilter=False)
    return np.s_[c - box:c + box:step, c - box:c + box:step], ring, A, E, Nn


def ring_light(img: np.ndarray, camera: str, band: str) -> tuple[np.ndarray, tuple, dict]:
    """The ring's light alone, everywhere: fitted where the ring is, computed where it is not."""
    s, ring, A, E, Nn = _design(camera, band)
    sky = P.background(img)[0]
    d = img[s] - sky
    ok = ring & np.isfinite(d)
    y = np.clip(d[ok], 1e-3 * np.nanmax(d[ok]), None).astype(np.float32)
    B = A[ok.ravel()]
    # Richardson-Lucy: start with equal stars, and keep multiplying each by how much too faint the model is around it.
    # Brightnesses can never turn negative, and the ring's total light is right from the first round on.
    seen = B.sum(0)
    x = np.full(B.shape[1], y.sum() / B.sum(), np.float32)
    for _ in range(400):
        x *= (B.T @ (y / (B @ x))) / seen
    model = (A @ x).reshape(d.shape)
    return model, (E, Nn), dict(misfit=float(np.std((d[ok] - model[ok])) / np.mean(y)), total=float(x.sum() * C.SCALE**2))


def inside(model: np.ndarray, places: tuple, a: float, q: float, pa: float) -> float:
    """Flux of the scattered light within an ellipse."""
    E, Nn = places
    t = np.radians(pa)
    u, v = E * np.sin(t) + Nn * np.cos(t), (E * np.cos(t) - Nn * np.sin(t)) / q
    m = np.clip((a - np.hypot(u, v)) / (2 * C.SCALE) + 0.5, 0, 1)                 # soft edge: half-covered pixels count half
    return float((model * m).sum()) * (2 * C.SCALE) ** 2


def run(log=print, force: bool = False) -> dict:
    done = json.loads(OUT.read_text()) if OUT.exists() and not force else {}
    for k, v in mosaics.info().items():
        b = k[-1]
        if b not in "RB" or k in done:
            continue
        img = M.load(k[:10], b)
        model, places, q = ring_light(img, v["camera"], b)
        day = v["day"]
        done[k] = dict(day=day, camera=v["camera"], band=b, misfit=q["misfit"], ring_total=q["total"],
                       debris=inside(model, places, P.semi_major(P.DEBRIS["speed"], day), P.DEBRIS["q"], P.DEBRIS["pa"]),
                       centre=inside(model, places, P.semi_major(P.CENTRE_SPEED, day), 1.0, 0.0))
    for cam in ("WFPC2", "HRC", "UVIS"):
        for b in "RB":
            i = star_image(cam, b)[1]
            log(f"{cam} {b}: star image from {i['stars']} star pictures, {i['fwhm'] * 1e3:.0f} mas wide, {i['within']['0.4'] * 100:.1f}% of the light within 0.4 arcsec, halo falls as r^{i['slope']:.2f}")
    OUT.write_text(json.dumps(dict(sorted(done.items())), indent=1))
    return done


if __name__ == "__main__":
    import literature as T
    import lightcurves as L
    d = run()
    ph = json.loads(L.OUT.read_text())
    for k, v in d.items():
        if v["camera"] != "UVIS":
            print(k, f"scattered share of debris {v['debris'] / ph[k]['debris'] * 100:.1f}%, centre {v['centre'] / ph[k]['centre'] * 100:.1f}%, misfit {v['misfit']:.3f}")
            continue
        t = T.ROSU_SCATTER[v["band"]]
        near = min(t, key=lambda x: abs(x - v["day"]))
        print(k, f"scattered share of debris {v['debris'] / ph[k]['debris'] * 100:.1f}%, centre {v['centre'] / ph[k]['centre'] * 100:.1f}%, misfit {v['misfit']:.3f}", t[near] if abs(near - v["day"]) < 5 else "")
