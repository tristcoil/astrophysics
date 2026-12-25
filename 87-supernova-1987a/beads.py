"""The necklace: bead by bead, when did it light up, when was it brightest, how fast does it move?

The ring is unrolled (necklace.py) at every visit and cut into segments, one per hot spot, at the dark gaps between them.
Nothing is lost that way: the segments add up to the whole ring.
"""

from __future__ import annotations

import json

import numpy as np
from scipy import ndimage as ndi

import combine as M
import config as C
import lightcurves as L
import mosaics
import necklace as N
import photometry as P

OUT = C.WORK / "beads.json"
MAPS = C.WORK / "necklace.npz"
HRC_BLUR = 21.9e-3                                      # arcsec: sigma that turns HRC's 63-mas stars into the 81 mas of the other two


def polar_maps(band: str, force: bool = False) -> dict:
    """Unrolled ring at all visits of a band, all at the same sharpness -> day, camera, maps (visit, rho, phi)."""
    p = MAPS.with_name(f"necklace_{band}.npz")
    keys = [k for k in mosaics.info() if k.endswith("_" + band)]
    if p.exists() and not force:
        with np.load(p) as z:
            if z["keys"].tolist() == keys:
                return {k: z[k] for k in z.files}
    day, cam, maps, raw = [], [], [], []
    for k in keys:
        v = mosaics.info()[k]
        img = M.load(k[:10], band)
        sky = P.background(img)[0]
        d, o = N.filled(img, 130)
        full = np.full_like(img, sky)
        c = C.NPIX // 2
        full[c - 130:c + 130, c - 130:c + 130] = d
        raw.append(N.unroll(full, sky).astype(np.float32))
        if v["camera"] == "HRC":
            full = ndi.gaussian_filter(full, HRC_BLUR / C.SCALE)
        maps.append(N.unroll(full, sky).astype(np.float32))
        day.append(v["day"])
        cam.append(L.stretch(v["camera"], v["day"]))
    out = dict(keys=np.array(keys), day=np.array(day), camera=np.array(cam), maps=np.array(maps), raw=np.array(raw))
    np.savez_compressed(p, **out)
    return out


def camera_factors(band: str) -> np.ndarray:
    """Factor for each visit that brings its fluxes to the UVIS scale without dust, from the whole ring's light curve."""
    s = L.series(band, "ring")
    return s["flux"] / (s["raw"] / s["red"])


def find(maps: dict, n_min: int = 24) -> dict:
    """Hot spots: peaks of brightness along the ridge, on the sharpest images (HRC, 2004-2006), and the gaps between."""
    use = (maps["camera"] == "HRC") & (maps["day"] > 6400)
    pol = np.median(maps["raw"][use], 0)
    r = (N.RHO > 0.70) & (N.RHO < 0.95)
    ridge = ndi.gaussian_filter1d(pol[r].max(0), 1.2, mode="wrap")
    n = len(ridge)
    top = [i for i in range(n) if ridge[i] > ridge[i - 1] and ridge[i] >= ridge[(i + 1) % n]]
    # keep a peak only if it stands out from the gaps on both sides by 6%
    while True:
        gaps = [int((a + np.argmin(ridge[np.arange(a, b if b > a else b + n) % n])) % n) for a, b in zip(top, top[1:] + top[:1])]
        depth = [min(1 - ridge[gaps[j - 1]] / ridge[t], 1 - ridge[gaps[j]] / ridge[t]) for j, t in enumerate(top)]
        j = int(np.argmin(depth))
        if depth[j] > 0.06 or len(top) <= n_min:
            break
        top.pop(j)
    return dict(phi=[float(N.PHI[t]) for t in top], gaps=gaps, ridge=ridge)


def light(maps: dict, spots: dict, factors: np.ndarray, inner=P.RING["inner"], outer=P.RING["outer"]) -> np.ndarray:
    """Flux of each segment at each visit (visits x segments)."""
    f = np.stack([N.per_degree(m, inner, outer) for m in maps["maps"]]) * factors[:, None]
    n, g = f.shape[1], spots["gaps"]
    out = []
    for j in range(len(g)):
        a, b = g[j - 1], g[j]
        k = np.arange(a, b if b > a else b + n) % n
        out.append(f[:, k].sum(1))
    return np.stack(out, 1)


def history(day: np.ndarray, f: np.ndarray, scatter: float = 0.02) -> dict:
    """Smooth curve through one bead's light curve: quiet level, half-rise, peak, and how fast it fades."""
    s = L.smooth(day, np.log(np.clip(f, 1e-20, None)), np.array(["UVIS"] * len(day)), np.zeros(len(day)), floor=scatter)
    t = np.arange(day[0], day[-1] + 1, 10.0)
    m = np.exp(s["predict"](t)[0])
    i = int(np.argmax(m))
    quiet = float(m[(t > 3500) & (t < 4900)].min())
    half = quiet + 0.5 * (m[i] - quiet)
    up = np.where((m[:i + 1] >= half) & (t[:i + 1] > 4000))[0]
    # first doubling over the quiet level: when the shock had clearly arrived
    on = np.where((m[:i + 1] >= 1.5 * quiet) & (t[:i + 1] > 3500))[0]
    late = t > t[i] + 1200
    e = np.polyfit(t[late], np.log(m[late]), 1)[0] if late.sum() > 50 else np.nan
    return dict(quiet=quiet, peak=float(m[i]), peak_day=float(t[i]), on_day=float(t[on[0]]) if len(on) else np.nan, half_day=float(t[up[0]]) if len(up) else np.nan,
                fade_days=float(-1 / e) if e < 0 else np.nan, last=float(m[-1]), last_share=float(m[-1] / m[i]))


def motion(maps: dict, spots: dict, first: float = 7700.0, last: float = 1e9) -> dict:
    """Radius of each bead's ridge at each visit, and straight lines through them."""
    n = len(N.PHI)
    g = spots["gaps"]
    r = np.full((len(maps["day"]), len(g)), np.nan)
    ok = (N.RHO > 0.62) & (N.RHO < 1.05)
    for i, pol in enumerate(maps["maps"]):
        for j in range(len(g)):
            a, b = g[j - 1], g[j]
            k = np.arange(a, b if b > a else b + n) % n
            y = pol[:, k].mean(1)[ok]
            x = N.RHO[ok]
            c = int(np.argmax(ndi.gaussian_filter1d(y, 1.5)))
            s = slice(max(c - 4, 0), c + 5)
            q = np.polyfit(x[s] - x[c], y[s], 2)
            if q[0] < 0 and abs(q[1] / 2 / q[0]) < 0.05:
                r[i, j] = x[c] - q[1] / 2 / q[0]
    k = C.kms_per_mas_day()
    m = (maps["day"] > first) & (maps["day"] < last)
    t = maps["day"][m]
    speed, err = [], []
    for j in range(len(g)):
        y = r[m, j] * 1e3
        w = np.isfinite(y)
        for _ in range(3):
            c = np.polyfit(t[w], y[w], 1)
            z = y - np.polyval(c, t)
            sd = max(1.4826 * np.nanmedian(np.abs(z[w])), 0.5)
            w = np.isfinite(y) & (np.abs(z) < 4 * sd)
        speed.append(c[0] * k)
        err.append(np.std(z[w], ddof=2) / np.sqrt(w.sum()) / np.std(t[w]) * k)
    return dict(radius=r, speed=np.array(speed), err=np.array(err))


def run(log=print) -> dict:
    maps = {b: polar_maps(b) for b in "RB"}
    spots = find(maps["R"])
    out = dict(spots=dict(phi=spots["phi"], gaps=[int(v) for v in spots["gaps"]]))
    for b in "RB":
        f = light(maps[b], spots, camera_factors(b))
        mv = motion(maps[b], spots)
        h = [history(maps[b]["day"], f[:, j]) for j in range(f.shape[1])]
        out[b] = dict(day=maps[b]["day"].tolist(), flux=f.tolist(), beads=h, radius=mv["radius"].tolist(), speed=mv["speed"].tolist(), e_speed=mv["err"].tolist())
        p = np.array([q["peak_day"] for q in h])
        log(f"{b}: {len(h)} beads, half-rise {np.nanmin([q['half_day'] for q in h]):.0f}-{np.nanmax([q['half_day'] for q in h]):.0f}, peaks day {p.min():.0f}-{p.max():.0f}, median {np.median(p):.0f}; speed after day 7,700: median {np.median(mv['speed']):.0f} km/s")
    OUT.write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    run()
