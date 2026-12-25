"""What changed between 1995 and 2014? Difference images after matching sharpness, brightness and motion.

The 2014 mosaic is blurred to 1995's sharpness, moved by the common motion of the gas, scaled to the brightness of
the 1995 filter, and compared with every original 1995 pixel. What is left over is noise, stars that moved by
themselves, variable stars, and gas that did something its surroundings did not.

    python changes.py
"""

from __future__ import annotations

import json
import warnings

import numpy as np
from astropy.io import fits
from scipy import ndimage as ndi

import combine as M
import config as C
import exposures as E
import mosaics
import motions as V

PAIRS = {"F673N": ("F673N", "F673N"), "Halpha": ("F656N", "F657N"), "F502N": ("F502N", "F502N")}


def poly(X, Y, n: int = 2) -> list[np.ndarray]:
    x, y = X / C.NPIX * 2 - 1, Y / C.NPIX * 2 - 1
    return [x**i * y**j for i in range(n + 1) for j in range(n + 1 - i)]


def setup(kind: str, solved=None, late: str = "2014"):
    """Everything the comparison of one filter pair needs: cleaned 1995 chips, their grid positions, stars."""
    f95, flate = PAIRS[kind]
    pairs, al, info = solved or mosaics.solve_1995("dr4")
    img, err = M.load(late, flate), M.load(late, flate, "ERR")
    g = mosaics.gaia_stars("dr4", 21.5)
    y0 = pairs[f95][0].year
    y1 = float(_epoch(late, flate))
    ext = V.find_stars(img, err)
    return dict(pairs=pairs, al=al, f95=f95, flate=flate, img=img, err=err, g=g, y0=y0, y1=y1, ext=ext,
                mask=V.star_mask(y0, y1, g, ext), stars=V.kernel_stars(y0, y1, g, ext))


def _epoch(epoch: str, filt: str) -> float:
    with fits.open(mosaics.path(epoch, filt)) as h:
        return h[0].header["EPOCH"]


def difference(s: dict, motion_mas=(0.0, 0.0), kernels: dict | None = None, starlight: bool = False) -> dict:
    """1995 minus matched 2014 on the grid, in units of 1995's surface brightness, with its noise map.

    `starlight`: also fit a share of the 1995 starlight image (F547M). The 2014 filter is wider and lets in more of
    the starlight that dust scatters, which would otherwise draw false rims."""
    m = np.array(motion_mas) / V.MAS
    diff, matched = [], []
    for f in s["pairs"][s["f95"]]:
        pm = M.pixmap(f, s["al"][s["f95"], f.chip])
        k = (kernels or {}).get(f.chip) or V.star_kernel_1995(f, pm, s["img"], s["stars"])
        f547 = V.starlight_1995(s["pairs"]["F547M"][f.chip - 1]) if starlight else None
        c = V.prepare(f, s["al"][s["f95"], f.chip], s["img"], s["mask"], pm=pm, star_kernel=k, starlight=f547, share=None)
        t = c.lookup(c.X + m[0], c.Y + m[1])
        P = poly(c.X, c.Y)
        scale = np.median(np.abs(c.data[c.good]))
        cols = np.stack([p * t for p in P] + [p * scale for p in P], -1)
        A_, d, sg = cols[c.good], c.data[c.good], c.sig[c.good]
        keep, se = np.ones(len(d), bool), sg.copy()
        for _ in range(4):
            W = A_[keep] / se[keep, None]
            nrm = np.sqrt((W**2).sum(0))
            p = np.linalg.solve((W / nrm).T @ (W / nrm) + 1e-9 * np.eye(W.shape[1]), (W / nrm).T @ (d[keep] / se[keep])) / nrm
            r = d - A_ @ p
            se = np.hypot(sg, 0.05 * np.abs(A_ @ p))
            keep = np.abs(r) < 4 * se
        model = cols @ p
        ok = ~f.bad & np.isfinite(c.sig) & (c.X > 5) & (c.X < C.NPIX - 6) & (c.Y > 5) & (c.Y < C.NPIX - 6)
        diff.append((c.data - model, f.exptime * ok, c.sig**2, pm))
        matched.append((model, f.exptime * ok, c.sig**2, pm))
    d, w, e = M._drizzle(diff, 1.0, var=True)
    md, _, _ = M._drizzle(matched, 1.0, var=True)
    return dict(diff=d, err=e, model=md, weight=w)


def significance(r: dict, mask: np.ndarray, size: float = 4.0) -> np.ndarray:
    """Difference / noise at a resolution of `size` grid pixels, 5% of the light allowed for imperfect matching."""
    ok = np.isfinite(r["diff"]) & ~mask
    z = np.where(ok, r["diff"], 0) / np.where(np.isfinite(r["err"]), np.hypot(r["err"], 0.05 * np.abs(np.nan_to_num(r["model"]))), 1)
    w = ndi.gaussian_filter(ok.astype(float), size)
    q = ndi.gaussian_filter(z, size) / np.maximum(w, 0.3) * np.sqrt(4 * np.pi) * size / 2.5      # 0.1" pixels: noise is correlated
    return np.where(w > 0.9, q, 0)


def strongest(q: np.ndarray, n: int = 30, clear: int = 60) -> list[dict]:
    """The highest and lowest points of a significance map, at least `clear` pixels apart."""
    out, a = [], np.abs(q)
    for _ in range(n):
        j, i = np.unravel_index(a.argmax(), a.shape)
        out.append(dict(x=int(i), y=int(j), snr=round(float(q[j, i]), 1)))
        a[max(0, j - clear):j + clear, max(0, i - clear):i + clear] = 0
    return out


def run(kinds=("F673N", "Halpha"), log=print) -> dict:
    """Difference images with the library kernels and the common motion of the gas, and the largest changes.

    One line alone is not enough: cosmic rays that hit the same spot in both exposures of a pair, and rims where
    the two H-alpha filters disagree, look like changes. What counts is a change of the same sign in both lines."""
    import jets
    solved = mosaics.solve_1995("dr4")
    pairs = json.loads((C.WORK / "drift.json").read_text())["pairs"]
    gas = pairs["[S II] 1995-2014"]["library"]["V"]
    yy, xx = np.mgrid[0:C.NPIX, 0:C.NPIX].astype(np.float32)
    sharp = np.nan_to_num(M.load("2014", "F673N"))
    out, maps = dict(motion_mas=gas, noise={}), []
    for kind in kinds:
        s = setup(kind, solved)
        late = E.load(C.exposures("2014", s["flate"])[0])[0]
        ker = {f.chip: V.library_kernel(f, M.pixmap(f, s["al"][s["f95"], f.chip]), late) for f in s["pairs"][s["f95"]]}
        r = difference(s, gas, ker, starlight=True)
        fits.HDUList([fits.PrimaryHDU()] + [fits.ImageHDU(r[k].astype(np.float32), name=k.upper()) for k in ("diff", "err", "model")]).writeto(
            C.WORK / f"difference_{kind}.fits", overwrite=True)
        mask = s["mask"].copy()
        for x, y, q in jets.glare():
            mask |= (xx - x) ** 2 + (yy - y) ** 2 < q**2
        z = (r["diff"] / r["err"])[np.isfinite(r["diff"]) & ~mask]
        out["noise"][kind] = round(float(1.4826 * np.median(np.abs(z - np.median(z)))), 3)
        maps.append(significance(r, mask))
        log(f"{kind}: difference 1995 - 2014 scatters {out['noise'][kind]} x the photon noise")
    a, b = maps
    out["both_lines"] = strongest(np.where(a * b > 0, np.sign(a) * np.minimum(np.abs(a), np.abs(b)), 0), n=20)
    for t in out["both_lines"]:
        c = sharp[max(0, t["y"] - 25):t["y"] + 26, max(0, t["x"] - 25):t["x"] + 26]
        star = c[10:-10, 10:-10].max() > 4 * np.median(c)
        t["what"] = next((n for n, (q, _) in jets.BOXES.items() if q[0] - 15 < t["x"] < q[1] + 15 and q[2] - 15 < t["y"] < q[3] + 15), "glow beside ES-2" if np.hypot(t["x"] - jets.ES2[0], t["y"] - jets.ES2[1]) < 20 else "star" if star else "")
    log("largest changes with the same sign in both lines (+: brighter in 1995): " + ", ".join(f"({t['x']}, {t['y']}) {t['snr']:+.0f} {t['what']}" for t in out["both_lines"]))
    (C.WORK / "changes.json").write_text(json.dumps(out, indent=1))
    return out


def load(kind: str, name: str = "DIFF") -> np.ndarray:
    with fits.open(C.WORK / f"difference_{kind}.fits") as h:
        return h[name].data.astype(np.float32)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    run(log=lambda s: print(s, flush=True))
