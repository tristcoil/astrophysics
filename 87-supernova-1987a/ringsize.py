"""How large is the ring on the sky? Fits of a blurred, glowing ellipse to every narrow-band image of 1990-2001.

Two cameras, two ways of knowing what a point looks like: for the Faint Object Camera (with Hubble's flawed mirror until
December 1993) the images' own Star 2, for WFPC2 the library of measured star shapes. Both are tied to Gaia. What comes
out is `a`, the radius at which the ring is brightest, in the plane of the ring.
"""

from __future__ import annotations

import json

import numpy as np
from scipy import ndimage as ndi

import align as A
import config as C
import epsf
import exposures as E
import foc
import mosaics
import ringfit as RF
from gaia import comoving

OUT = C.WORK / "ringsize.json"
LINE = {"F501N": "[O III]", "F486N": "H-beta", "F502N": "[O III]", "F656N": "H-alpha", "F658N": "[N II]"}


def _stars(g, year, motion):
    e, n, _ = comoving(g, year, motion)
    pick = lambda a, b: int(np.argmin(np.hypot(e - a, n - b)))  # noqa: E731
    return e, n, pick(-1.90, 2.17), pick(1.48, -0.78), pick(-1.87, -0.98)


def foc_shots() -> dict[str, list]:
    """Cutouts of the FOC images, grouped by visit and filter -> {key: [(image, shot), ...]}."""
    g, motion = mosaics.stars_and_motion()
    ims = foc.load()
    plates, sky = [], []
    for im in ims:
        s = _stars(g, im.year, motion[:2])
        sky.append(s)
        plates.append(foc.solve_plate(im, g, s[0], s[1]))
    e, n, s2, *_ = sky[0]
    near = [int(i) for i in np.where((g.g < 20) & (np.hypot(e, n) > 1.2))[0]]
    early = [k for k, im in enumerate(ims) if im.day < 2450]
    late = [k for k, im in enumerate(ims) if im.day > 2520]
    shape = {True: foc.star_shape([ims[k] for k in early if ims[k].filter == "F501N"], [plates[k] for k in early if ims[k].filter == "F501N"], s2, near),
             False: foc.star_shape([ims[k] for k in late], [plates[k] for k in late], s2, near)}
    # one plate scale per visit: the camera's scale drifts slowly with its electron optics, not from image to image
    day = np.array([round(im.day) for im in ims])
    out: dict[str, list] = {}
    for d in np.unique(day):
        k = np.where(day == d)[0]
        w = np.array([1 / np.hypot(plates[i].e_scale / plates[i].scale, 0.002) ** 2 for i in k])
        s = np.array([plates[i].scale for i in k])
        mean = float((w * s).sum() / w.sum())
        for i in k:
            im, p, (es, ns, _, s3, sf) = ims[i], plates[i], sky[i]
            half = 72 if im.day < 2450 else 100
            Q = p.A * p.scale / mean
            ix, iy = int(round(p.p0[0])), int(round(p.p0[1]))
            y1, y2, x1, x2 = max(iy - half, 0), iy + half + 1, ix - half, ix + half + 1
            sig = np.sqrt(np.maximum(ndi.gaussian_filter(im.data, 2.0)[y1:y2, x1:x2], 0.3))
            shot = RF.Shot(im.data[y1:y2, x1:x2], sig, im.bad[y1:y2, x1:x2], p.p0 - np.array([x1, y1]), Q, shape[im.day < 2450], 1,
                           [(es[s3], ns[s3]), (es[sf], ns[sf])], 2)
            out.setdefault(f"{d}_{im.filter}", []).append((im, shot, mean, float(1 / np.sqrt(w.sum()))))
    return out


def wfpc2_shots(epoch: str, band: str, filt: str | None = None) -> list:
    """Cutouts of WFPC2 exposures of one visit, cosmic rays masked, with the library's star shape."""
    g, motion = mosaics.stars_and_motion()
    info = mosaics.info()[f"{epoch}_{band}"]
    out = []
    for e in C.exposures(epoch, band):
        if (filt and e.filter != filt) or e.name not in info["frames"]:
            continue
        f = E.load(e)
        al = A.from_info(info["frames"][f.name])
        cr = mosaics.mask(epoch, band, f.name, f.data.shape)
        # local linear map: east, north (arcsec) -> pixels, from the frame's own geometry
        gx, gy = np.meshgrid(np.arange(330, 520, 10.0), np.arange(330, 520, 10.0))
        X, Y = al(*A.to_grid(f, gx.ravel(), gy.ravel()))
        ee, nn = -(X - A.grid.MID) * C.SCALE, (Y - A.grid.MID) * C.SCALE
        near = np.hypot(ee, nn) < 1.6
        T = np.stack([np.ones(near.sum()), ee[near], nn[near]], 1)
        cx, *_ = np.linalg.lstsq(T, gx.ravel()[near], rcond=None)
        cy, *_ = np.linalg.lstsq(T, gy.ravel()[near], rcond=None)
        p0, Q = np.array([cx[0], cy[0]]), np.array([cx[1:], cy[1:]])
        half = 36
        ix, iy = int(round(p0[0])), int(round(p0[1]))
        s = np.s_[iy - half:iy + half + 1, ix - half:ix + half + 1]
        unit = float(np.nanmedian(f.sigma()[s]))
        es, ns, _, s3, sf = _stars(g, f.year, motion[:2])
        psf = np.clip(epsf.at(epsf.library_name("WFPC2", f.filter), *epsf.position_in_library("WFPC2", 1, *p0)), 0, None)
        shot = RF.Shot(f.data[s] / unit, f.sigma()[s] / unit, (f.bad | cr)[s], p0 - np.array([ix - half, iy - half]), Q, psf, epsf.OVER,
                       [(es[s3], ns[s3]), (es[sf], ns[sf])], 1)
        out.append((f, shot))
    return out


def summary(key: str, day: float, filt: str, camera: str, r: dict, scale: float, e_scale: float, n: int) -> dict:
    e = r["err"]
    k = 1 + r["s"] ** 2 / r["a"] ** 2                        # from the brightest radius to the light-weighted mean radius
    return dict(day=round(day, 1), filter=filt, line=LINE[filt], camera=camera, images=n, a=r["a"], e_a=float(np.hypot(e["a"], r["a"] * e_scale)), e_fit=e["a"], mean_radius=r["a"] * k,
                q=r["q"], e_q=e["q"], pa=r["pa"], e_pa=e["pa"], sigma=r["s"], e_sigma=e["s"], centre=[r["e0"], r["n0"]], e_centre=float(np.hypot(e["e0"], e["n0"]) / np.sqrt(2)),
                debris_sigma=r["sd"], chi2=r["chi2"], scale=scale, e_scale=e_scale)


def run(log=print) -> dict:
    out = {}
    for key, group in foc_shots().items():
        r = RF.fit([s for _, s, _, _ in group])
        im = group[0][0]
        out[key] = summary(key, float(np.mean([q[0].day for q in group])), im.filter, "FOC", r, group[0][2] * 1e3, group[0][3], len(group))
    for k, v in mosaics.info().items():
        e, b = k.split("_")
        if v["camera"] != "WFPC2" or b not in "OH" or v["day"] > 5500:
            continue
        shots = wfpc2_shots(e, b)
        r = RF.fit([s for _, s in shots])
        out[f"{round(v['day'])}_{v['filter']}"] = summary(k, v["day"], v["filter"], "WFPC2", r, 1e3 / np.sqrt(abs(np.linalg.det(shots[0][1].A))), 3e-4, len(shots))
    out = dict(sorted(out.items(), key=lambda t: t[1]["day"]))
    for k, r in out.items():
        log(f"day {r['day']:.0f} {r['camera']} {r['filter']} {r['line']}: a = {r['a'] * 1e3:.1f} +- {r['e_a'] * 1e3:.1f} mas, q = {r['q']:.3f}, PA {r['pa']:.1f}, thickness {r['sigma'] * 1e3:.0f} mas, centre E{r['centre'][0] * 1e3:.0f} N{r['centre'][1] * 1e3:.0f}, chi2 {r['chi2']:.2f}")
    OUT.write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    run()
