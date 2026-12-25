"""Does the method give the right answer? A made-up 1995 night with known motions, measured like the real one.

This is a simulation, and only a test of the tools: none of its numbers say anything about the real pillars.

The 2014 [S II] mosaic, with its stars taken out, serves as the true sky. For the made-up 1995 night

  * the whole field is moved by DRIFT,
  * every surface is pushed outward by RETREAT along its own normal (so that it has "retreated" by 2014),
  * small bright knots, as bright as the real ones, are added at random places and move fast in random directions.

Both cameras then look at their sky through their measured star images, stars and noise are added, and the
result goes through the same functions as the real data, with three ways of matching the sharpness: the PSF
library, the stars of the field, and a plain round blur. A second made-up night has no retreat at all.

    python simulate.py
"""

from __future__ import annotations

import json
import multiprocessing as mp
import os
import time
import warnings

import numpy as np
from scipy import ndimage as ndi
from scipy.signal import fftconvolve

import align as A
import changes as H
import combine as M
import config as C
import drift
import epsf
import exposures as E
import grid
import jets
import motions as V

DRIFT = np.array([18.0, -27.0])            # mas, right and up: about the drift of the cluster in 19.4 years
RETREAT = 10.0                             # mas: far more than expected, so that a failure would show
KNOTS, KNOT_FWHM, KNOT_HEIGHT, KNOT_MOTION = 30, 0.25, 0.9, 240.0   # number, arcsec, times the local nebula, mas
KINDS = ("library", "stars", "round")
OUT, TABLES = C.WORK / "simulate.json", C.WORK / "simulate_tables.npz"
_S: dict = {}


def on_grid(psf: np.ndarray, J: np.ndarray, half: int) -> np.ndarray:
    """A library PSF resampled to grid pixels, sum 1."""
    gy, gx = np.mgrid[-half:half + 1, -half:half + 1].astype(float)
    i = np.linalg.inv(J)
    p = ndi.map_coordinates(psf, [epsf.HALF + epsf.OVER * (i[1, 0] * gx + i[1, 1] * gy), epsf.HALF + epsf.OVER * (i[0, 0] * gx + i[0, 1] * gy)],
                            order=3, mode="constant", cval=0)
    return p / p.sum()


def star_field(X, Y, flux, P: np.ndarray) -> np.ndarray:
    half = P.shape[0] // 2
    out = np.zeros((C.NPIX, C.NPIX))
    for x, y, f in zip(X, Y, flux):
        i, j = int(round(x)), int(round(y))
        if np.isfinite(f) and half + 2 < i < C.NPIX - 3 - half and half + 2 < j < C.NPIX - 3 - half:
            out[j - half:j + half + 1, i - half:i + half + 1] += f * ndi.shift(P, (y - j, x - i), order=3, mode="constant")
    return out


def blob(X, Y, x: float, y: float) -> np.ndarray:
    s = KNOT_FWHM / C.SCALE / 2.3548
    return np.exp(-0.5 * ((X - x) ** 2 + (Y - y) ** 2) / s**2)


def add_blob(img: np.ndarray, x: float, y: float, height: float) -> None:
    j, i = int(round(y)), int(round(x))
    s = np.s_[j - 15:j + 16, i - 15:i + 16]
    yy, xx = np.mgrid[s]
    img[s] += height * blob(xx, yy, x, y)


def choose_knots(S: np.ndarray, mask: np.ndarray, rng) -> list[tuple]:
    """Random places on the pillars and around them, about as dark as those of the real knots, away from stars."""
    free = ndi.uniform_filter(mask.astype(np.float32), 51) < 1e-6
    level = ndi.uniform_filter(S, 25)
    ok = free & (level > 3.5e-17) & (level < 1.2e-16)
    ok[:150], ok[-150:], ok[:, :150], ok[:, -150:] = False, False, False, False
    j, i = np.where(ok[::5, ::5])
    out: list[tuple] = []
    for k in rng.permutation(len(j)):
        y, x = 5 * int(j[k]), 5 * int(i[k])
        if all(np.hypot(x - q[0], y - q[1]) > 110 for q in out):
            th = rng.uniform(0, 2 * np.pi)
            out.append((x, y, KNOT_MOTION * np.array([np.cos(th), np.sin(th)]), KNOT_HEIGHT * float(level[y, x])))
        if len(out) == KNOTS:
            break
    return out


def build(filt: str = "F673N") -> None:
    """The made-up skies and the made-up 2014 mosaic; everything the four chips share."""
    rng = np.random.default_rng(84)
    s = H.setup(filt)
    S = drift.starless(s["img"], s["mask"])
    nrm = drift.normals(S, drift.surface_map())
    yy, xx = np.mgrid[0:C.NPIX, 0:C.NPIX].astype(np.float32)
    seen95 = np.zeros((C.NPIX, C.NPIX), bool)
    for f in s["pairs"][s["f95"]][1:]:
        pm = M.pixmap(f, s["al"][s["f95"], f.chip])[60:-20, 60:-20]
        i, j = np.round(pm[..., 0]).astype(int).ravel(), np.round(pm[..., 1]).astype(int).ravel()
        k = (i > 0) & (i < C.NPIX) & (j > 0) & (j < C.NPIX)
        seen95[j[k], i[k]] = True
    knots = choose_knots(S, s["mask"] | ~ndi.binary_dilation(seen95, iterations=2), rng)
    # the 1995 sky: what sat at x + m in 2014 was at x in 1995
    coef, early = ndi.spline_filter(S, order=3), {}
    for r in (RETREAT, 0.0):
        mx, my = (DRIFT[0] - r * nrm[0]) / V.MAS, (DRIFT[1] - r * nrm[1]) / V.MAS
        q = ndi.map_coordinates(coef, [yy + my, xx + mx], order=3, prefilter=False, mode="nearest")
        for x, y, m, h in knots:
            add_blob(q, x - (m[0] + DRIFT[0]) / V.MAS, y - (m[1] + DRIFT[1]) / V.MAS, h)
        early[r] = q.astype(np.float32)
    late = S.copy()
    for x, y, m, h in knots:
        add_blob(late, x, y, h)
    f14 = E.load(C.exposures("2014", filt)[0])[0]
    P14 = on_grid(epsf.at(epsf.library_name(f14.instrument, filt), f14.data.shape[1] / 2, f14.data.shape[0] / 2), V.axes(f14), 14)
    g = s["g"]
    flux = 10 ** (-0.4 * g.g) * 2.2e-9 / C.SCALE**2              # G magnitude -> erg/s/cm2/A, on one grid pixel
    r0, r1 = A.star_positions(g, s["y0"]), A.star_positions(g, s["y1"])
    T = fftconvolve(late, P14, mode="same") + star_field(*grid.sky_to_grid(r1[0], r1[1]), flux, P14)
    T = (T + rng.normal(size=T.shape) * np.nan_to_num(s["err"], nan=float(np.nanmedian(s["err"])))).astype(np.float32)
    _S.update(s, early=early, template=T, late_frame=f14, flux=flux, stars95=grid.sky_to_grid(r0[0], r0[1]), knots=knots,
              pattern=drift.retreat_pattern(S, nrm))


def _chip_task(chip: int) -> dict:
    """One made-up 1995 chip: observe, match, measure every patch and every knot."""
    s = _S
    f = s["pairs"][s["f95"]][chip - 1]
    pm = M.pixmap(f, s["al"][s["f95"], chip])
    ny, nx = f.data.shape
    b = M.box_of(pm)
    b = tuple(slice(max(0, q.start - 40), min(C.NPIX, q.stop + 40)) for q in b)
    pos = [pm[..., 1] - b[0].start, pm[..., 0] - b[1].start]
    P95 = on_grid(epsf.at(epsf.library_name(f.instrument, f.filter), *epsf.position_in_library("WFPC2", chip, nx / 2, ny / 2)), V.axes(f), 30)
    points = star_field(*s["stars95"], s["flux"], P95)[b]
    real = float(np.nanmedian(f.data[~f.bad]) / np.nanmedian(s["img"][b]))       # the 1995 filter is narrower: brighter per angstrom
    out: dict = dict(chip=chip, knots=[], tables={})
    lib = V.library_kernel(f, pm, s["late_frame"])
    for r, sky in s["early"].items():
        seen = ndi.map_coordinates(fftconvolve(sky[b], P95, mode="same") + points, pos, order=3, mode="nearest") * real
        fake = E.Frame(**{k: v for k, v in f.__dict__.items() if k in E.Frame.__dataclass_fields__})
        fake.sig = f.sig
        noise = np.random.default_rng(840 + chip).normal(size=seen.shape)          # the same noise in both scenes
        fake.data = (seen + noise * np.nan_to_num(f.sig, nan=0.0)).astype(np.float32)
        for kind in KINDS if r else ("library",):
            k = lib if kind == "library" else V.star_kernel_1995(fake, pm, s["template"], s["stars"]) if kind == "stars" else None
            if kind == "stars" and k is None:
                continue
            c = V.prepare(fake, s["al"][s["f95"], chip], s["template"], s["mask"], pm=pm, star_kernel=k)
            p = V.motion_map([c], size=drift.SIZE, step=drift.SIZE, plane=True)
            if p:
                out["tables"][kind if r else "library, no retreat"] = V.table(p)
            if kind == "library" and r:
                out["knots"] = _measure_knots(c, f.bad, s["knots"])
    return out


def _measure_knots(c: V.Chip, bad: np.ndarray, knots: list[tuple], half: float = 15.0) -> list[dict]:
    starts = [(a, b) for a in np.arange(-8, 8.1, 2) for b in np.arange(-8, 8.1, 2)]
    out = []
    for n, (x, y, m, h) in enumerate(knots):
        x0, y0 = x - m[0] / V.MAS, y - m[1] / V.MAS                 # where the knot was in 1995
        sel = np.where((np.abs(c.X - x0) < half) & (np.abs(c.Y - y0) < half) & ~bad)
        if len(sel[0]) < 0.9 * (2 * half * C.SCALE / 0.0996) ** 2:
            continue
        r = jets.best(c, sel, DRIFT / V.MAS, starts)
        if r is None:
            out.append(dict(n=n, truth=m.round(1).tolist(), found=None))
            continue
        d, u = r["m"] * V.MAS - DRIFT, m / np.hypot(*m)
        out.append(dict(n=n, truth=m.round(1).tolist(), found=d.round(1).tolist(), along=round(float(d @ u), 1), across=round(float(d @ [-u[1], u[0]]), 1),
                        err=(np.sqrt(np.diag(r["cov"])) * V.MAS).round(1).tolist(), chi=round(float(r["chi"]), 2)))
    return out


def knot_score(each: list[dict]) -> dict:
    """How many made-up knots came out right, and how well. Wrong: missed by more than half the motion, or not found at all.

    A median would hide such a knot, and its own small error does not betray it, so it is counted and shown."""
    off = lambda k: np.inf if not k["found"] else float(np.hypot(*np.subtract(k["found"], k["truth"])))  # noqa: E731
    good, wrong = [k for k in each if off(k) < KNOT_MOTION / 2], [k for k in each if off(k) >= KNOT_MOTION / 2]
    al, ac = np.array([k["along"] for k in good]) / KNOT_MOTION, np.array([k["across"] for k in good]) / KNOT_MOTION
    mad = lambda v: 1.4826 * float(np.median(np.abs(v - np.median(v))))  # noqa: E731
    return dict(tried=len(each), right=len(good), wrong=[dict(n=k["n"], truth=k["truth"], found=k["found"], err=k.get("err")) for k in wrong], speed=round(float(np.median(al)), 3),
                speed_scatter=round(mad(al), 3), across_scatter=round(mad(ac), 3), within_15_percent=int((np.hypot(al - 1, ac) < 0.15).sum()))


def run(log=print, procs: int = 4) -> dict:
    t0 = time.time()
    build()
    ratio = drift.surface_map()
    with mp.get_context("fork").Pool(procs) as pool:
        parts = pool.map(_chip_task, (1, 2, 3, 4), chunksize=1)
    np.savez(TABLES, **{f"{k}|{p['chip']}|{n}": v for p in parts for k, t in p["tables"].items() for n, v in t.items() if n != "chip"})
    out = dict(truth=dict(drift=DRIFT.tolist(), retreat=RETREAT, knot_motion=KNOT_MOTION), kernels={})
    for kind in KINDS + ("library, no retreat",):
        r = drift.edges({p["chip"]: p["tables"][kind] for p in parts if kind in p["tables"]}, ratio, _S["pattern"])
        r.pop("patches")
        e = np.array(r["V"]) - DRIFT
        r["drift_error"] = e.round(1).tolist()
        out["kernels"][kind] = r
        log(f"simulated 1995, {kind}: drift off by ({e[0]:+.1f}, {e[1]:+.1f}) +- {r['V_err'][0]:.1f} mas, "
            f"retreat {r['r']:+.1f} +- {r['r_err']:.1f} (truth {0 if 'no' in kind else RETREAT:.0f}), {r['edges']} edges")
    a, b = out["kernels"]["library"], out["kernels"]["library, no retreat"]
    out["response"] = round((a["r"] - b["r"]) / RETREAT, 3)
    log(f"   the method finds {out['response'] * 100:.0f} % of a retreat")
    best: dict = {}
    for k in (k for p in parts for k in p["knots"]):               # a knot in the overlap of two chips counts once
        if k["n"] not in best or (k["found"] and best[k["n"]].get("chi", 9) > k["chi"]):
            best[k["n"]] = k
    out["knots"] = dict(each=list(best.values())) | knot_score(list(best.values()))
    q = out["knots"]
    log(f"   {q['right']} of {q['tried']} fast knots come out right: speed found / true = {q['speed']} (scatter {q['speed_scatter']}), {q['within_15_percent']} within 15 %; "
        f"wrong: {[k['found'] for k in q['wrong']]} instead of {[k['truth'] for k in q['wrong']]}, formal errors {[k['err'] for k in q['wrong']]}")
    OUT.write_text(json.dumps(out, indent=1))
    log(f"   done in {time.time() - t0:.0f} s")
    _S.clear()
    return out


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
    run(lambda s: print(s, flush=True))
