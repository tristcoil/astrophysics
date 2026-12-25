"""Exposures -> aligned, combined mosaics, one FITS file per epoch and filter, in data/work/mosaics/.

    python mosaics.py                    # everything that is missing
    python mosaics.py 1995 2014:F673N    # an epoch, or one filter of an epoch
"""

from __future__ import annotations

import json
import os
import sys
import time
import warnings

import numpy as np
from scipy import ndimage as ndi

import align as A
import combine as M
import config as C
import cosmics
import exposures as E
import gaia
import grid
import stars

RELEASE = os.environ.get("GAIA_RELEASE", "dr4")          # dr3 for comparison runs
F95 = ("F656N", "F673N", "F502N", "F547M")
ALL = [("1995", f) for f in F95] + [("2014", f) for f in ("F657N", "F673N", "F502N", "F110W", "F160W")] + \
      [("2021", f) for f in ("F656N", "F502N")] + \
      [("2022", f) for f in ("F187N", "F470N", "F335M", "F444W", "F200W", "F090W", "F770W", "F1130W", "F1500W")]


def gaia_stars(release: str = RELEASE, faint: float = 20.8) -> gaia.GaiaStars:
    g = gaia.load(release)
    return g[(g.g > 14) & (g.g < faint) & (g.ruwe < 1.6)]


def path(epoch: str, filt: str):
    return C.WORK / "mosaics" / f"{epoch}_{filt}.fits"


def write_info(epoch: str, filt: str, info: dict) -> None:
    p = C.WORK / "align" / f"{epoch}_{filt}.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(info, indent=1))


# --- 1995 -------------------------------------------------------------------------------------------------

def solve_1995(release: str = RELEASE):
    """Clean the four exposure pairs and align them together. Returns (pairs, alignments, info)."""
    raw = {e.name: E.load(e) for e in C.exposures("1995")}
    sat = {n: 23000 * fs[0].gain for n, fs in raw.items()}
    A.common_pointing(raw)
    pairs = {f: [A.pair_1995(a, b) for a, b in zip(*[raw[e.name] for e in C.exposures("1995", f)])] for f in F95}
    g = gaia_stars(release)
    ra, dec, es = A.star_positions(g, pairs["F656N"][0].year)
    centres = {f.chip: A.frame_centre(f) for f in pairs["F673N"]}
    meas = {}
    for filt, fs in pairs.items():
        for f in fs:
            s = sat[f.name] * (raw[f.name][f.chip - 1].gain / raw[f.name][0].gain)
            meas[filt, f.chip] = A.measure(f, ra, dec, es, sig=f.sig, half=2 if f.chip > 1 else 3, snr=12, sat=s)
    al, info = A.joint_1995(meas, centres, len(g))
    info["gaia"], info["meas"], info["centres"] = g, meas, centres
    return pairs, al, info


def make_1995(filts, log=print) -> None:
    pairs, al, info = solve_1995()
    log(f"1995: {info['stars']} Gaia stars, {info['rejected']} rejected, residual scale {info['scale']:.2f}")
    for filt in filts:
        items = []
        for f in pairs[filt]:
            pm = M.pixmap(f, al[filt, f.chip])
            items.append((f.data, f.exptime * ~f.bad, f.sig.astype(float) ** 2, pm))
        img, wht, err = M._drizzle(items, 1.0, var=True)
        M.save(path("1995", filt), img, wht, err, epoch=pairs[filt][0].year, filter=filt)
        write_info("1995", filt, dict(year=pairs[filt][0].year, stars=info["stars"], rejected=info["rejected"],
                   cr_percent=[round(float(np.mean([c[~f.bad].mean() for c in f.crs]) * 100), 2) for f in pairs[filt]],
                   hot=[int(f.hot.sum()) for f in pairs[filt]], frames={f"chip{f.chip}": al[filt, f.chip].info() for f in pairs[filt]}))


# --- 2014, 2021 and Webb ------------------------------------------------------------------------------------

def align_gaia(frames: list[E.Frame], release: str = RELEASE, min_stars: int = 5, floor: float = 0.8, log=print, gauss: float | None = None):
    """Every frame against Gaia on its own; frames with too few stars get the median correction of the rest."""
    g = gaia_stars(release)
    out, rec = [], []
    for f in frames:
        ra, dec, es = A.star_positions(g, f.year)
        sat = 60000 * f.gain if f.instrument == "WFC3/UVIS" else np.inf
        m = A.measure(f, ra, dec, es, sat=sat, gauss=gauss)
        al, use, rx, ry = A.solve(m, A.frame_centre(f), floor_mas=floor)
        out.append(al)
        rec.append((m, use, rx, ry))
    good = [a for a in out if a.n >= min_stars]
    for k, a in enumerate(out):
        if a.n < min_stars:
            out[k] = A.Alignment(shift=np.median([q.shift for q in good], 0), M=np.median([q.M for q in good], 0), centre=a.centre)
    log(f"   Gaia: {sum(a.n for a in out)} star measurements, median {np.median([a.n for a in out]):.0f} per frame, "
        f"rms {np.nanmedian([a.rms for a in good]):.2f} mas, shift error {np.nanmedian([a.err for a in good]):.2f} mas")
    return out, rec


def reference_catalogue(log=print):
    """Star positions on our own F187N mosaic: hundreds of them are far too faint for Gaia, which lets the
    other Webb filters be tied to F187N even where Gaia's stars are saturated."""
    p = C.WORK / "align" / "f187n_stars.npz"
    if p.exists():
        d = np.load(p)
        return d["X"], d["Y"], d["flux"]
    img, err = M.load("2022", "F187N"), M.load("2022", "F187N", "ERR")
    fill = np.where(np.isfinite(img), img, np.nanmedian(img))
    bg = ndi.median_filter(fill, 15)
    sm = ndi.gaussian_filter(fill - bg, 0.8)
    s = 1.4826 * ndi.median_filter(np.abs(sm), 41)
    peak = (sm == ndi.maximum_filter(sm, 7)) & (sm > 8 * s) & np.isfinite(img)
    peak[:12], peak[-12:], peak[:, :12], peak[:, -12:] = False, False, False, False
    y, x = np.where(peak)
    r = stars.fit(np.nan_to_num(img), np.where(np.isfinite(err), err, 1e3), ~np.isfinite(img), x, y, 0.8, half=3, free_width=True)
    ok = r["ok"] & (r["flux"] > 25 * r["e_flux"]) & (r["width"] > 0.55) & (r["width"] < 1.1) & (np.hypot(r["x"] - x, r["y"] - y) < 1)
    log(f"   F187N reference catalogue: {ok.sum()} stars of {len(x)} peaks")
    np.savez(p, X=r["x"][ok], Y=r["y"][ok], flux=r["flux"][ok], width=r["width"][ok])
    return r["x"][ok], r["y"][ok], r["flux"][ok]


def align_reference(frames: list[E.Frame], width: float, floor: float = 2.0, log=print):
    """Align frames to the F187N catalogue with simple Gaussian star fits (Webb's other filters)."""
    X, Y, flux = reference_catalogue(log)
    ra, dec = grid.grid_to_sky(X, Y)
    out = []
    for f in frames:
        ny, nx = f.data.shape
        x, y = f.wcs.all_world2pix(ra, dec, 0, quiet=True)
        i = np.where((x > 6) & (x < nx - 7) & (y > 6) & (y < ny - 7))[0]
        i = i[np.argsort(-flux[i])][:1500]
        r = stars.fit(np.nan_to_num(f.data), np.where(np.isfinite(f.data), f.sigma(), 1e3), f.bad, x[i], y[i], width, half=3)
        ok = r["ok"] & (r["flux"] > 15 * r["e_flux"]) & (np.hypot(r["x"] - x[i], r["y"] - y[i]) < 2.5)
        Xh, Yh = grid.sky_to_grid(*f.wcs.all_pix2world(r["x"][ok], r["y"][ok], 0)) if ok.any() else (np.zeros(0), np.zeros(0))
        k = f.pixscale / C.SCALE
        m = dict(i=i[ok], Xh=Xh, Yh=Yh, dX=X[i][ok] - Xh, dY=Y[i][ok] - Yh, e_star=np.zeros(ok.sum()),
                 e_fit=np.minimum(np.sqrt(0.5 * (r["ex"][ok] ** 2 + r["ey"][ok] ** 2)) * k, 1.0))
        out.append(A.solve(m, A.frame_centre(f), floor_mas=floor * 3, clip=3.0)[0])
    log(f"   to F187N: median {np.median([a.n for a in out]):.0f} stars per frame, rms {np.nanmedian([a.rms for a in out]):.1f} mas, "
        f"shift error {np.nanmedian([a.err for a in out]):.2f} mas")
    return out


def make(epoch: str, filt: str, log=print) -> None:
    t = time.time()
    frames = [f for e in C.exposures(epoch, filt) for f in E.load(e)]
    log(f"{epoch} {filt}: {len(frames)} frames")
    if epoch == "2021":                                 # one exposure: find cosmic rays by their sharpness
        crs = [cosmics.lacosmic(f) for f in frames]
        for f, c in zip(frames, crs):
            f.bad = f.bad | c
        al, _ = align_gaia(frames, log=log)
        f = frames[0]
        img, wht, err = M._drizzle([(f.data, f.exptime * ~f.bad, f.sigma().astype(float) ** 2, M.pixmap(f, al[0]))], 1.0, var=True)
        extra = dict(cr_percent=round(float(crs[0].mean() * 100), 2))
    else:
        if filt in ("F657N", "F673N", "F502N", "F187N"):
            al, _ = align_gaia(frames, log=log)
        elif filt in ("F110W", "F160W"):                # Webb's star list is 8 years younger: stars have moved
            al, _ = align_gaia(frames, log=log, gauss=0.55 if filt == "F110W" else 0.6, floor=3.0)
        else:
            al = align_reference(frames, dict(F470N=1.1, F444W=1.05, F335M=0.85, F200W=0.85,
                                              F090W=0.7, F770W=1.0, F1130W=1.4, F1500W=1.8)[filt], log=log)
        r = M.combine(frames, al, pixfrac=0.9 if epoch == "2014" else 1.0, destripe=frames[0].instrument == "NIRCam", log=log)
        img, wht, err = r["img"], r["wht"], r["err"]
        extra = dict(cr_percent=round(float(np.mean([m[~f.bad].mean() for f, m in zip(r["frames"], r["masks"])]) * 100), 2),
                     zero_levels=[float(o) for o in r["offsets"]], noise_scale=[round(s, 2) for s in r["scale"]])
        if frames[0].instrument == "NIRCam":
            extra["stripe_rms"] = [float(np.std(s[:, ::512])) for s in r["stripes"]]
    year = float(np.average([f.year for f in frames], weights=[f.exptime for f in frames]))
    M.save(path(epoch, filt), img, wht, err, epoch=year, filter=filt)
    write_info(epoch, filt, dict(year=year, frames={f.id: a.info() for f, a in zip(frames, al)}, **extra))
    log(f"   {epoch} {filt} done in {time.time() - t:.0f} s: median depth {np.nanmedian(wht[wht > 0]):.0f} s, covered {np.mean(wht > 0) * 100:.0f}%")


def run(which: list[str] | None = None, force: bool = False, log=print) -> None:
    want = [(e, f) for e, f in ALL if not which or e in which or f"{e}:{f}" in which]
    want = [(e, f) for e, f in want if force or not path(e, f).exists()]
    old = [f for e, f in want if e == "1995"]
    if old:
        make_1995(old, log)
    for e, f in want:
        if e != "1995":
            make(e, f, log)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    a = sys.argv[1:]
    run([x for x in a if x != "--force"], "--force" in a, log=lambda s: print(s, flush=True))
