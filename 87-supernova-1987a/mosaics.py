"""Align and combine every visit of the exposure list -> data/work/mosaics/<date>_<band>.fits and data/work/frames.json."""

from __future__ import annotations

import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import align as A
import combine as M
import config as C
import exposures as E
import gaia
import grid

INFO = C.WORK / "frames.json"
MASKS = C.WORK / "masks"
STARS = C.WORK / "stars"                    # every star fitted on every exposure


def stars_and_motion(radius: float = 34.0):
    """Gaia's stars around the supernova, and how the Cloud moves."""
    g = gaia.load("dr4")
    motion = gaia.cloud_motion(g)
    return g[np.hypot(*grid.tangent(g.ra, g.dec)) < radius], motion


def one(job: tuple[str, str]) -> tuple[str, dict]:
    epoch, band = job
    g, motion = stars_and_motion()
    frames, aligns, info, seen, fluxes, left = [], [], {}, [], [], []
    for e in C.exposures(epoch, band):
        f = E.load(e)
        al, m, use = A.align(f, g, motion[:2])
        if al.n < A.LEAST:
            left.append(f"{f.name} ({al.n} stars)")
            continue
        frames.append(f)
        aligns.append(al)
        seen.append(np.stack([g.id[m["i"]].astype(np.int64), np.full(len(m["i"]), len(seen))], 1))
        fluxes.append(np.stack([m["flux"], m["e_flux"], m["x"], m["y"], m["qfit"], use.astype(float)], 1))
        info[f.name] = al.info() | dict(exptime=f.exptime, day=round(e.day, 3), camera=e.camera, filter=e.filter)
    lines = []
    r = M.combine(frames, aligns, log=lines.append)
    t = np.array([f.exptime for f in frames])
    day = float((t * [C.day_of(f.mjd) for f in frames]).sum() / t.sum())
    M.save(M.path(epoch, band), r["img"], r["wht"], r["err"], DAY=(round(day, 2), "days since 1987-02-23.316"), EXPTIME=float(t.sum()),
           INSTRUME=frames[0].instrument, FILTER=frames[0].filter)
    MASKS.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(MASKS / f"{epoch}_{band}.npz", **{f.name: np.packbits(m) for f, m in zip(frames, r["masks"])})
    STARS.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(STARS / f"{epoch}_{band}.npz", star=np.concatenate(seen), fit=np.concatenate(fluxes))
    k = f"{epoch}_{band}"
    return k, dict(day=round(day, 2), year=round(C.year_of(day), 3), camera=frames[0].instrument, filter=frames[0].filter, exptime=float(t.sum()), frames=info,
                   flagged=[round(v, 5) for v in r["flagged"]], noise=[round(float(s), 3) for s in r["scale"]], offsets=[float(o) for o in r["offsets"]], left_out=left, note=lines[0] + ("; LEFT OUT: " + ", ".join(left) if left else ""))


def mask(epoch: str, band: str, name: str, shape) -> np.ndarray:
    with np.load(MASKS / f"{epoch}_{band}.npz") as z:
        return np.unpackbits(z[name], count=shape[0] * shape[1]).reshape(shape).astype(bool)


def info() -> dict:
    return json.loads(INFO.read_text()) if INFO.exists() else {}


def run(force: bool = False, log=print, workers: int = 4) -> None:
    done = {} if force else info()
    jobs = []
    for e in C.exposures():
        j = (e.epoch, e.band)
        if j not in jobs and f"{j[0]}_{j[1]}" not in done and all(x.path.exists() for x in C.exposures(*j)):
            jobs.append(j)
    if not jobs:
        log("all mosaics present")
        return
    INFO.parent.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(workers) as pool:
        for k, v in pool.map(one, jobs):
            done[k] = v
            s = v["frames"].values()
            log(f"{k} {v['camera']} {v['filter']}: {len(s)} exposures, {round(np.median([q['stars'] for q in s]))} stars, scatter {np.median([q['rms_mas'] for q in s]):.1f} mas, shift good to {np.median([q['err_mas'] for q in s]):.2f} mas; {v['note']}")
            INFO.write_text(json.dumps(dict(sorted(done.items())), indent=1))


if __name__ == "__main__":
    import sys
    run(force="--force" in sys.argv)
