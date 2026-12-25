"""Ellipse profiles of all massive galaxies, and of every galaxy the Galaxy Zoo volunteers
classified, stored so that the bar criteria can be changed (and tested) without fitting the
ellipses again.

    python bar_profiles.py F200W 4        # band, processes
"""

from __future__ import annotations

import json
import sys
import time
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402

import bars as B  # noqa: E402
import catalogs as K  # noqa: E402
import measure as Me  # noqa: E402
import mosaics as M  # noqa: E402
import psf as P  # noqa: E402

LOGM_MIN, Z_RANGE = 10.0, (0.5, 4.5)
_G: dict = {}


def path(band: str) -> Path:
    return C.DERIVED_DIR / f"bar_profiles_{band}.jsonl"


@lru_cache(maxsize=None)
def fwhm_px(band: str) -> float:
    """Width of the PSF in pixels."""
    return P.fwhm(P.load(band), M.PIXEL) / M.PIXEL


def _init(band):
    d = K.ceers()
    _G.update(band=band, x=d.x.to_numpy(), y=d.y.to_numpy(), fwhm=fwhm_px(band))


def _one(job):
    i, x, y = job
    p = Me.prepare(M.mosaic(_G["band"]), x, y, _G["x"], _G["y"])
    if p["status"] != "ok":
        return {"id": i, "status": p["status"]}
    return B.analyse(p, _G["fwhm"], {"id": i, "status": "ok"})


def targets():
    s = K.sample(8.5)
    return s[((s.logm >= LOGM_MIN) & (s.z >= Z_RANGE[0]) & (s.z < Z_RANGE[1])) | (s.gz_row >= 0)]


def run(band: str, workers: int = 4) -> list[dict]:
    f = path(band)
    if f.exists():
        return [json.loads(v) for v in f.read_text().splitlines()]
    s = targets()
    jobs = [(int(r.id), float(r.x), float(r.y)) for r in s.itertuples()]
    t0, rows = time.time(), []
    with Pool(workers, initializer=_init, initargs=(band,)) as pool:
        for k, r in enumerate(pool.imap_unordered(_one, jobs, chunksize=4)):
            rows.append(r)
            if (k + 1) % 200 == 0:
                print(f"    {band} ellipse profiles {k + 1}/{len(jobs)}  {time.time() - t0:.0f} s", flush=True)
    rows.sort(key=lambda r: r["id"])
    f.write_text("\n".join(json.dumps(r) for r in rows) + "\n")
    return rows


if __name__ == "__main__":
    r = run(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 4)
    print(sys.argv[1], len(r), "galaxies,", sum("sma" in v for v in r), "with a profile")
